#!/usr/bin/env python3
"""Create human-side corrected boundary tables without changing the existing analysis.

The current mouse-side-corrected tables are the input. A replacement must project
within two bases of the current mouse partner, be canonical, and replace a
noncanonical human site that does not itself project onto that partner. As in the
mouse-side rule, an already-paired candidate is not used.
"""
import importlib.util
import os
import gzip
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd


BASE = Path("/gpfs0/tals/projects/Analysis/human_mouse_exons")
ENSEMBL = Path(os.environ.get("E116", str(BASE / "ensembl116")))
ORTH = ENSEMBL / "orthology"
OUT = ENSEMBL / "liftover_check/human_side"   # decisions; the corrected pairs replace orthology/unique_points_116_<variant>.txt
SCRIPTS = Path(__file__).resolve().parent
VARIANTS = {"id50": (50, False), "id70": (70, False),
            "id80": (80, False), "id50_rbh": (50, True)}
LABELS = ["exon_h", "rank_h", "exon_m", "rank_m", "%id_human",
          "%id_mouse", "Average %id", "Ratio_based_score", "star_count"]


def load_liftover():
    spec = importlib.util.spec_from_file_location(
        "liftover_boundaries", SCRIPTS / "liftover_boundaries.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def human_gene_sites(path):
    transcripts = defaultdict(list)
    canonical = set()
    with gzip.open(path, "rt") as source:
        for line in source:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[2] != "exon":
                continue
            gene = re.search(r'gene_id "([^"]+)"', fields[8]).group(1)
            transcript = re.search(r'transcript_id "([^"]+)"', fields[8]).group(1)
            chrom = "chrM" if fields[0] == "MT" else (
                fields[0] if fields[0].startswith("chr") else "chr" + fields[0]
            )
            transcripts[(gene, transcript)].append(
                (chrom, int(fields[3]), int(fields[4]), fields[6])
            )
            if "Ensembl_canonical" in fields[8]:
                canonical.add((gene, transcript))
    sites = {}
    for (gene, transcript), exons in transcripts.items():
        exons.sort(key=lambda exon: exon[1], reverse=exons[0][3] == "-")
        for i, (chrom, start, end, strand) in enumerate(exons):
            five, three = (start, end) if strand == "+" else (end, start)
            for enabled, pos, site_type in (
                (i > 0, five, "acceptor"), (i < len(exons) - 1, three, "donor")
            ):
                if enabled:
                    key = (gene, chrom, pos, site_type, strand)
                    sites[key] = sites.get(key, False) or (gene, transcript) in canonical
    by_position = defaultdict(list)
    nearby = defaultdict(list)
    for (gene, chrom, pos, site_type, strand), is_canonical in sites.items():
        by_position[(gene, chrom, pos)].append((site_type, strand, is_canonical))
        nearby[(gene, chrom, site_type, strand)].append(pos)
    for values in nearby.values():
        values.sort()
    return by_position, nearby, sites


def propose(points, human_sites, mouse_sites, index, chain, lo):
    if not points.index.is_unique or not points.position_h.is_unique or not points.position_m.is_unique:
        raise ValueError("Input boundary table is not one-to-one")
    taken = set(points.position_h)
    records = []
    for row in points.itertuples():
        chrom_h, h = row.position_h.split(":")
        chrom_m, m = row.position_m.split(":")
        h, m = int(h), int(m)
        human = human_sites.get((row.ensembl, chrom_h, h), [])
        mouse = mouse_sites.get((chrom_m, m))
        if mouse is None or not human:
            continue
        if len(human) != 1:
            human = [site for site in human if site[0] == mouse[0]]
            if len(human) != 1:
                records.append({
                    "point": row.Index, "ensembl": row.ensembl, "symbol": row.symbol,
                    "old_human": row.position_h, "mouse": row.position_m,
                    "new_human": "", "projection": "", "decision": "keep_ambiguous_site_type",
                })
                continue
        site_type, strand, is_canonical = human[0]
        if is_canonical:
            continue
        nearby = index.get((row.ensembl, chrom_h, site_type, strand), [])
        nearby = [p for p in nearby if abs(p - h) <= lo.WINDOW]
        if len(nearby) < 2:
            continue
        current = chain.lift(chrom_h, h)
        if current and current[0] == chrom_m and abs(current[1] - m) <= lo.MAX_SNAP:
            continue
        hits = []
        for candidate in nearby:
            key = (row.ensembl, chrom_h, candidate, site_type, strand)
            if candidate == h or not lo.gene_sites[key]:
                continue
            lifted = chain.lift(chrom_h, int(candidate))
            if lifted and lifted[0] == chrom_m and abs(lifted[1] - m) <= lo.MAX_SNAP:
                hits.append((f"{chrom_h}:{candidate}", f"{lifted[0]}:{lifted[1]}"))
        if not hits:
            continue
        if len(hits) != 1:
            raise ValueError(f"Multiple canonical candidates for {row.position_h}: {hits}")
        candidate, lifted = hits[0]
        records.append({
            "point": row.Index, "ensembl": row.ensembl, "symbol": row.symbol,
            "old_human": row.position_h, "mouse": row.position_m,
            "new_human": candidate, "projection": lifted,
            "decision": "keep_already_paired" if candidate in taken else "switch",
        })
    result = pd.DataFrame(records, columns=[
        "point", "ensembl", "symbol", "old_human", "mouse", "new_human",
        "projection", "decision",
    ])
    switches = result[result.decision == "switch"]
    if switches.new_human.duplicated().any():
        raise ValueError("Multiple proposed pairs claim the same unpaired human site")
    return result


def main():
    lo = load_liftover()
    human_sites, index, lo.gene_sites = human_gene_sites(lo.GTF["h"])
    mouse_sites = lo.splice_sites(lo.GTF["m"])
    points = {v: pd.read_csv(ORTH / f"unique_points_116_{v}.txt", sep="\t", index_col=0)
              for v in VARIANTS}
    chroms = set().union(*(set(p.position_h.str.split(":").str[0]) for p in points.values()))
    chain = lo.Chain(lo.CHAIN, chroms)
    proposals = {v: propose(p, human_sites, mouse_sites, index, chain, lo)
                 for v, p in points.items()}
    switches = pd.concat([p[p.decision == "switch"] for p in proposals.values()], ignore_index=True)
    genes = set(switches.ensembl)

    exons = pd.read_csv(ORTH / "exons_h_116.tsv", sep="\t")
    exons = exons[exons.ensembl.isin(genes)].copy()
    exon_lookup = {}
    for exon in exons.itertuples():
        if "*" in str(exon.rank):
            continue
        for pos in (exon.start, exon.end):
            exon_lookup.setdefault((exon.ensembl, int(pos)), []).append(exon)

    pair_chunks = []
    for chunk in pd.read_csv(ORTH / "exon_pairs_116.tsv", sep="\t", chunksize=100000):
        pair_chunks.append(chunk[chunk.ensembl.isin(genes)])
    exon_pairs = pd.concat(pair_chunks, ignore_index=True)
    sys.path.insert(0, str(SCRIPTS))
    from orthology_points_116 import to_points

    OUT.mkdir(parents=True, exist_ok=True)
    for variant, (min_id, rbh) in VARIANTS.items():
        p = exon_pairs[exon_pairs[["%id_human", "%id_mouse"]].min(axis=1) >= min_id]
        if rbh:
            p = p[p.reciprocal_best]
        p = to_points(p)
        p = p[~p.rank_h.astype(str).str.contains(r"\*")].copy()
        p["star_count"] = p.rank_h.astype(str).add(p.rank_m.astype(str)).str.count(r"\*")
        p = p.sort_values(["star_count", "Ratio_based_score"], ascending=[True, False])
        p = p.drop_duplicates(["ensembl", "position_h", "position_m"])
        p = p.set_index(["ensembl", "position_h", "position_m"])

        updated = points[variant].copy()
        decisions = proposals[variant].copy()
        decisions["metadata_source"] = ""
        for i, decision in decisions[decisions.decision == "switch"].iterrows():
            idx = decision["point"]
            row = updated.loc[idx]
            pos = int(decision.new_human.split(":")[1])
            matching_exons = exon_lookup.get((decision.ensembl, pos), [])
            if not matching_exons:
                raise ValueError(f"No canonical exon in {decision.ensembl} at {decision.new_human}")
            key = (decision.ensembl, decision.new_human, decision.mouse)
            updated.at[idx, "position_h"] = decision.new_human
            if key in p.index:
                for col in LABELS:
                    updated.at[idx, col] = p.loc[key, col]
                decisions.at[i, "metadata_source"] = "matching_exon_pair"
            else:
                exon = sorted(matching_exons, key=lambda x: (str(x.rank), str(x.exon)))[0]
                updated.at[idx, "exon_h"] = exon.exon
                updated.at[idx, "rank_h"] = exon.rank
                updated.at[idx, "star_count"] = str(exon.rank).count("*") + str(row.rank_m).count("*")
                decisions.at[i, "metadata_source"] = "canonical_human_exon; original_pair_scores"
        if not updated.position_h.is_unique or not updated.position_m.is_unique:
            raise ValueError(f"{variant}: output boundary table is not one-to-one")
        updated.to_csv(ORTH / f"unique_points_116_{variant}.txt", sep="\t")
        decisions.to_csv(OUT / f"human_boundary_decisions_{variant}.tsv", sep="\t", index=False)
        print(variant, decisions.decision.value_counts().to_dict(),
              decisions.metadata_source.value_counts().to_dict(), flush=True)


if __name__ == "__main__":
    main()
