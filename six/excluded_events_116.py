#!/usr/bin/env python3
"""
The alternative splicing events excluded by the splice-site quality control (qc_splice_sites_116.py, Methods 2.3),
one row per event: gene, event type, human junctions and orthologous mouse positions, reason and details.
  flagged junction        a junction of the event has < 5% of the reads of a nearby junction (shares one splice
                          site, other site <= 30 nt away, >= 100 reads) in one species and >= 10% of the event reads
                          in the other species (qc_splice_sites.tsv)
  unsupported boundary    a boundary pair of the event is supported only by exon pairs compared on < 20 nt and the
                          liftOver projection of the human boundary is not on the mouse partner (qc_boundary_support.tsv)
Output: events/<variant>_6ds/qc_excluded_events.tsv (also a sheet of supplementary Table S1, make_tables_b_116.py)
Usage: excluded_events_116.py [variant]   (default id50)
"""
import sys

import pandas as pd

from classify_events_116 import event_type, gene_annotation

E = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/'


def dash(j):
    """chr:start:end -> chr:start-end"""
    c, a, b = j.split(':')
    return f'{c}:{a}-{b}'


def mouse(a, b):
    """orthologous mouse positions of a junction's two ends (chr:pos each) -> chr:pos-pos"""
    if not isinstance(a, str) or not isinstance(b, str):
        return 'NA'
    return f"{a}-{b.split(':')[1]}"


def excluded_events(v='id50'):
    d = E + f'events/{v}_6ds/'
    pre = pd.read_csv(d + 'AS_clusters_value_preqc.txt', sep='\t', index_col=0, usecols=[0]).index
    post = set(pd.read_csv(d + 'AS_clusters_value.txt', sep='\t', index_col=0, usecols=[0]).index.str.rsplit(':', n=1).str[1])
    near = pd.read_csv(d + 'qc_splice_sites.tsv', sep='\t')
    unsup = pd.read_csv(d + 'qc_boundary_support.tsv', sep='\t')
    points = pd.read_csv(E + f'orthology/unique_points_116_{v}.txt', sep='\t', index_col=0)
    by_pos = points.set_index('position_h')
    h2m = dict(zip(points['position_h'], points['position_m']))
    bad_b = unsup.set_index('position_h')
    strands, gene_exons = gene_annotation()
    jun = pd.Series(pre).str.split(':', expand=True)
    jun.columns = ['chrom', 'start', 'end', 'cluster']
    rows = []
    for cluster, g in jun.groupby('cluster'):
        if cluster in post:
            continue
        chrom = g['chrom'].iloc[0]
        js = [(int(s), int(e)) for s, e in zip(g['start'], g['end'])]
        pos = [f'{chrom}:{p}' for j in js for p in j]
        hit = by_pos.reindex(pos).dropna(subset=['ensembl'])
        ensembl = hit['ensembl'].mode().iloc[0] if len(hit) else ''
        symbol = hit.loc[hit['ensembl'] == ensembl, 'symbol'].iloc[0] if len(hit) else ''
        strand = strands.get(ensembl, '+')
        reasons, details = [], []
        for _, r in near[near['cluster'] == cluster].iterrows():
            reasons.append('flagged junction')
            details.append(f"{r['species']}: junction {dash(r['junction_in_species'])} ({r['reads']} reads) vs nearby "
                           f"junction {dash(r['near_miss'])} ({r['near_miss_reads']} reads, {r['distance_nt']} nt away); "
                           f"{100 * r['share_other_species']:.0f}% of the event reads in the other species")
        for p in dict.fromkeys(pos):
            if p in bad_b.index:
                b = bad_b.loc[[p]].iloc[0]
                reasons.append('unsupported boundary')
                lifted = b['lifted'] if isinstance(b['lifted'], str) else 'not lifted'
                details.append(f"boundary {p} - mouse {b['position_m']}: exon pairs compared on at most "
                               f"{b['max_compared_nt']:.0f} nt; liftOver projection {lifted}")
        rows.append(dict(cluster=cluster, gene=symbol, ensembl=ensembl, strand=strand,
                         event_type=event_type(js, strand, gene_exons.get(ensembl, set())),
                         junctions_human=';'.join(f'{chrom}:{s}-{e}' for s, e in js),
                         mouse_positions=';'.join(mouse(h2m.get(f'{chrom}:{s}'), h2m.get(f'{chrom}:{e}')) for s, e in js),
                         reason=' and '.join(dict.fromkeys(reasons)), details=' | '.join(details)))
    out = pd.DataFrame(rows).sort_values(['reason', 'gene']).reset_index(drop=True)
    return out


def main():
    v = sys.argv[1] if len(sys.argv) > 1 else 'id50'
    out = excluded_events(v)
    out.to_csv(E + f'events/{v}_6ds/qc_excluded_events.tsv', sep='\t', index=False)
    print(len(out), 'excluded events;', out['reason'].value_counts().to_dict())


if __name__ == '__main__':
    main()
