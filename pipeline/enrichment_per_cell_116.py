#!/usr/bin/env python3
"""
Gene-set enrichment per immune cell type, as in revision_analyses_116.enrichment (same MSigDB 2024.1.Hs
libraries, gseapy hypergeometric test, BH FDR <= 0.1), but with one pair of lists per cell type:
  DS_not_SC   genes with a DS event in the cell type and no SC event in that cell type
  SC_not_DS   genes with an SC event in the cell type and no DS event in that cell type
Background: genes comparable in that cell type (main); the pooled background (genes comparable in any
cell type, as in the pooled analysis) is run as a sensitivity check.
The pooled lists (DS in some cell type and SC in none / SC in some and DS in none) are rebuilt here for the
gene-level comparison of lists; their enrichment results are read from revision/ (not recomputed).
Usage: .venv/bin/python pipeline/enrichment_per_cell_116.py id50_6ds_anova
Output: ensembl116/events/<variant>/revision/enrichment_per_cell/ (new folder; pooled outputs untouched)
"""
import os
import sys

import pandas as pd

BASE = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/'
CELLS = ['NveB', 'CD4T', 'CD8T', 'NK', 'Mono']
MSIGDB_VERSION = '2024.1.Hs'
LIBRARIES = {'GO_Biological_Process_2025': 'c5.go.bp', 'Reactome_2022': 'c2.cp.reactome', 'hallmark': 'h.all'}
ENRICH_FDR = 0.1


def main():
    import gseapy as gp
    from gseapy import Msigdb
    variant = sys.argv[1]
    ed = BASE + f'events/{variant}/'
    out = ed + 'revision/enrichment_per_cell/'
    os.makedirs(out, exist_ok=True)
    status = pd.read_csv(ed + 'classification/event_status_by_cell.tsv', sep='\t')
    s = status[status['symbol'].fillna('') != '']
    comp = s[s['status_high'] != 'not testable']

    # pooled lists, exactly as in revision_analyses_116.enrichment
    pooled_bg = sorted(set(comp['symbol']))
    div = set(comp.loc[comp['status_high'] == 'divergent', 'symbol'])
    con = set(comp.loc[comp['status_high'] == 'conserved', 'symbol'])
    lists = {('pooled', 'DS_not_SC'): sorted(div - con), ('pooled', 'SC_not_DS'): sorted(con - div)}
    backgrounds = {'pooled': pooled_bg}
    for cell in CELLS:
        c = comp[comp['cell'] == cell]
        d = set(c.loc[c['status_high'] == 'divergent', 'symbol'])
        k = set(c.loc[c['status_high'] == 'conserved', 'symbol'])
        lists[(cell, 'DS_not_SC')] = sorted(d - k)
        lists[(cell, 'SC_not_DS')] = sorted(k - d)
        lists[(cell, 'DS_and_SC')] = sorted(d & k)
        backgrounds[cell] = sorted(set(c['symbol']))

    # gene lists (long format) and how they relate to the pooled lists
    rows = []
    for (cell, name), genes in lists.items():
        for g in genes:
            rows.append(dict(cell=cell, list=name, symbol=g))
    pd.DataFrame(rows).to_csv(out + 'gene_lists.tsv', sep='\t', index=False)
    mixed = div & con
    comp_rows = []
    for cell in CELLS:
        for name, pooled_name, pooled_set in (('DS_not_SC', 'DS_not_SC', div - con), ('SC_not_DS', 'SC_not_DS', con - div)):
            g = set(lists[(cell, name)])
            comp_rows.append(dict(cell=cell, list=name, genes=len(g), background=len(backgrounds[cell]),
                                  also_in_pooled_list=len(g & pooled_set),
                                  excluded_from_pooled_opposite_class_in_other_cell=len(g & mixed),
                                  pooled_list_genes=len(pooled_set),
                                  pooled_genes_not_in_this_cell_list=len(pooled_set - g)))
        comp_rows.append(dict(cell=cell, list='DS_and_SC', genes=len(lists[(cell, 'DS_and_SC')]),
                              background=len(backgrounds[cell])))
    comp_rows.append(dict(cell='pooled', list='DS_and_SC (excluded from both pooled lists)', genes=len(mixed),
                          background=len(pooled_bg)))
    pd.DataFrame(comp_rows).to_csv(out + 'list_comparison.tsv', sep='\t', index=False)

    msig = Msigdb()
    summary, sig_rows = [], []
    for lib, cat in LIBRARIES.items():
        gmt = msig.get_gmt(category=cat, dbver=MSIGDB_VERSION)
        for cell in CELLS:
            for name in ('DS_not_SC', 'SC_not_DS'):
                genes = lists[(cell, name)]
                for bg_name, bg in (('cell', backgrounds[cell]), ('pooled', pooled_bg)):
                    res = gp.enrich(gene_list=genes, gene_sets=gmt, background=bg, outdir=None).results
                    res = res.sort_values('Adjusted P-value')
                    if bg_name == 'cell':
                        res.to_csv(out + f'enrichment_{cell}_{name}_{lib}.tsv', sep='\t', index=False)
                    sig = res[res['Adjusted P-value'] <= ENRICH_FDR]
                    summary.append(dict(cell=cell, list=name, library=lib, background_type=bg_name,
                                        genes=len(genes), background=len(bg), significant_terms=len(sig)))
                    for _, r in sig.iterrows():
                        sig_rows.append(dict(cell=cell, list=name, library=lib, background_type=bg_name,
                                             term=r['Term'], overlap=r['Overlap'], p=r['P-value'],
                                             fdr=r['Adjusted P-value'], genes=r['Genes']))
    pd.DataFrame(summary).to_csv(out + 'enrichment_summary.tsv', sep='\t', index=False)
    pd.DataFrame(sig_rows).to_csv(out + 'significant_terms.tsv', sep='\t', index=False)
    print(pd.DataFrame(comp_rows).to_string(index=False))
    print(pd.DataFrame(summary).to_string(index=False))


if __name__ == '__main__':
    main()
