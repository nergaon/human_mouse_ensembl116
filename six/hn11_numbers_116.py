#!/usr/bin/env python3
"""
Every number of the HN11 manuscript that comes from the six-dataset analysis, computed from one events directory, so
that the same code gives the numbers before (pre_humanfix_20261207) and after the human-side boundary correction.
The 'old' column must reproduce the text of Human_Mouse_Splicing_revised_clean_HN11.docx (check), the 'new' column is
what hn11_docx_116.py writes.
Usage: hn11_numbers_116.py            -> prints label | old | new, writes revision_6ds/HN11/numbers_old_new.tsv
"""
import re
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

E = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/'
BASES = {'old': E + 'pre_humanfix_20261207/', 'new': E}
HN7 = {'old': E + 'pre_humanfix_20261207/HN7/', 'new': E + 'revision_6ds/HN7/'}
CELLS = ['CD4T', 'CD8T', 'NveB', 'NK', 'Mono']


def f(n):
    return f'{int(round(n)):,}'


def rng(values, fmt=f):
    lo, hi = min(values), max(values)
    return fmt(lo) if fmt(lo) == fmt(hi) else f'{fmt(lo)}-{fmt(hi)}'


def pct(x):
    return f'{x:.0f}'


def compute(which):
    base = BASES[which]
    ed = base + 'events/id50_6ds_anova/'
    st = pd.read_csv(ed + 'classification/event_status_by_cell.tsv', sep='\t')
    an = pd.read_csv(ed + 'classification/events_annotation.tsv', sep='\t').set_index('cluster')
    ee = pd.read_csv(ed + 'effects/event_effects.tsv', sep='\t',
                     usecols=['cluster', 'comparison', 'cell', 'testable', 'status_m0.05'])
    piv = st.pivot_table(index='cluster', columns='cell', values='status_high', aggfunc='first') \
        .reindex(columns=CELLS).fillna('not testable')
    N = {}
    comp = st[st['status_high'] != 'not testable']
    ds = st[st['status_high'] == 'divergent']
    sc = st[st['status_high'] == 'conserved']
    inc = st[st['status_high'] == 'inconclusive']
    per = lambda d: d.groupby('cell').size().reindex(CELLS).fillna(0)
    for k, d in (('comparable', comp), ('DS', ds), ('SC', sc), ('inconclusive', inc)):
        N[f'{k} per cell range'] = rng(per(d))
        for c in CELLS:
            N[f'T1 HM {k} {c}'] = f(per(d)[c])
    N['events'] = f(len(an))
    N['genes with events'] = f(an['symbol'].replace('', np.nan).dropna().nunique())
    N['junctions in events'] = f(an['n_junctions'].sum())
    for t in ['SE', 'A3SS', 'A5SS', 'AFE', 'ALE', 'complex']:
        N[f'type {t}'] = f((an['event_type'] == t).sum())
    se_ss = an[an['event_type'].isin(['SE', 'A3SS', 'A5SS'])]
    good = (se_ss['splice_site_correspondence'] == True).sum()
    N['correspondence'] = f'{f(good)} of the {f(len(se_ss))} ... ({pct(100 * good / len(se_ss))}%)'
    ce = comp['cluster'].unique()
    N['comparable events any cell'] = f(len(ce))
    N['comparable genes any cell'] = f(an.loc[ce, 'symbol'].nunique())
    N['T1 HM comparable unique'] = N['comparable events any cell']
    for k, d in (('DS', ds), ('SC', sc)):
        ev = d['cluster'].unique()
        N[f'{k} events'] = f(len(ev))
        N[f'{k} genes'] = f(an.loc[ev, 'symbol'].nunique())
        N[f'T1 HM {k} unique'] = N[f'{k} events']
    # comparable by number of junctions (Figure S3): % comparable, 2 junctions vs >= 3
    nj = an['n_junctions']
    two = [100 * (piv.loc[nj[nj == 2].index.intersection(piv.index), c] != 'not testable').sum() / (nj == 2).sum()
           for c in CELLS]
    more = [100 * (piv.loc[nj[nj > 2].index.intersection(piv.index), c] != 'not testable').sum() / (nj > 2).sum()
            for c in CELLS]
    N['comparable 2 junctions %'] = rng(two, pct) + '% vs ' + rng(more, pct) + '%'
    # well-supported splice-site correspondence: DS of comparable, per cell
    good_ev = set(an.index[an['splice_site_correspondence'] == True])
    cg = comp[comp['cluster'].isin(good_ev)]
    N['correspondence DS of comparable'] = rng(per(cg[cg['status_high'] == 'divergent'])) + ' of the ' + rng(per(cg))
    # DS events with >= 3 junctions
    dse = ds['cluster'].unique()
    sce = sc['cluster'].unique()
    # share of the classifications (event x cell type), as in the text since HN7; whole events in brackets
    N['DS classifications >=3 junctions %'] = pct(100 * (ds['cluster'].map(an['n_junctions']) >= 3).mean()) + \
        f" (events {pct(100 * (an.loc[dse, 'n_junctions'] >= 3).mean())})"
    N['SC classifications 2 junctions %'] = pct(100 * (sc['cluster'].map(an['n_junctions']) == 2).mean()) + \
        f" (events {pct(100 * (an.loc[sce, 'n_junctions'] == 2).mean())})"
    # amplitude of DS: min H-M |dPSI| vs max within |dPSI|, per cell
    a = ds.groupby('cell')[['min_HM_dpsi', 'max_within_dpsi']].mean().reindex(CELLS)
    N['DS ratio min HM / max within'] = rng(a['min_HM_dpsi'] / a['max_within_dpsi'], lambda x: f'{x:.1f}')
    N['DS mean min HM'] = rng(a['min_HM_dpsi'], lambda x: f'{x:.2f}')
    N['DS mean max within'] = rng(a['max_within_dpsi'], lambda x: f'{x:.2f}')
    N['SC mean range'] = f"{sc['max_range'].mean():.2f}"
    # number of cell types
    nds = (piv == 'divergent').sum(axis=1)
    N['DS in >1 cell'] = f'{f((nds > 1).sum())} ({pct(100 * (nds > 1).sum() / (nds > 0).sum())}%)'
    N['DS in all 5'] = f((nds == 5).sum())
    N['DS in all 5 genes'] = ', '.join(sorted(an.loc[nds[nds == 5].index, 'symbol']))
    one = piv[nds == 1]
    other = one.where(one != 'divergent').stack()
    N['DS in 1 cell'] = f(len(one))
    N['DS in 1: other not comparable %'] = pct(100 * (other == 'not testable').mean())
    N['DS in 1: other inconclusive %'] = pct(100 * (other == 'inconclusive').mean())
    N['DS in 1: SC in another (events)'] = f((one == 'conserved').any(axis=1).sum())
    nsc = (piv == 'conserved').sum(axis=1)
    N['SC in all 5'] = f((nsc == 5).sum())
    N['events DS in >=3'] = f((nds >= 3).sum())
    # Figure 2D heatmap (figures_main_116.heatmap): classified (DS or SC) in >= 3 cell types, DS in at least one
    ncls = piv.isin(['divergent', 'conserved']).sum(axis=1)
    N['Figure 2D rows'] = f(((ncls >= 3) & (nds >= 1)).sum())
    # genes: only DS / only SC (pooled over cell types), both
    g_ds = set(an.loc[dse, 'symbol']); g_sc = set(an.loc[sce, 'symbol'])
    N['genes DS only'] = f(len(g_ds - g_sc)); N['genes SC only'] = f(len(g_sc - g_ds)); N['genes both'] = f(len(g_ds & g_sc))
    # enrichment (FDR <= 0.1)
    for lst in ('conserved_only', 'divergent_only'):
        for src in ('Reactome_2022', 'GO_Biological_Process_2025', 'hallmark'):
            e = pd.read_csv(ed + f'revision/enrichment_{lst}_{src}.tsv', sep='\t')
            col = [c for c in e.columns if 'adjust' in c.lower() or c.lower() in ('fdr', 'q')][0]
            N[f'enrich {lst} {src}'] = f((e[col] <= 0.1).sum())
    # splits that mix the species (max DS per cell type and split)
    cal = pd.read_csv(HN7[which] + 'conserved_options_DS_split_calibration.tsv', sep='\t').set_index('split')
    mixed = cal.drop(index=[i for i in cal.index if 'vs' not in i or i.startswith('H1 H2 H3')])
    N['splits max DS'] = f(mixed.values.max())
    N['splits max per cell range'] = rng(mixed.max(axis=0))
    # fibroblasts
    fb = ee[ee['comparison'] == 'FH_FM'].set_index('cluster')
    fst = fb['status_m0.05'].where(fb['testable'], 'not testable')
    fc = fst[fst != 'not testable']
    N['fibro comparable'] = f'{f(len(fc))} ({pct(100 * len(fc) / len(an))}%)'
    for k, s in (('DS', 'DS'), ('SC', 'equivalent'), ('inconclusive', 'inconclusive')):
        N[f'fibro {k}'] = f'{f((fc == s).sum())} ({pct(100 * (fc == s).mean())}%)'
        N[f'T1 fibro {k}'] = f((fc == s).sum())
    N['T1 fibro comparable'] = f(len(fc))
    fmap = fst.reindex(piv.index).fillna('not testable')
    for cls, lab in (('divergent', 'immune DS'), ('conserved', 'immune SC')):
        n, pd_, ps, pi = [], [], [], []
        for c in CELLS:
            ev = piv.index[(piv[c] == cls) & (fmap != 'not testable')]
            x = fmap[ev]
            n.append(len(ev)); pd_.append(100 * (x == 'DS').mean()); ps.append(100 * (x == 'equivalent').mean())
            pi.append(100 * (x == 'inconclusive').mean())
        N[f'{lab}: n comparable in fibro'] = rng(n)
        N[f'{lab}: % DS in fibro'] = rng(pd_, pct); N[f'{lab}: % SC in fibro'] = rng(ps, pct)
        N[f'{lab}: % inc in fibro'] = rng(pi, pct)
    for s, lab in (('DS', 'fibro DS'), ('equivalent', 'fibro SC')):
        n, pd_, ps = [], [], []
        for c in CELLS:
            ev = fmap.index[(fmap == s) & (piv[c] != 'not testable')]
            x = piv.loc[ev, c]
            n.append(len(ev)); pd_.append(100 * (x == 'divergent').mean()); ps.append(100 * (x == 'conserved').mean())
        N[f'{lab}: n comparable in immune'] = rng(n)
        N[f'{lab}: % DS in immune'] = rng(pd_, pct); N[f'{lab}: % SC in immune'] = rng(ps, pct)
    compi = (piv != 'not testable').any(axis=1)
    fbc = fmap != 'not testable'
    g45 = compi & fbc & (nds >= 4)
    N['DS in 4-5 & fibro DS'] = f'{f((fmap[g45] == "DS").sum())} of the {f(g45.sum())}'
    g1 = compi & fbc & (nds == 1)
    N['DS in 1: % fibro DS'] = pct(100 * (fmap[g1] == 'DS').mean())
    g0 = compi & fbc & (nds == 0)
    N['DS in 0: % fibro DS'] = pct(100 * (fmap[g0] == 'DS').mean())
    s5 = fmap[nsc == 5]
    N['SC in 5: fibro'] = f"DS {(s5 == 'DS').sum()}, SC {(s5 == 'equivalent').sum()}, inc {(s5 == 'inconclusive').sum()}, NC {(s5 == 'not testable').sum()}"
    # single dataset pairs: Table 1 HH / MM means and unique, % DS ranges (Discussion)
    ee['kind'] = ee['comparison'].map(lambda c: 'fibro' if c == 'FH_FM' else
                                      ('HH' if c.count('H') == 2 else 'MM' if c.count('M') == 2 else 'cross'))
    sel = ee[ee['comparison'].str.match(r'^[HM]\d_[HM]\d$')]
    for kind in ('HH', 'MM'):
        k = sel[sel['kind'] == kind]
        t = k[k['testable']]
        cnt = t.groupby(['cell', 'comparison'])['status_m0.05'].value_counts().unstack(fill_value=0)
        tot = t.groupby(['cell', 'comparison']).size()
        for c in CELLS:
            N[f'T1 {kind} comparable {c}'] = f(tot[c].mean())
            N[f'T1 {kind} DS {c}'] = f(cnt.loc[c, 'DS'].mean())
            N[f'T1 {kind} SC {c}'] = f(cnt.loc[c, 'equivalent'].mean())
            N[f'T1 {kind} inconclusive {c}'] = f(cnt.loc[c, 'inconclusive'].mean())
        # Unique: events in any cell type, per dataset pair, mean over the three pairs (Table 1 footnote)
        N[f'T1 {kind} comparable unique'] = f(t.groupby('comparison')['cluster'].nunique().mean())
        for lab, s in (('DS', 'DS'), ('SC', 'equivalent')):
            N[f'T1 {kind} {lab} unique'] = f(t[t['status_m0.05'] == s].groupby('comparison')['cluster'].nunique().mean())
        N[f'{kind} % DS range'] = rng(100 * cnt['DS'] / tot, pct)
    # NAGNAG (classifications = comparable event x cell type)
    def shift_nt(js):
        (s1, e1), (s2, e2) = [tuple(map(int, j.split('-'))) for j in js.split(';')]
        return abs(e1 - e2) if s1 == s2 else abs(s1 - s2)
    for et, cut, lab in (('A3SS', lambda d: d == 3, 'A3SS 3 nt'), ('A5SS', lambda d: d <= 6, 'A5SS <=6 nt')):
        ids = an.index[an['event_type'] == et]
        x = comp[comp['cluster'].isin(ids)].copy()
        x['d'] = x['cluster'].map(an.loc[ids, 'junctions'].map(shift_nt))
        m = cut(x['d'])
        d1, n1 = (x.loc[m, 'status_high'] == 'divergent').sum(), m.sum()
        d2, n2 = (x.loc[~m, 'status_high'] == 'divergent').sum(), (~m).sum()
        p = fisher_exact([[d1, n1 - d1], [d2, n2 - d2]])[1]
        N[lab] = f'{d1} of {f(n1)} vs {d2} of {f(n2)}, P = {p:.2g}'
    # genes with several comparable events
    g = an.loc[ce, 'symbol'].value_counts()
    N['genes with 2+ comparable events'] = f'{f((g > 1).sum())} genes carry {g[g > 1].min()}-{g.max()}'
    N['SRSF7 events'] = f((an['symbol'] == 'SRSF7').sum())
    # UpSet coverage of the 25 most frequent combinations
    for cls, lab in (('divergent', 'DS'), ('conserved', 'SC')):
        combo = piv[(piv == cls).any(axis=1)].apply(lambda r: tuple(r == cls), axis=1).value_counts()
        N[f'UpSet top25 {lab}'] = f'{f(combo.head(25).sum())} of the {f(combo.sum())}'
    # example events (dataset PSI of the junctions)
    tests = pd.read_csv(ed + 'classification/event_tests.tsv', sep='\t')
    sym = an['symbol']
    def ev_of(gene, n_j, etype):
        c = an.index[(sym == gene) & (an['n_junctions'] == n_j) & (an['event_type'] == etype)]
        return c
    srrt = [c for c in ev_of('SRRT', 2, 'A3SS') if (piv.loc[c] == 'divergent').all()][0]
    N['SRRT cluster'] = srrt
    ccar2 = [c for c in ev_of('CCAR2', 2, 'A3SS') if (piv.loc[c] == 'conserved').sum() == 3][0]
    N['CCAR2 cluster'] = ccar2
    t = tests[tests['cluster'] == ccar2].set_index('cell')
    sc3 = [c for c in CELLS if piv.loc[ccar2, c] == 'conserved']
    N['CCAR2 SC cells'] = ','.join(sc3)
    N['CCAR2 tost SC max'] = f"{t.loc[sc3, 'tost_bound'].max():.3f}"
    N['CCAR2 tost other'] = ', '.join(f"{c} {t.loc[c, 'tost_bound']:.3f}" for c in CELLS if piv.loc[ccar2, c] == 'inconclusive')
    med = [c for c in ev_of('MED17', 3, 'SE') if piv.loc[c, 'CD4T'] == 'divergent'][0]
    N['MED17 cluster'] = med
    N['MED17 cells DS'] = ','.join(c for c in CELLS if piv.loc[med, c] == 'divergent')
    return N


def junction_psi(which, cluster, cells):
    """Dataset PSI of every junction of the event (columns PSI_H1..M3) in the given cell types (classification table
    keeps only the species junction; the per-junction dataset PSIs are recomputed from the counts)."""
    base = BASES[which]
    cnt = pd.read_csv(base + 'events/id50_6ds/AS_clusters_value.txt', sep='\t', index_col=0)
    cnt = cnt[cnt.index.str.endswith(':' + cluster)]
    design = pd.read_csv(base + 'events/id50_6ds/sample_design.tsv', sep='\t')
    return cnt, design


def main():
    old, new = compute('old'), compute('new')
    rows = [(k, old.get(k, ''), new.get(k, '')) for k in new]
    out = pd.DataFrame(rows, columns=['label', 'old', 'new'])
    out.to_csv(E + 'revision_6ds/HN11/numbers_old_new.tsv', sep='\t', index=False)
    pd.set_option('display.width', 250, 'display.max_colwidth', 120, 'display.max_rows', 500)
    print(out.to_string(index=False))


if __name__ == '__main__':
    main()
