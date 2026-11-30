#!/usr/bin/env python3
"""
The DS-dependent numbers of the HN7 text, from a classification (event_status_by_cell.tsv) and its revision outputs,
for the current state and for a backup (to list old -> new for hn7_docx_116.py).
Usage: hn7_numbers_116.py [backup dir]   (default ensembl116/pre_pairsig_20261129)
"""
import sys

import numpy as np
import pandas as pd

B = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/'
CELLS = ['CD4T', 'CD8T', 'NveB', 'NK', 'Mono']


def rng(v, fmt='{:.0f}'):
    v = [x for x in v]
    return f'{fmt.format(min(v))}-{fmt.format(max(v))}'


def facts(status_path, revision, split_path, ann_path=None):
    s = pd.read_csv(status_path, sep='\t')
    f = {}
    t = s[s['status_high'] != 'not testable']
    comp = t.groupby('cell').size()
    ds = s[s['status_high'] == 'divergent']
    sc = s[s['status_high'] == 'conserved']
    nds = ds.groupby('cell').size().reindex(CELLS)
    nsc = sc.groupby('cell').size().reindex(CELLS)
    f['DS per cell'] = ', '.join(map(str, nds.tolist()))
    f['DS range'] = rng(nds)
    f['DS %'] = rng(100 * nds / comp.reindex(CELLS), '{:.1f}')
    f['inconclusive %'] = rng(100 * (comp.reindex(CELLS) - nds - nsc) / comp.reindex(CELLS))
    f['inconclusive per cell'] = ', '.join(map(str, (comp.reindex(CELLS) - nds - nsc).tolist()))
    f['DS/SC ratio'] = rng(nds / nsc, '{:.1f}')
    f['DS classifications'] = len(ds)
    f['DS events'] = ds['cluster'].nunique()
    f['DS genes'] = ds['symbol'].nunique()
    both = set(ds['symbol']) & set(sc['symbol'])
    f['genes DS and SC'] = len(both)
    f['DS-only genes'] = ds['symbol'].nunique() - len(both)
    f['SC-only genes'] = sc['symbol'].nunique() - len(both)
    n = ds.groupby('cluster')['cell'].nunique()
    f['DS in >1 cell'] = f'{(n > 1).sum()} ({100 * (n > 1).mean():.0f}%)'
    f['DS in 1 cell'] = int((n == 1).sum())
    five = n[n == 5].index
    e = ds[ds['cluster'].isin(five)].drop_duplicates('cluster')
    f['DS in all five'] = '; '.join(f'{k}: {", ".join(sorted(g["symbol"]))}' for k, g in e.groupby('event_type'))
    one = n[n == 1].index
    other = s[s['cluster'].isin(one)].merge(ds[ds['cluster'].isin(one)][['cluster', 'cell']], on='cluster',
                                            suffixes=('', '_ds'))
    other = other[other['cell'] != other['cell_ds']]
    vc = other['status_high'].value_counts(normalize=True) * 100
    f['single-cell DS, other cells'] = ', '.join(f'{k} {v:.0f}%' for k, v in vc.items())
    f['DS in >=3 cells (heatmap)'] = int((n >= 3).sum())
    combo = ds.groupby('cluster')['cell'].apply(lambda x: tuple(sorted(x))).value_counts()
    f['UpSet 25 combos cover'] = int(combo.head(25).sum())
    ids = pd.read_csv(B + 'events/id50_6ds_anova/AS_clusters_value.txt', sep='\t', usecols=[0]).iloc[:, 0]
    nj = ids.str.rsplit(':', n=1).str[1].value_counts()
    f['DS >=3 junctions %'] = f"{100 * (ds['cluster'].map(nj) >= 3).mean():.0f}"
    f['DS mean max within'] = rng(ds.groupby('cell')['max_within_dpsi'].mean(), '{:.2f}')
    f['DS mean min HM'] = rng(ds.groupby('cell')['min_HM_dpsi'].mean(), '{:.2f}')
    f['DS ratio of means'] = rng(ds.groupby('cell')['min_HM_dpsi'].mean() / ds.groupby('cell')['max_within_dpsi'].mean(),
                                 '{:.1f}')
    r = (ds['min_HM_dpsi'] / ds['max_within_dpsi']).replace(np.inf, np.nan)
    f['DS median per-event ratio'] = rng(r.groupby(ds['cell']).median(), '{:.1f}')
    if 'DS_within_species' in ds:
        f['DS also within-species DS %'] = f"{100 * ds['DS_within_species'].fillna(False).astype(bool).mean():.0f}"
    # fibroblasts
    ev = pd.read_csv(B + 'events/id50_6ds_anova/effects/event_effects.tsv', sep='\t')
    fib = ev[ev['comparison'] == 'FH_FM'].set_index('cluster')['status_m0.1']
    rows = []
    for c in CELLS:
        x = ds.loc[ds['cell'] == c, 'cluster'].map(fib)
        x = x[x.notna() & (x != 'not_testable')]
        rows.append((len(x), 100 * (x == 'DS').mean(), 100 * (x == 'equivalent').mean(), 100 * (x == 'inconclusive').mean()))
    rows = np.array(rows)
    f['DS comparable in Fb'] = rng(rows[:, 0])
    f['DS->Fb DS/SC/inc %'] = f'{rng(rows[:, 1])} / {rng(rows[:, 2])} / {rng(rows[:, 3])}'
    rows = []
    fds = fib[fib == 'DS'].index
    fsc = fib[fib == 'equivalent'].index
    for c in CELLS:
        y = t[(t['cell'] == c) & t['cluster'].isin(fds)]['status_high']
        z = t[(t['cell'] == c) & t['cluster'].isin(fsc)]['status_high']
        rows.append((len(y), 100 * (y == 'divergent').mean(), 100 * (y == 'conserved').mean(),
                     len(z), 100 * (z == 'divergent').mean(), 100 * (z == 'conserved').mean()))
    rows = np.array(rows)
    f['Fb DS comparable in immune'] = rng(rows[:, 0])
    f['Fb DS -> immune DS / SC %'] = f'{rng(rows[:, 1])} / {rng(rows[:, 2])}'
    f['Fb SC comparable'] = rng(rows[:, 3])
    f['Fb SC -> immune DS / SC %'] = f'{rng(rows[:, 4])} / {rng(rows[:, 5])}'
    k = ds.groupby('cluster')['cell'].nunique()
    fk = k.index.map(fib)
    m = pd.DataFrame({'k': k.values, 'fib': fk}).dropna()
    m = m[m['fib'] != 'not_testable']
    hi = m[m['k'] >= 4]
    f['DS in 4-5 cells, Fb DS'] = f"{(hi['fib'] == 'DS').sum()} of {len(hi)} ({100 * (hi['fib'] == 'DS').mean():.0f}%)"
    f['DS in 1 cell, Fb DS %'] = f"{100 * (m.loc[m['k'] == 1, 'fib'] == 'DS').mean():.0f}"
    never = t[~t['cluster'].isin(ds['cluster'])]['cluster'].unique()
    nf = pd.Series(never).map(fib)
    nf = nf[nf.notna() & (nf != 'not_testable')]
    f['comparable never DS, Fb DS %'] = f"{100 * (nf == 'DS').mean():.0f}"
    # minor usage (from revision/minor_usage_by_event.tsv)
    mu = pd.read_csv(revision + 'minor_usage_by_event.tsv', sep='\t')
    mu = mu[(mu['status_high'] != 'not testable') & mu['minor_usage'].notna()]
    lo, hi_ = mu[mu['minor_usage'] < 0.05], mu[mu['minor_usage'] >= 0.05]
    f['minor >=5%: DS %'] = f"{100 * (hi_['status_high'] == 'divergent').mean():.1f}"
    f['minor <5%: DS %'] = f"{100 * (lo['status_high'] == 'divergent').mean():.1f}"
    # splits
    cal = pd.read_csv(split_path, sep='\t')
    mixed = cal[~cal['split'].astype(str).str.startswith('H1 H2 H3 vs') & ~cal['split'].astype(str).str.startswith('mean')]
    mean = mixed[CELLS].mean()
    f['splits mean per cell'] = rng(mean, '{:.1f}')
    f['splits range per split'] = rng(mixed[CELLS].to_numpy().ravel())
    f['splits % of species split'] = rng(100 * mean / nds, '{:.1f}')
    # splice-site subset
    try:
        ss = pd.read_csv(revision + 'splice_site_subset_summary.tsv', sep='\t')
        f['splice-site subset'] = ss.to_string(index=False)[:600]
    except FileNotFoundError:
        pass
    try:
        h = pd.read_csv(revision + 'enrichment_divergent_only_hallmark.tsv', sep='\t')
        col = [c for c in h.columns if 'FDR' in c or 'Adjusted' in c][0]
        f['DS-only hallmark FDR<=0.1'] = '; '.join(f'{a} {b:.3f}' for a, b in zip(h.iloc[:, 0], h[col]) if b <= 0.1)
    except (FileNotFoundError, IndexError):
        pass
    return f


def main():
    bk = sys.argv[1] if len(sys.argv) > 1 else B + 'pre_pairsig_20261129/'
    old = facts(bk + 'id50_6ds_anova/classification/event_status_by_cell.tsv', bk + 'id50_revision/',
                bk + 'conserved_options_DS_split_calibration.tsv')
    new = facts(B + 'events/id50_6ds_anova/classification/event_status_by_cell.tsv',
                B + 'events/id50_6ds_anova/revision/', B + 'revision_6ds/HN7/conserved_options_DS_split_calibration.tsv')
    for k in old:
        o, n = old[k], new.get(k)
        print(f'{"  " if o == n else "* "}{k}: {o}  ->  {n}')


if __name__ == '__main__':
    main()
