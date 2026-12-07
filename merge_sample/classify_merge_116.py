#!/usr/bin/env python3
"""
Human-mouse event classification from the pooled LeafCutter comparison: all human samples (H1+H2+H3) against all
mouse samples (M1+M2) of a cell type, in one LeafCutter run per cell type (merge_design_116.py, LeafCutter on the
cluster counts; effect sizes and equivalence from effect_size_analysis.py, comparison 'HM').
Per cell type and event (LeafCutter cluster):
  testable           every junction has >= 2 samples with >= 20 cluster reads in both groups, or the event is DS
  divergent (DS)     LeafCutter p.adjust <= 0.05 and max|dPSI| >= gap
                     (high: gap 0.2; high + low: gap 0.1; dPSI = mean mouse PSI - mean human PSI of a junction)
  conserved (equivalent)  not DS and every junction's 90% Welch CI of dPSI within +-margin
                     (high: 0.05; high + low: 0.1; two one-sided tests at 0.05)
  inconclusive       all other testable events
Null for the divergent class: the same call (p.adjust <= 0.05 and max|dPSI| >= gap) in the nine other LeafCutter
splits of the five datasets into three and two that mix the species (comparisons null_*; columns
null_splits_ds_low / null_splits_ds_high = number of the nine splits that call the event). Their mean count is the
number of events expected from dataset differences alone (expected false positives / FDR).
The per-comparison columns (cross_*, within_*, status_<pair>, DS_within_species) are kept from
classify_events_116.py (pairwise LeafCutter comparisons) for the analyses that use them.

Usage: classify_merge_116.py <variant>      (e.g. id50)
Output: ensembl116/merge_sample/events/<variant>/classification/ (events_annotation.tsv, event_status_by_cell.tsv,
        summary_by_cell.tsv) and revision/matched_merge.tsv (the same classification with the matched M1 groups)
"""
import sys

import numpy as np
import pandas as pd

BASE = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/'
CELLS = ['CD4T', 'CD8T', 'NveB', 'NK', 'Mono']
GAP_HIGH, GAP_LOW = 0.2, 0.1
EQ_HIGH, EQ_LOW = 0.05, 0.1
LEVELS = ('high', 'high_low')


def calls(e):
    """Per-event DS / equivalence flags of one comparison (rows of event_effects.tsv)."""
    e = e.set_index(['cell', 'cluster'])
    ds = e['lc_success'] & (e['p.adjust'] <= 0.05)
    out = pd.DataFrame({
        'testable': e['status_m0.1'] != 'not_testable',
        'dpsi': e['max_abs_dpsi'], 'padj': e['p.adjust'], 'ci': e['max_abs_ci'],
        'ds_low': ds & (e['max_abs_dpsi'] >= GAP_LOW), 'ds_high': ds & (e['max_abs_dpsi'] >= GAP_HIGH),
        'eq_low': e['status_m0.1'] == 'equivalent', 'eq_high': e['status_m0.05'] == 'equivalent'})
    return out


def null_counts(ev, prefix):
    """Per (cell, cluster): number of null splits calling the event DS at the low / high gap."""
    names = sorted(c for c in ev['comparison'].unique() if c.startswith(prefix + 'null_'))
    low = sum(calls(ev[ev['comparison'] == n])['ds_low'].astype(int) for n in names)
    high = sum(calls(ev[ev['comparison'] == n])['ds_high'].astype(int) for n in names)
    return len(names), low, high


def classify(ev, prefix=''):
    hm = calls(ev[ev['comparison'] == prefix + 'HM'])
    n_null, low, high = null_counts(ev, prefix)
    hm['null_splits_ds_low'] = low.reindex(hm.index)
    hm['null_splits_ds_high'] = high.reindex(hm.index)
    t = hm['testable']
    hm['status_confidence'] = np.select(
        [~t, hm['ds_high'], hm['ds_low'], hm['eq_high'], hm['eq_low']],
        ['not testable', 'divergent high', 'divergent low', 'conserved high', 'conserved low'], 'inconclusive')
    hm['status_high'] = np.select([~t, hm['ds_high'], hm['eq_high']], ['not testable', 'divergent', 'conserved'],
                                  'inconclusive')
    hm['status_high_low'] = np.select([~t, hm['ds_low'], hm['eq_low']], ['not testable', 'divergent', 'conserved'],
                                      'inconclusive')
    hm.attrs['n_null'] = n_null
    return hm.rename(columns={'testable': 'hm_testable', 'dpsi': 'hm_max_abs_dpsi', 'padj': 'hm_padj',
                              'ci': 'hm_max_abs_ci'}).reset_index()


def matched_table(ev, full):
    m = classify(ev, 'matched_')
    rows = []
    for name, c in (('all', full), ('matched', m)):
        n_null = max(c.attrs.get('n_null', 9), 1)
        for cell in CELLS:
            s = c[c['cell'] == cell]
            t = s['hm_testable']
            r = dict(set=name, cell=cell, testable=int(t.sum()))
            for lab, ds_col, null_col, eq_col in (('high_low', 'ds_low', 'null_splits_ds_low', 'eq_low'),
                                                 ('high', 'ds_high', 'null_splits_ds_high', 'eq_high')):
                n_ds, exp = int(s[ds_col].sum()), (s.loc[t, null_col].fillna(0) / n_null).sum()
                r[f'DS_{lab}'] = n_ds
                r[f'DS_{lab}_pct'] = round(100 * n_ds / t.sum(), 1)
                r[f'DS_{lab}_FDR'] = round(100 * exp / n_ds, 1) if n_ds else np.nan
                r[f'EQ_{lab}'] = int(s[eq_col].sum())
                r[f'EQ_{lab}_pct'] = round(100 * s[eq_col].sum() / t.sum(), 1)
            rows.append(r)
    cols = ['set', 'cell', 'testable', 'DS_high_low', 'DS_high_low_pct', 'DS_high_low_FDR', 'DS_high', 'DS_high_pct',
            'DS_high_FDR', 'EQ_high_low', 'EQ_high_low_pct', 'EQ_high', 'EQ_high_pct']
    return pd.DataFrame(rows)[cols]


def main():
    variant = sys.argv[1]
    new = BASE + f'merge_sample/events/{variant}/'
    old = new + 'classification_pairwise/'
    ev = pd.read_csv(new + 'effects_merge/event_effects.tsv', sep='\t')
    ann = pd.read_csv(old + 'events_annotation.tsv', sep='\t')
    ann.to_csv(new + 'classification/events_annotation.tsv', sep='\t', index=False)
    status = pd.read_csv(old + 'event_status_by_cell.tsv', sep='\t')
    pooled = classify(ev)
    keep = ['cell', 'cluster', 'hm_testable', 'hm_max_abs_dpsi', 'hm_padj', 'hm_max_abs_ci', 'ds_low', 'ds_high',
            'eq_low', 'eq_high', 'null_splits_ds_low', 'null_splits_ds_high',
            'status_confidence', 'status_high', 'status_high_low']
    status = status.drop(columns=['status_confidence', 'status_high', 'status_high_low']) \
        .merge(pooled[keep], on=['cell', 'cluster'], how='left')
    for c in ('status_confidence', 'status_high', 'status_high_low'):
        status[c] = status[c].fillna('not testable')
    status.to_csv(new + 'classification/event_status_by_cell.tsv', sep='\t', index=False)

    summary = pd.concat([status.groupby('cell')[f'status_{n}'].value_counts().unstack(fill_value=0)
                         .add_prefix(f'{n}_') for n in LEVELS], axis=1)
    for n in ('divergent', 'conserved'):
        summary[f'high_low_{n}_DS_within_species'] = (status['DS_within_species'] &
                                                     (status['status_high_low'] == n)).groupby(status['cell']).sum()
    n_null = pooled.attrs['n_null']
    testable = status['hm_testable'].fillna(False).astype(bool)
    for lab, col in (('high', 'null_splits_ds_high'), ('high_low', 'null_splits_ds_low')):
        summary[f'{lab}_divergent_expected'] = (status[col].where(testable, 0).fillna(0) / n_null) \
            .groupby(status['cell']).sum().round(1)
    summary.to_csv(new + 'classification/summary_by_cell.tsv', sep='\t')
    print(f'{n_null} null splits')
    print(summary.to_string())
    matched_table(ev, pooled).to_csv(new + 'revision/matched_merge.tsv', sep='\t', index=False)
    print(pd.read_csv(new + 'revision/matched_merge.tsv', sep='\t').to_string(index=False))


if __name__ == '__main__':
    main()
