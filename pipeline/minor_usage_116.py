#!/usr/bin/env python3
"""
Minor-isoform usage of each event x cell type and the classification stratified by it.

usage = PSI of the less used isoform in the human group, averaged over the nine human-mouse comparisons
(i.e. over H1, H2 and H3):
  SE       min(PSI of the skipping junction, 1 - PSI of the skipping junction)
  A3/A5SS, AFE/ALE  smaller of the two junction fractions
  complex  not included (NaN)
Usage: minor_usage_116.py <variant>  -> events/<variant>/revision/minor_usage*.tsv
"""
import sys

import numpy as np
import pandas as pd

BASE = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/events/'
CROSS = [f'H{h}_M{m}' for h in (1, 2, 3) for m in (1, 2, 3)]
# bins of minor-isoform usage (fraction): <1%, 1-5%, then 5% wide up to 50% (Figure 3C, Table S6)
# equal 5% bins, [0, 5], (5, 10], ..., (45, 50] (PI, 2026-11-29: bins of equal size)
BINS = [-0.001] + [k / 100 for k in range(5, 55, 5)]
BIN_LABELS = ['0-5'] + [f'{k - 5}-{k}' for k in range(10, 55, 5)]


def usage(group, etype, junctions):
    p = group.set_index('intron')
    vals = []
    for col in ('psi1',):   # human group only (psi1 = H1/H2/H3; user, 2026-11-24)
        x = p[col]
        if x.isna().all():
            continue
        if etype == 'SE':
            ends = {i: tuple(map(int, i.split(':')[1:3])) for i in x.index}
            skip = max(ends, key=lambda i: ends[i][1] - ends[i][0])
            # PSI of the skipping junction (of all three junctions) or one minus it, whichever is smaller (user,
            # 2026-11-24; before: skipping vs the mean of the two inclusion junctions)
            vals.append(min(x[skip], 1 - x[skip]))
        elif etype in ('A3SS', 'A5SS', 'AFE', 'ALE'):
            vals.append(x.min())
        else:   # complex events are not included (user, 2026-11-24)
            return np.nan
    return np.nanmean(vals) if vals else np.nan


def main():
    v = sys.argv[1]
    s = pd.read_csv(BASE + f'{v}/classification/event_status_by_cell.tsv', sep='\t')
    j = pd.read_csv(BASE + f'{v}/effects/junction_effects.tsv', sep='\t')
    j = j[j['comparison'].isin(CROSS) & j['testable']]
    etype = s.drop_duplicates('cluster').set_index('cluster')['event_type']
    u = j.groupby(['cell', 'cluster', 'comparison']).apply(lambda g: usage(g, etype[g.name[1]], None))
    u = u.groupby(['cell', 'cluster']).mean().rename('minor_usage')
    s = s.join(u, on=['cell', 'cluster'])
    s.to_csv(BASE + f'{v}/revision/minor_usage_by_event.tsv', sep='\t', index=False)
    t = s[s['status_high'] != 'not testable'].copy()
    t = t[t['minor_usage'].notna()]   # skipped exons and two-junction events (complex events excluded)
    t['usage_bin'] = pd.cut(t['minor_usage'], BINS, labels=[f'{b}%' for b in BIN_LABELS])
    out = []
    for col in ('status_high', 'status_high_low'):
        n = pd.crosstab(t['usage_bin'], t[col])
        pct = pd.crosstab(t['usage_bin'], t[col], normalize='index').mul(100).round(1).add_suffix(' %')
        out.append(pd.concat([n, pct], axis=1).assign(definition=col.replace('status_', '')))
    res = pd.concat(out).reset_index()
    res.to_csv(BASE + f'{v}/revision/minor_usage_summary.tsv', sep='\t', index=False)
    print(res.to_string(index=False))


if __name__ == '__main__':
    main()
