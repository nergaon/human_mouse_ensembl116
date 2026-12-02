#!/usr/bin/env python3
"""
Boundary pairs in the analysis whose exon pairs were compared on fewer than 20 nt (Methods: "a boundary pair was
considered unsupported if all the exon pairs that define it were aligned over fewer than 20 nucleotides ... and the
projection of the human boundary was not within two nucleotides of its mouse partner").

qc_splice_sites_116.unsupported_boundaries writes only the excluded pairs (projection not on the partner,
events/id50_6ds/qc_boundary_support.tsv). This script lists the kept ones: short pairs whose projection is within 2 nt
of the partner, used by an event of the final analysis (events/id50_6ds/AS_clusters_value.txt), and the
classification of those events. Pairs whose partner was set by the liftOver rule (no exon pair defines them) are
marked separately.

Output: revision_6ds/HN7/short_alignment_pairs.xlsx (sheets boundaries, events)
"""
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'liftover'))
from orthology_points_116 import VARIANTS  # noqa: E402
from liftover_boundaries import Chain, CHAIN  # noqa: E402

E = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/'
V = 'id50'
ED = E + 'events/id50_6ds_anova/'
OUT = E + 'revision_6ds/HN7/short_alignment_pairs.xlsx'
MIN_CMP = 20
CELLS = ['CD4T', 'CD8T', 'NveB', 'NK', 'Mono']


def main():
    pts = pd.read_csv(E + f'orthology/unique_points_116_{V}.txt', sep='\t', index_col=0)
    jun = pd.read_csv(E + 'events/id50_6ds/AS_clusters_value.txt', sep='\t', index_col=0, usecols=[0]).index
    used = {}
    for j in jun:
        c, a, b, clu = j.split(':')
        for p in (a, b):
            used.setdefault(f'{c}:{p}', set()).add(clu)

    min_id, rbh = VARIANTS[V]
    p = pd.read_csv(E + 'orthology/exon_pairs_116.tsv', sep='\t')
    p = p[p[['%id_human', '%id_mouse']].min(axis=1) >= min_id]
    if rbh:
        p = p[p['reciprocal_best']]
    n = p.groupby('ensembl').size()
    p = p[p['ensembl'].isin(n[n > 1].index)]
    p['cmp'] = p[['len_h', 'len_m']].min(axis=1)
    best = pd.concat([p[['start_h', 'start_m', 'cmp']].set_axis(['h', 'm', 'cmp'], axis=1),
                      p[['end_h', 'end_m', 'cmp']].set_axis(['h', 'm', 'cmp'], axis=1)]).groupby(['h', 'm'])['cmp'].max()

    q = pts[pts['position_h'].isin(used)].copy()
    q['max_compared_nt'] = [best.get((h, m)) for h, m in zip(q['position_h'], q['position_m'])]
    short = q[q['max_compared_nt'].fillna(0) < MIN_CMP].copy()
    chain = Chain(CHAIN, set(short['position_h'].str.split(':').str[0]))
    lifted, dist = [], []
    for h, m in zip(short['position_h'], short['position_m']):
        c, pos = h.split(':')
        lf = chain.lift(c, int(pos))
        lifted.append(None if lf is None else f'{lf[0]}:{lf[1]}')
        dist.append(abs(lf[1] - int(m.split(':')[1])) if lf is not None and lf[0] == m.split(':')[0] else None)
    short['projection of human boundary'] = lifted
    short['distance of projection to partner (nt)'] = dist
    short = short[short['distance of projection to partner (nt)'].le(2)]   # kept; the others were excluded
    short['source'] = ['partner set by the liftOver rule' if pd.isna(x) else 'exon pairs compared on < 20 nt'
                       for x in short['max_compared_nt']]
    short['events'] = [len(used[h]) for h in short['position_h']]

    ann = pd.read_csv(ED + 'classification/events_annotation.tsv', sep='\t').set_index('cluster')
    status = pd.read_csv(ED + 'classification/event_status_by_cell.tsv', sep='\t')
    wide = status.pivot_table(index='cluster', columns='cell', values='status_high', aggfunc='first')
    wide = wide[[c for c in CELLS if c in wide.columns]].replace(
        {'divergent': 'DS', 'conserved': 'splicing conserved', 'not testable': 'not comparable'})
    eff = pd.read_csv(ED + 'effects/event_effects.tsv', sep='\t')
    fib = eff[eff['comparison'] == 'FH_FM'].set_index('cluster')['status_m0.1'].replace(
        {'equivalent': 'splicing conserved', 'not_testable': 'not comparable'})
    rows = []
    for _, r in short.iterrows():
        for clu in sorted(used[r['position_h']]):
            st = wide.loc[clu] if clu in wide.index else pd.Series(index=CELLS, dtype=object)
            rows.append({'Alternative splicing event': f"{r['position_h'].split(':')[0]}:{clu}", 'Gene': r['symbol'],
                         'Event type': ann.at[clu, 'event_type'] if clu in ann.index else '',
                         'human boundary': r['position_h'], 'mouse partner': r['position_m'], 'source': r['source'],
                         'longest compared length (nt)': r['max_compared_nt'],
                         **{c: st.get(c) for c in CELLS}, 'Fibroblasts': fib.get(clu, 'not comparable')})
    ev = pd.DataFrame(rows)
    bnd = short[['position_h', 'position_m', 'symbol', 'source', 'max_compared_nt', 'projection of human boundary',
                 'distance of projection to partner (nt)', 'events']].rename(columns={
        'position_h': 'human boundary', 'position_m': 'mouse partner', 'symbol': 'Gene',
        'max_compared_nt': 'longest compared length (nt)', 'events': 'events using it'})
    with pd.ExcelWriter(OUT) as w:
        bnd.to_excel(w, 'boundaries', index=False)
        ev.to_excel(w, 'events', index=False)

    print(len(bnd), 'kept short boundary pairs;', bnd['source'].value_counts().to_dict())
    print(ev['Alternative splicing event'].nunique(), 'events')
    e1 = ev.drop_duplicates('Alternative splicing event')
    print(e1[CELLS + ['Fibroblasts']].apply(lambda s: s.value_counts()).fillna(0).astype(int).to_string())
    print(ev[ev[CELLS].isin(['DS', 'splicing conserved']).any(axis=1)].to_string())


if __name__ == '__main__':
    main()
