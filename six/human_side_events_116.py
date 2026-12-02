#!/usr/bin/env python3
"""
Human-side liftOver check (reviewer: "one mouse site and two human sites - who is projected onto whom?").

liftover/liftover_boundaries.py projects, for every ambiguous boundary pair whose human boundary has another annotated
human splice site of the same type within 30 nt, each human candidate onto mm39 and records which of them lands within
2 nt of the mouse partner (column human_side). 'disagree': another human site lands on the partner and the paired human
boundary does not (974 pairs). The human side was not used to change pairs; this script lists the alternative splicing
events that use such a boundary (pairs kept by the mouse-side rule) and their classification, to see whether any result
depends on them.

Output: revision_6ds/HN7/human_side_liftover_events.xlsx
  boundaries  the kept 'disagree' boundary pairs used by an event
  events      one row per event x boundary, with the status of the event in each cell type and in fibroblasts
"""
import pandas as pd

BASE = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/'
ED = BASE + 'events/id50_6ds_anova/'
OUT = BASE + 'revision_6ds/HN7/human_side_liftover_events.xlsx'
CELLS = ['CD4T', 'CD8T', 'NveB', 'NK', 'Mono']
HUMAN = ['GSE60424', 'GSE115736', 'GSE107011']   # H1, H2, H3
REN = {'divergent': 'DS', 'conserved': 'splicing conserved', 'not testable': 'not comparable'}


def main():
    amb = pd.read_csv(BASE + 'liftover_check/ambiguous_boundaries.tsv', sep='\t')
    x = amb[(amb['human_side'] == 'disagree') & (amb['decision'] == 'keep')].copy()
    chrom = x['position_h'].str.split(':').str[0]
    x['human site landing on partner'] = [', '.join(f'{c}:{p}' for p in str(s).split(','))
                                          for c, s in zip(chrom, x['human_candidates_lifting_to_M'])]
    x = x.set_index('position_h')

    ann = pd.read_csv(ED + 'classification/events_annotation.tsv', sep='\t')
    rows = []
    for _, a in ann.iterrows():
        pts = {f"{a['chrom']}:{p}" for j in a['junctions'].split(';') for p in j.split('-')}
        for h in sorted(pts & set(x.index)):
            rows.append({'cluster': a['cluster'], 'boundary': h})
    ev = pd.DataFrame(rows)

    status = pd.read_csv(ED + 'classification/event_status_by_cell.tsv', sep='\t')
    wide = status.pivot_table(index='cluster', columns='cell', values='status_high', aggfunc='first')
    wide = wide[[c for c in CELLS if c in wide.columns]].replace(REN)
    info = status.drop_duplicates('cluster').set_index('cluster')[['symbol', 'event_type']]
    eff = pd.read_csv(ED + 'effects/event_effects.tsv', sep='\t')
    fib = eff[eff['comparison'] == 'FH_FM'].set_index('cluster')['status_m0.1'].replace(
        {'equivalent': 'splicing conserved', 'not_testable': 'not comparable'})

    cols = ['symbol', 'position_m', 'type', 'human_canonical', 'mouse_canonical', 'human site landing on partner',
            'lifted', 'dist_chosen', 'status']
    ev = ev.join(x[cols], on='boundary').join(info[['event_type']], on='cluster').join(wide, on='cluster')
    ev['Fibroblasts'] = ev['cluster'].map(fib).fillna('not comparable')
    chrom = ev['cluster'].map(ann.set_index('cluster')['chrom'])
    ev['cluster'] = chrom + ':' + ev['cluster']
    ren = {'cluster': 'Alternative splicing event', 'symbol': 'Gene', 'event_type': 'Event type',
           'boundary': 'human boundary', 'position_m': 'mouse partner', 'type': 'site type',
           'human_canonical': 'human boundary in canonical transcript',
           'mouse_canonical': 'mouse partner in canonical transcript', 'lifted': 'projection of human boundary',
           'dist_chosen': 'distance of projection to partner (nt)', 'status': 'mouse-side result'}
    ev = ev[['cluster', 'symbol', 'event_type', 'boundary', 'position_m', 'type', 'human_canonical',
             'mouse_canonical', 'human site landing on partner', 'lifted', 'dist_chosen', 'status']
            + [c for c in CELLS if c in ev.columns] + ['Fibroblasts']]
    # human reads (H1-H3, all samples) of the event junctions at the paired boundary, and of the same junctions moved
    # to the human site that lands on the partner (that site has no mouse partner, so its junctions are not in the event
    # unless it is also an event boundary)
    reads = {}
    for st in HUMAN:
        d = pd.read_csv(BASE.replace('ensembl116/', '') + f'{st}/leafcutter_0.2.9/{st}_JSR_junction_counts_no_strand.tsv',
                        sep='\t', index_col=0)
        s = d.sum(axis=1)
        s.index = s.index.str.rsplit(':', n=1).str[0]
        for k, v in s.items():
            reads[k] = reads.get(k, 0) + v
    a = ann.set_index('cluster')
    hb, ha = [], []
    for c, h, alt in zip(ev['cluster'], ev['boundary'], ev['human site landing on partner']):
        cid = c.split(':', 1)[1]
        ch, p = h.split(':')
        oth = {q for j in a.at[cid, 'junctions'].split(';') for q in j.split('-') if p in j.split('-') and q != p}
        cnt = lambda x: int(sum(reads.get(f'{ch}:{min(int(o), x)}:{max(int(o), x)}', 0) for o in oth))
        hb.append(cnt(int(p)))
        ha.append(', '.join(str(cnt(int(z.split(':')[1]))) for z in alt.split(', ')))
    ev['human reads at boundary'] = hb
    ev['human reads at landing site'] = ha

    ren.update({'human reads at boundary': 'human reads, event junctions at the human boundary (H1-H3)',
                'human reads at landing site': 'human reads, same junctions at the landing site (H1-H3)'})
    ev = ev.rename(columns=ren)
    bnd = x.loc[x.index.isin(ev['human boundary'])].reset_index()[['position_h'] + cols].rename(
        columns={'position_h': 'human boundary', **ren})

    with pd.ExcelWriter(OUT) as w:
        bnd.to_excel(w, 'boundaries', index=False)
        ev.to_excel(w, 'events', index=False)

    ev.insert(12, 'human reads, event junctions at the human boundary (H1-H3)',
              ev.pop('human reads, event junctions at the human boundary (H1-H3)'))
    ev.insert(13, 'human reads, same junctions at the landing site (H1-H3)',
              ev.pop('human reads, same junctions at the landing site (H1-H3)'))
    print(len(x), 'kept pairs with human-side disagreement;', len(bnd), 'used by', ev['Alternative splicing event'].nunique(), 'events')
    st = ev.drop_duplicates('Alternative splicing event')[CELLS + ['Fibroblasts']]
    print(st.apply(lambda s: s.value_counts()).fillna(0).astype(int).to_string())
    anyds = st[CELLS].eq('DS').any(axis=1).sum()
    anysc = st[CELLS].eq('splicing conserved').any(axis=1).sum()
    print('events DS in >=1 immune cell type:', anyds, '; SC in >=1:', anysc)
    print(ev[ev[CELLS].isin(['DS', 'splicing conserved']).any(axis=1)].iloc[:, [1, 3, 9, 12, 13] + list(range(14, 20))].to_string())


if __name__ == '__main__':
    main()
