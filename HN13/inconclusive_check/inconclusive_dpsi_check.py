#!/usr/bin/env python3
"""Read-only check (2026-12-16): do the inconclusive event x cell type classifications have the same human-mouse
dPSI direction and size as the DS (or splicing conserved) classifications of the same event in other cell types?
Input : events/id50_6ds_anova/classification/event_tests.tsv (one row per junction of each comparable event x cell;
        PSI_H1..PSI_M3 = dataset mean PSIs; status = conserved / divergent (DS) / inconclusive / not testable;
        species_junction as in Table S8). Counts match Table S8 / summary_by_cell.tsv.
dPSI  : mean(PSI_H1,H2,H3) - mean(PSI_M1,M2,M3) per junction (signed).
Output: this folder only (stdout + TSVs)."""
import sys
import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
IN = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/events/id50_6ds_anova/classification/event_tests.tsv'
OUT = '/gpfs0/tals/projects/Analysis/human_mouse_exons/scripts/ensembl116/HN13/inconclusive_check/'

# per-junction dataset mean PSIs recomputed exactly as in pipeline/classify_anova_116.py (classify_cell), because
# event_tests.tsv keeps the PSIs of one junction per event x cell only
V = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/events/id50_6ds/'
HUMAN, MOUSE = ['H1', 'H2', 'H3'], ['M1', 'M2', 'M3']
counts = pd.read_csv(V + 'AS_clusters_value.txt', sep='\t', index_col=0)
design = pd.read_csv(V + 'sample_design.tsv', sep='\t').set_index('sample')
design = design[design['dataset'].isin(HUMAN + MOUSE)]
clu_all = pd.Series(counts.index.str.split(':').str[3], index=counts.index)
J = []
for cell in ['CD4T', 'CD8T', 'NveB', 'NK', 'Mono']:
    smp = design.index[design['cell'] == cell].intersection(counts.columns)
    groups = {d: design.index[(design['cell'] == cell) & (design['dataset'] == d)].intersection(smp) for d in HUMAN + MOUSE}
    tot = counts[smp].groupby(clu_all).transform('sum')
    psi = counts[smp] / tot.where(tot >= 20)
    n_ok = pd.DataFrame({d: psi[g].notna().sum(axis=1) for d, g in groups.items()})
    keep = (n_ok >= 2).all(axis=1).groupby(clu_all).transform('all')
    means = pd.DataFrame({d: psi.loc[keep, g].mean(axis=1) for d, g in groups.items()})
    J.append(pd.DataFrame({'cell': cell, 'cluster': clu_all[keep], 'junction': means.index,
                           'dpsi': means[HUMAN].mean(axis=1) - means[MOUSE].mean(axis=1)}))
J = pd.concat(J, ignore_index=True)
J['adpsi'] = J['dpsi'].abs()
tests = pd.read_csv(IN, sep='\t')
J = J.merge(tests[['cell', 'cluster', 'status']], on=['cell', 'cluster'])   # comparable event x cell only
chk = tests.merge(J, left_on=['cell', 'cluster', 'species_junction'], right_on=['cell', 'cluster', 'junction'])
print('check vs event_tests gap at species junction: n=%d, max abs diff=%.2g' % (len(chk), (chk.gap - chk.adpsi).abs().max()))
t = J
ev = t.groupby(['cell', 'cluster']).agg(max_adpsi=('adpsi', 'max')).reset_index().merge(
    tests[['cell', 'cluster', 'status', 'tost_bound', 'species_junction', 'anova_p_adjust', 'pairs_failing',
           'separated', 'gap']].rename(columns={'tost_bound': 'tost', 'anova_p_adjust': 'padj'}), on=['cell', 'cluster'])
print('event x cell:', len(ev), dict(ev.status.value_counts()))
ncl = ev.groupby('cluster')['status'].agg(lambda s: dict(s.value_counts())).apply(pd.Series).fillna(0).astype(int)
for c in ['divergent', 'conserved', 'inconclusive', 'not testable']:
    if c not in ncl: ncl[c] = 0
jd = t.set_index(['cell', 'cluster', 'junction'])['dpsi']


def q(x):
    x = np.asarray(x, float); x = x[~np.isnan(x)]
    return f'{np.median(x):.3f} [{np.percentile(x, 25):.3f}-{np.percentile(x, 75):.3f}]' if len(x) else 'NA'


# ---------- DS check ----------
rows, dsrows = [], []
for cl in ncl.index[(ncl['divergent'] > 0) & (ncl['inconclusive'] > 0)]:
    e = ev[ev.cluster == cl]
    ds = e[e.status == 'divergent']
    # reference junction: species junction of each DS cell; take the one with the largest |dPSI|
    cand = [(abs(jd[(r.cell, cl, r.species_junction)]), r.cell, r.species_junction) for r in ds.itertuples()]
    ref_a, ref_cell, ref_j = max(cand)
    ref_d = jd[(ref_cell, cl, ref_j)]
    ds_d = [jd.get((c, cl, ref_j), np.nan) for c in ds.cell]
    agree = len({np.sign(x) for x in ds_d if not np.isnan(x)}) == 1
    nds = len(ds)
    for c, d in zip(ds.cell, ds_d):
        dsrows.append(dict(cluster=cl, cell=c, n_DS=nds, dpsi=d, adpsi=abs(d)))
    for r in e[e.status == 'inconclusive'].itertuples():
        d = jd.get((r.cell, cl, ref_j), np.nan)
        rows.append(dict(cluster=cl, cell=r.cell, n_DS=nds, ref_cell=ref_cell, ref_junction=ref_j, ref_dpsi=ref_d,
                         DS_cells_agree_sign=agree, dpsi=d, adpsi=abs(d), same_sign=np.sign(d) == np.sign(ref_d),
                         ratio=abs(d) / abs(ref_d), padj=r.padj, pairs_failing=r.pairs_failing,
                         separated=r.separated, inc_max_adpsi=r.max_adpsi))
inc = pd.DataFrame(rows); dsd = pd.DataFrame(dsrows)
inc.to_csv(OUT + 'DS_events_inconclusive_cells.tsv', sep='\t', index=False)
print('missing reference junction in inconclusive cell:', inc.dpsi.isna().sum())
inc = inc.dropna(subset=['dpsi'])
print('\n=== DS check (events DS in >=1 cell type and inconclusive in >=1 other) ===')
print('events:', inc.cluster.nunique(), ' DS cells agree in sign (events with >=2 DS cells):',
      f"{inc.drop_duplicates('cluster').query('n_DS>=2').DS_cells_agree_sign.mean()*100:.1f}% of",
      inc.drop_duplicates('cluster').query('n_DS>=2').shape[0])
for lab, sel in [('all', lambda x: x.n_DS >= 1), ('DS in 1-2', lambda x: x.n_DS <= 2), ('DS in 3-4', lambda x: x.n_DS >= 3)]:
    a, b = inc[sel(inc)], dsd[sel(dsd)]
    b = b[b.cluster.isin(a.cluster)]
    same = a.same_sign
    big = same & (a.adpsi >= 0.1)
    print(f'{lab:10s} events={a.cluster.nunique():4d} inc pairs={len(a):5d} | same sign {same.mean()*100:5.1f}% | '
          f'|dPSI| inc {q(a.adpsi)} vs DS {q(b.adpsi)} | same sign & >=0.1 {big.mean()*100:5.1f}% | '
          f'same sign & >=0.05 {(same & (a.adpsi >= 0.05)).mean()*100:5.1f}% | ratio inc/DS {q(a.ratio)}')
    print(f'{"":10s} events with all inconclusive cells same sign: {a.groupby("cluster").same_sign.all().mean()*100:.1f}%;'
          f' all same sign & >=0.1: {a.assign(b=big).groupby("cluster").b.all().mean()*100:.1f}%')
# why inconclusive: which DS conditions fail in the same-sign >=0.1 cases
a = inc[inc.same_sign & (inc.adpsi >= 0.1)]
print('\nsame sign & |dPSI|>=0.1 inconclusive pairs (n=%d): failing DS conditions' % len(a))
print('  ANOVA adj P > 0.05: %.1f%%' % ((a.padj > 0.05) | a.padj.isna()).mean().__mul__(100))
print('  >=1 human-mouse pair P > 0.05: %.1f%%' % ((a.pairs_failing > 0).mean() * 100))
print('  not separated (gap rule): %.1f%%' % ((~a.separated.astype(bool)).mean() * 100))

# ---------- SC check ----------
print('\n=== SC check (events SC in >=1 cell type and inconclusive in >=1 other) ===')
scl = ncl.index[(ncl['conserved'] > 0) & (ncl['inconclusive'] > 0)]
e = ev[ev.cluster.isin(scl)]
ei, es = e[e.status == 'inconclusive'], e[e.status == 'conserved']
for lab, x in [('inconclusive cells', ei), ('SC cells', es)]:
    print(f'{lab:18s} pairs={len(x):5d} events={x.cluster.nunique():4d} max|dPSI| {q(x.max_adpsi)} '
          f'<=0.05 {(x.max_adpsi <= 0.05).mean()*100:5.1f}%  <=0.1 {(x.max_adpsi <= 0.1).mean()*100:5.1f}%  '
          f'largest |90% CI bound| {q(x.tost)}')
print('of these events, DS in any cell type:', int((ncl.loc[scl, 'divergent'] > 0).sum()))
ei.to_csv(OUT + 'SC_events_inconclusive_cells.tsv', sep='\t', index=False)

# ---------- baseline ----------
print('\n=== Baseline: inconclusive pairs of events never DS and never SC ===')
bcl = ncl.index[(ncl['divergent'] == 0) & (ncl['conserved'] == 0)]
x = ev[ev.cluster.isin(bcl) & (ev.status == 'inconclusive')]
print(f'pairs={len(x)} events={x.cluster.nunique()} max|dPSI| {q(x.max_adpsi)} <=0.05 {(x.max_adpsi <= 0.05).mean()*100:.1f}% '
      f'<=0.1 {(x.max_adpsi <= 0.1).mean()*100:.1f}% >=0.1 {(x.max_adpsi >= 0.1).mean()*100:.1f}%  largest |90% CI bound| {q(x.tost)}')
print('for comparison, max|dPSI| (all junctions) in inconclusive cells of DS events:', q(inc.inc_max_adpsi),
      f'>=0.1 {(inc.inc_max_adpsi >= 0.1).mean()*100:.1f}%')
