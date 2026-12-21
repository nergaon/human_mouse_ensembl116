#!/usr/bin/env python3
"""Follow-up (2026-12-16): per-event counts of the DS check; why SC events' inconclusive cases with max|dPSI| <= 0.05 are not SC.
SC rule (pipeline/classify_anova_116.py, default SC_RULE): tost_bound <= 0.05 ONLY (no ANOVA / P condition), where per junction
bound = |d| + t(0.95, Welch df) * SE, d = mean(H1..H3) - mean(M1..M3) of dataset mean PSIs, SE = sqrt(var_H/3 + var_M/3)
(datasets as replicates), and tost_bound = max over the event's junctions. Writes only into this folder."""
import sys
import numpy as np
import pandas as pd
from scipy.stats import t as t_dist
sys.dont_write_bytecode = True
OUT = '/gpfs0/tals/projects/Analysis/human_mouse_exons/scripts/ensembl116/HN13/inconclusive_check/'
V = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/events/id50_6ds/'
IN = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/events/id50_6ds_anova/classification/event_tests.tsv'
H, M = ['H1', 'H2', 'H3'], ['M1', 'M2', 'M3']

# 1. DS per-event counts
inc = pd.read_csv(OUT + 'DS_events_inconclusive_cells.tsv', sep='\t')
g = inc.assign(s=inc.same_sign, s10=inc.same_sign & (inc.adpsi >= 0.1), s05=inc.same_sign & (inc.adpsi >= 0.05)).groupby('cluster')
n = g.ngroups
print(f'DS events with inconclusive cell types: {n}')
for c, lab in [('s', 'same sign in all inconclusive cell types'), ('s05', 'same sign and |dPSI|>=0.05 in all'),
               ('s10', 'same sign and |dPSI|>=0.1 in all')]:
    k = int(g[c].all().sum()); print(f'  {lab}: {k}/{n} ({100*k/n:.1f}%)')
bad = inc[~inc.same_sign]
print('  opposite-sign cases:\n', bad[['cluster', 'cell', 'ref_cell', 'ref_dpsi', 'dpsi', 'n_DS']].to_string(index=False))

# 2. SC failures: recompute per-junction TOST components (as classify_cell)
counts = pd.read_csv(V + 'AS_clusters_value.txt', sep='\t', index_col=0)
design = pd.read_csv(V + 'sample_design.tsv', sep='\t').set_index('sample')
design = design[design['dataset'].isin(H + M)]
clu_all = pd.Series(counts.index.str.split(':').str[3], index=counts.index)
J = []
for cell in ['CD4T', 'CD8T', 'NveB', 'NK', 'Mono']:
    smp = design.index[design['cell'] == cell].intersection(counts.columns)
    groups = {d: design.index[(design['cell'] == cell) & (design['dataset'] == d)].intersection(smp) for d in H + M}
    tot = counts[smp].groupby(clu_all).transform('sum')
    psi = counts[smp] / tot.where(tot >= 20)
    n_ok = pd.DataFrame({d: psi[gg].notna().sum(axis=1) for d, gg in groups.items()})
    keep = (n_ok >= 2).all(axis=1).groupby(clu_all).transform('all')
    mu = pd.DataFrame({d: psi.loc[keep, gg].mean(axis=1) for d, gg in groups.items()})
    d = mu[H].mean(1) - mu[M].mean(1)
    vh, vm = mu[H].var(1, ddof=1) / 3, mu[M].var(1, ddof=1) / 3
    se = np.sqrt(vh + vm)
    df = ((vh + vm) ** 2 / (vh ** 2 / 2 + vm ** 2 / 2)).fillna(4).clip(lower=2)
    hw = t_dist.ppf(0.95, df) * se
    # event read depth: median over samples of event total reads; replicates with >=20 reads
    evt = counts[smp].groupby(clu_all).sum()
    nrep = (evt >= 20).sum(axis=1)
    J.append(pd.DataFrame({'cell': cell, 'cluster': clu_all[keep], 'junction': mu.index, 'd': d, 'sd_H': np.sqrt(vh * 3),
                           'sd_M': np.sqrt(vm * 3), 'df': df, 'tq': t_dist.ppf(0.95, df), 'hw': hw, 'bound': d.abs() + hw}))
    J[-1]['median_reads'] = evt.median(axis=1).reindex(J[-1].cluster).values
    J[-1]['n_samples'] = len(smp)
    J[-1]['n_samples_ok'] = nrep.reindex(J[-1].cluster).values
J = pd.concat(J, ignore_index=True)
tests = pd.read_csv(IN, sep='\t')
J = J.merge(tests[['cell', 'cluster', 'status', 'tost_bound']], on=['cell', 'cluster'])
E = J.sort_values('bound').groupby(['cell', 'cluster']).tail(1)   # the junction that sets tost_bound
print('\ncheck: recomputed tost_bound vs event_tests max abs diff = %.2g' % (E.bound - E.tost_bound).abs().max())
mx = J.groupby(['cell', 'cluster']).d.apply(lambda x: x.abs().max()).rename('max_ad')
E = E.merge(mx, on=['cell', 'cluster'])
ncl = tests.groupby('cluster').status.agg(lambda s: set(s))
sc_ev = ncl.index[ncl.apply(lambda s: 'conserved' in s and 'inconclusive' in s)]
inc_sc = E[E.cluster.isin(sc_ev) & (E.status == 'inconclusive')]
sc_sc = E[E.cluster.isin(sc_ev) & (E.status == 'conserved')]
sel = inc_sc[inc_sc.max_ad <= 0.05]
def q(x): return f'{np.median(x):.3f} [{np.percentile(x,25):.3f}-{np.percentile(x,75):.3f}]'
print(f'\nSC events: {len(sc_ev)}; inconclusive cases {len(inc_sc)}; with max|dPSI|<=0.05: {len(sel)} ({sel.cluster.nunique()} events)')
print('all fail the only SC condition (tost_bound > 0.05):', int((sel.tost_bound > 0.05).sum()))
print('limiting junction:')
for lab, x in [('inconclusive, max|dPSI|<=0.05', sel), ('SC cell types of same events', sc_sc)]:
    print(f'  {lab:32s} n={len(x):4d} bound {q(x.bound)} |d| {q(x.d.abs())} half-width {q(x.hw)} '
          f'SD human datasets {q(x.sd_H)} SD mouse datasets {q(x.sd_M)} t-quantile {q(x.tq)} '
          f'median reads/sample {q(x.median_reads)} samples {q(x.n_samples)}')
print('  half-width alone > 0.05 (fails even if d=0): %d/%d' % ((sel.hw > 0.05).sum(), len(sel)))
print('  larger dataset SD from human: %d, from mouse: %d' % ((sel.sd_H > sel.sd_M).sum(), (sel.sd_H <= sel.sd_M).sum()))
print('  bound 0.05-0.075: %d, 0.075-0.1: %d, >0.1: %d' % (((sel.bound > .05) & (sel.bound <= .075)).sum(),
      ((sel.bound > .075) & (sel.bound <= .1)).sum(), (sel.bound > .1).sum()))
pe = inc_sc.groupby('cluster').max_ad.max()
print(f'per event: {int((pe <= 0.05).sum())}/{len(pe)} SC events have max|dPSI|<=0.05 in all inconclusive cell types')
# paired within event: inconclusive vs SC cell type
pr = sel.merge(sc_sc.groupby('cluster')[['sd_H', 'sd_M', 'median_reads', 'hw']].median(), on='cluster', suffixes=('', '_SC'))
for c in ['hw', 'sd_H', 'sd_M', 'median_reads']:
    print(f'  paired by event, {c}: inconclusive > SC cell type in {(pr[c] > pr[c + "_SC"]).mean()*100:.1f}% '
          f'(median ratio {np.median(pr[c] / pr[c + "_SC"]):.2f})')
print('cell type of these inconclusive cases:', dict(sel.cell.value_counts()))
sel.to_csv(OUT + 'SC_events_inconclusive_le0.05_TOST.tsv', sep='\t', index=False)
