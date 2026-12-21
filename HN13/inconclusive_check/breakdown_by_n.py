#!/usr/bin/env python3
"""Breakdown (2026-12-16) of the DS and SC inconclusive checks by number of DS (SC) cell types. Reads only this folder's
TSVs and event_tests.tsv; writes only here."""
import numpy as np, pandas as pd
OUT = '/gpfs0/tals/projects/Analysis/human_mouse_exons/scripts/ensembl116/HN13/inconclusive_check/'
tests = pd.read_csv('/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/events/id50_6ds_anova/classification/event_tests.tsv', sep='\t')
inc = pd.read_csv(OUT + 'DS_events_inconclusive_cells.tsv', sep='\t')
J = pd.read_csv(OUT + 'SC_events_inconclusive_cells.tsv', sep='\t')
def q(x): return f'{np.median(x):.3f} [{np.percentile(x,25):.3f}-{np.percentile(x,75):.3f}]'
# DS |dPSI| of the reference junction in each DS cell type: recompute from the event_tests species junction gap is not
# the same junction in every cell, so take ref_dpsi (largest DS cell) and also median over DS cells of their species-junction gap
dsg = tests[tests.status == 'divergent'].groupby('cluster').gap.median()
print('DS events by number of DS cell types')
rows = []
for k, g in inc.groupby('n_DS'):
    e = g.groupby('cluster')
    nev = e.ngroups; same = int(e.same_sign.all().sum())
    r = dict(n_DS=k, events=nev, inconclusive_cases=len(g), same_sign_all=same,
             inc_abs_dpsi=q(g.adpsi), DS_abs_dpsi_ref=q(g.drop_duplicates('cluster').ref_dpsi.abs()),
             DS_abs_dpsi_median_over_DS_cells=q(dsg.reindex(g.cluster.unique())))
    rows.append(r)
d = pd.DataFrame(rows); print(d.to_string(index=False)); d.to_csv(OUT + 'breakdown_DS_by_n.tsv', sep='\t', index=False)
nsc = tests[tests.status == 'conserved'].groupby('cluster').size()
J['n_SC'] = J.cluster.map(nsc)
print('\nSC events by number of SC cell types')
rows = []
for k, g in J.groupby('n_SC'):
    pe = g.groupby('cluster').max_adpsi.max()
    rows.append(dict(n_SC=k, events=len(pe), inconclusive_cases=len(g), le005_all=int((pe <= 0.05).sum()),
                     inc_max_abs_dpsi=q(g.max_adpsi)))
d = pd.DataFrame(rows); print(d.to_string(index=False)); d.to_csv(OUT + 'breakdown_SC_by_n.tsv', sep='\t', index=False)
