#!/usr/bin/env python3
"""
Human-mouse classification of each orthologous alternative splicing event in each immune cell type (ANOVA version).

One junction per event: for each event and cell type, the junction with the largest range of dataset PSIs (maximum
minus minimum over H1, H2, H3, M1 and M2; the species labels are not used) represents the event in all the steps
below. PSI of a junction in a sample = junction reads / reads of the event (LeafCutter cluster), in
samples with >= 20 reads in the event; dataset PSI = mean over those samples.

Testable: the event has a PSI in at least two samples of each of the five datasets (PSI is defined per event, so
either all or none of its junctions have a PSI in a sample).
Step 1, ANOVA: one-way ANOVA of the sample PSI of the junction with the five datasets as groups; P adjust =
  Benjamini-Hochberg over the testable events of the cell type.
  Unchanged ('conserved'): ANOVA P adjust > 0.05 and, in every junction of the event, the dataset PSIs lie within a
  range of at most 0.1. Unchanged events are not tested further.
Step 2, Wilcoxon: two-sided Mann-Whitney test of the sample PSI of the junction, all samples of H1-H3 vs all samples
  of M1-M2; P adjust = Benjamini-Hochberg over the events tested in step 2.
Step 3, effect size: |dPSI| of the junction for each of the ten dataset pairs (dataset PSIs); mean over the six
  human-mouse pairs (mean H-M) and over the three human-human and the mouse-mouse pair (mean within).
Differentially spliced ('divergent'): Wilcoxon P adjust <= 0.05, mean H-M > 2 x mean within and mean H-M >= 0.1.
All other testable events: 'inconclusive'.
There are no confidence levels: status_high, status_high_low and status_confidence carry the same class, so that the
downstream scripts of the separation version can be reused.

Output: events/<variant>_anova/classification/{events_annotation, event_status_by_cell, summary_by_cell}.tsv,
        event_tests.tsv (per event x cell type: junction, ANOVA, Wilcoxon and effect sizes)
Usage: classify_anova_116.py <variant> (id50, id70, id80, id50_rbh)
"""
import itertools
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import f_oneway, mannwhitneyu
from statsmodels.stats.multitest import multipletests

BASE = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/'
CELLS = ['CD4T', 'CD8T', 'NveB', 'NK', 'Mono']
DATASETS = ['H1', 'H2', 'H3', 'M1', 'M2']
HUMAN, MOUSE = ['H1', 'H2', 'H3'], ['M1', 'M2']
MIN_READS, MIN_SAMPLES = 20, 2
FDR, RANGE, RATIO, MIN_DPSI = 0.05, 0.1, 2.0, 0.1
PAIRS = list(itertools.combinations(DATASETS, 2))
HM_PAIRS = [p for p in PAIRS if p[0][0] != p[1][0]]
WITHIN_PAIRS = [p for p in PAIRS if p[0][0] == p[1][0]]
LINKS = ['AS_clusters_value.txt', 'AS_clusters_value_confounders.txt', 'junction_presence.tsv', 'effects',
         'effects_confounders', 'leafcutter']


def classify_cell(counts, design, clu_all, cell):
    smp = design.index[design['cell'] == cell].intersection(counts.columns)
    groups = {d: design.index[(design['cell'] == cell) & (design['dataset'] == d)].intersection(smp)
              for d in DATASETS}
    tot = counts[smp].groupby(clu_all).transform('sum')
    psi = counts[smp] / tot.where(tot >= MIN_READS)
    n_ok = pd.DataFrame({d: psi[g].notna().sum(axis=1) for d, g in groups.items()})
    testable_j = (n_ok >= MIN_SAMPLES).all(axis=1).groupby(clu_all).transform('all')
    psi = psi[testable_j]
    clu = clu_all[testable_j]
    means = pd.DataFrame({d: psi[g].mean(axis=1) for d, g in groups.items()})
    rng = means.max(axis=1) - means.min(axis=1)
    junction = rng.groupby(clu).idxmax()                           # one junction per event: largest range
    max_range = rng.groupby(clu).max()
    rows = []
    for c, j in junction.items():
        v = {d: psi.loc[j, g].dropna().to_numpy() for d, g in groups.items()}
        allv = np.concatenate(list(v.values()))
        p_anova = 1.0 if np.ptp(allv) == 0 else f_oneway(*v.values()).pvalue
        h = np.concatenate([v[d] for d in HUMAN])
        m = np.concatenate([v[d] for d in MOUSE])
        p_wil = 1.0 if np.ptp(allv) == 0 else mannwhitneyu(h, m, alternative='two-sided').pvalue
        mu = means.loc[j]
        d_hm = np.mean([abs(mu[a] - mu[b]) for a, b in HM_PAIRS])
        d_wi = np.mean([abs(mu[a] - mu[b]) for a, b in WITHIN_PAIRS])
        rows.append({'cell': cell, 'cluster': c, 'junction': j, 'n_junctions': int((clu == c).sum()),
                     **{f'PSI_{d}': round(mu[d], 4) for d in DATASETS},
                     'max_range': max_range[c], 'anova_p': np.nan_to_num(p_anova, nan=1.0),
                     'wilcoxon_p': np.nan_to_num(p_wil, nan=1.0), 'mean_HM_dpsi': d_hm, 'mean_within_dpsi': d_wi})
    t = pd.DataFrame(rows)
    t['anova_p_adjust'] = multipletests(t['anova_p'], method='fdr_bh')[1]
    t['unchanged'] = (t['anova_p_adjust'] > FDR) & (t['max_range'] <= RANGE)
    t['wilcoxon_p_adjust'] = np.nan
    step2 = ~t['unchanged']
    t.loc[step2, 'wilcoxon_p_adjust'] = multipletests(t.loc[step2, 'wilcoxon_p'], method='fdr_bh')[1]
    t['ratio'] = t['mean_HM_dpsi'] / t['mean_within_dpsi'].replace(0, np.nan)
    t['DS'] = step2 & (t['wilcoxon_p_adjust'] <= FDR) & (t['mean_HM_dpsi'] > RATIO * t['mean_within_dpsi']) & \
        (t['mean_HM_dpsi'] >= MIN_DPSI)
    t['status'] = np.select([t['DS'], t['unchanged']], ['divergent', 'conserved'], 'inconclusive')
    return t


def main():
    variant = sys.argv[1]
    new = BASE + f'events/{variant}_anova/'
    os.makedirs(new + 'classification', exist_ok=True)
    os.makedirs(new + 'revision', exist_ok=True)
    for name in LINKS:
        if os.path.exists(BASE + f'events/{variant}/{name}') and not os.path.lexists(new + name):
            os.symlink(BASE + f'events/{variant}/{name}', new + name)
    old = BASE + f'events/{variant}/classification/'
    ann = pd.read_csv(old + 'events_annotation.tsv', sep='\t')
    ann.to_csv(new + 'classification/events_annotation.tsv', sep='\t', index=False)
    counts = pd.read_csv(BASE + f'events/{variant}/AS_clusters_value.txt', sep='\t', index_col=0)
    design = pd.read_csv(BASE + f'events/{variant}/leafcutter/sample_design.tsv', sep='\t').set_index('sample')
    design = design[design['dataset'].isin(DATASETS)]
    clu_all = pd.Series(counts.index.str.split(':').str[3], index=counts.index)
    tests = pd.concat([classify_cell(counts, design, clu_all, c) for c in CELLS], ignore_index=True)
    tests.to_csv(new + 'classification/event_tests.tsv', sep='\t', index=False, float_format='%.6g')
    status = pd.read_csv(old + 'event_status_by_cell.tsv', sep='\t')
    status = status.drop(columns=[c for c in ('status_confidence', 'status_high', 'status_high_low')
                                  if c in status.columns])
    status = status.merge(tests[['cell', 'cluster', 'status', 'junction', 'anova_p_adjust', 'wilcoxon_p_adjust',
                                 'mean_HM_dpsi', 'mean_within_dpsi', 'max_range']], on=['cell', 'cluster'], how='left')
    status['status'] = status['status'].fillna('not testable')
    for col in ('status_confidence', 'status_high', 'status_high_low'):
        status[col] = status['status']
    status = status.drop(columns='status')
    status.to_csv(new + 'classification/event_status_by_cell.tsv', sep='\t', index=False)
    summary = pd.concat([status.groupby('cell')[f'status_{n}'].value_counts().unstack(fill_value=0)
                         .add_prefix(f'{n}_') for n in ('high', 'high_low')], axis=1)
    for n in ('divergent', 'conserved'):
        summary[f'high_low_{n}_DS_within_species'] = (status['DS_within_species'] &
                                                     (status['status_high_low'] == n)).groupby(status['cell']).sum()
    summary.to_csv(new + 'classification/summary_by_cell.tsv', sep='\t')
    print(variant)
    print(summary[[c for c in summary.columns if c.startswith('high_') and not c.startswith('high_low')]].to_string())
    print('unique events: DS', status.loc[status['status_high'] == 'divergent', 'cluster'].nunique(),
          'unchanged', status.loc[status['status_high'] == 'conserved', 'cluster'].nunique(),
          'testable', status.loc[status['status_high'] != 'not testable', 'cluster'].nunique())


if __name__ == '__main__':
    main()
