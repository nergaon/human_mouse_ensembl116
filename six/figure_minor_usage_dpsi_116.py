#!/usr/bin/env python3
"""
Candidate figure: minor isoform usage vs the human-mouse difference of each event, all immune cell types together.
A: skipped exons, y = human-mouse |dPSI| of the skipping junction; B: two-junction events (A3SS, A5SS, AFE, ALE),
y = human-mouse |dPSI| of the minor junction (lower mean dataset PSI over the six datasets in the cell type).
x = minor isoform usage (%) of the event in the cell type (minor_usage_116.py: PSI of the less used isoform, averaged
over the six datasets); human-mouse |dPSI| = |mean of the human dataset PSIs - mean of the mouse dataset PSIs|
(dataset PSI = mean over the samples with >= 20 JSRs in the event, as in the classification). Comparable events only;
each point = one event in one cell type, colored by cell type.
Output: revision_6ds/figures/Figure_minor_usage_vs_dpsi.pdf / .tif and .tsv
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from figures_main_116 import CELL_LABEL, CELLS, ED, OUT, save

TWO = ['A3SS', 'A5SS', 'AFE', 'ALE']
CELL_COLORS = {'CD4T': '#0072B2', 'CD8T': '#56B4E9', 'NveB': '#009E73', 'NK': '#E69F00', 'Mono': '#CC79A7'}   # Okabe-Ito
CELL_NAMES = {'CD4T': 'CD4 T cells', 'CD8T': 'CD8 T cells', 'NveB': 'B cells', 'NK': 'NK cells', 'Mono': 'Monocytes'}
MIN_READS = 20




def junction_psi(counts, design, clu, cell):
    """Per junction: |mean human dataset PSI - mean mouse dataset PSI| and the mean of the six dataset PSIs."""
    smp = design.index[design['cell'] == cell].intersection(counts.columns)
    tot = counts[smp].groupby(clu).transform('sum')
    psi = counts[smp] / tot.where(tot >= MIN_READS)
    means = pd.DataFrame({d: psi[design.index[(design['cell'] == cell) & (design['dataset'] == d)]
                                 .intersection(smp)].mean(axis=1) for d in ('H1', 'H2', 'H3', 'M1', 'M2', 'M3')})
    gap = (means[['H1', 'H2', 'H3']].mean(axis=1) - means[['M1', 'M2', 'M3']].mean(axis=1)).abs()
    return gap, means.mean(axis=1)


def event_dpsi(gap, mean_psi, clu, se, two):
    """Skipped exons: the skipping junction (the longest intron); two-junction events: the minor junction."""
    j = gap.index.to_series()
    length = j.str.split(':').str[2].astype(int) - j.str.split(':').str[1].astype(int)
    m = clu.isin(se)
    skip = length[m].groupby(clu[m]).idxmax()
    m = clu.isin(two) & mean_psi.notna()
    minor = mean_psi[m].groupby(clu[m]).idxmin()
    return pd.concat([pd.Series(gap.loc[skip.values].values, index=skip.index),
                      pd.Series(gap.loc[minor.values].values, index=minor.index)])


def main():
    counts = pd.read_csv(ED + 'AS_clusters_value.txt', sep='\t', index_col=0)
    clu = pd.Series(counts.index.str.rsplit(':', n=1).str[1], index=counts.index)
    design = pd.read_csv(ED + 'sample_design.tsv', sep='\t').set_index('sample')
    mu = pd.read_csv(ED + 'revision/minor_usage_by_event.tsv', sep='\t',
                     usecols=['cell', 'cluster', 'event_type', 'status_high', 'minor_usage'])
    mu = mu[(mu['status_high'] != 'not testable') & mu['minor_usage'].notna() & mu['event_type'].isin(['SE'] + TWO)]
    se = set(mu.loc[mu['event_type'] == 'SE', 'cluster'])
    two = set(mu.loc[mu['event_type'].isin(TWO), 'cluster'])
    d = {}
    for cell in CELLS:
        gap, mp = junction_psi(counts, design, clu, cell)
        d[cell] = event_dpsi(gap, mp, clu, se, two)
    mu['abs_dpsi_hm'] = [d[c].get(k, np.nan) for c, k in zip(mu['cell'], mu['cluster'])]
    mu['junction'] = np.where(mu['event_type'] == 'SE', 'skipping', 'minor')
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3), sharex=True, sharey=True, gridspec_kw={'wspace': 0.08})
    panels = [('A', 'Skipped exons', mu['event_type'] == 'SE', 'human-mouse |ΔPSI| of the skipping junction'),
              ('B', "Two-junction events (A3SS, A5SS, AFE, ALE)", mu['event_type'].isin(TWO),
               'human-mouse |ΔPSI| of the minor junction')]
    for ax, (letter, title, sel, ylab) in zip(axes, panels):
        x = mu[sel].sample(frac=1, random_state=0)            # random drawing order, so no cell type hides another
        ax.scatter(100 * x['minor_usage'], x['abs_dpsi_hm'], s=4, c=x['cell'].map(CELL_COLORS), alpha=0.55, lw=0,
                   rasterized=True)
        ax.set_title(f'{title}\n(n = {len(x):,} events x cell types)', fontsize=7)
        ax.set_xlim(-1, 51)
        ax.set_ylim(-0.02, 1.0)
        ax.set_xlabel('minor isoform usage (%)', fontsize=7)
        ax.tick_params(labelsize=6)
        ax.set_ylabel(ylab, fontsize=7)
        ax.text(-0.12, 1.06, letter, transform=ax.transAxes, fontsize=10, fontweight='bold')
    axes[1].set_ylabel('human-mouse |ΔPSI| of the minor junction', fontsize=7)
    axes[1].yaxis.set_tick_params(labelleft=True)
    fig.legend([Line2D([], [], marker='o', ls='', color=CELL_COLORS[c], markersize=4) for c in CELLS],
               [CELL_NAMES[c] for c in CELLS], loc='lower center', ncol=5, frameon=False, fontsize=6.5,
               bbox_to_anchor=(0.5, -0.06))
    save(fig, 'Figure_minor_usage_vs_dpsi')
    mu.to_csv(OUT + 'Figure_minor_usage_vs_dpsi.tsv', sep='\t', index=False)
    print(mu.groupby(mu['event_type'].eq('SE'))[['minor_usage', 'abs_dpsi_hm']].median().round(3).to_string())


if __name__ == '__main__':
    main()
