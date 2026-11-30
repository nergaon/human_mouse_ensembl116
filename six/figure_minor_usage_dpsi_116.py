#!/usr/bin/env python3
"""
Candidate figure: minor isoform usage vs the human-mouse difference of each event, all immune cell types together.
A: skipped exons, y = human-mouse |dPSI| of the skipping junction; B: two-junction events (A3SS, A5SS, AFE, ALE),
y = human-mouse |dPSI| of the minor junction (lower mean dataset PSI over the six datasets in the cell type).
x: A, PSI of the skipping junction in human (mean of H1-H3, 0-100%); B, minor-product usage in human (minor_usage_116.py); human-mouse |dPSI| = |mean of the human dataset PSIs - mean of the mouse dataset PSIs|
(dataset PSI = mean over the samples with >= 20 JSRs in the event, as in the classification). Comparable events only;
each point = one event in one cell type, colored by cell type.
Output: revision_6ds/HN7/figures/work/Figure_minor_usage_vs_dpsi(_by_cell).pdf / .tif and Figure_minor_usage_vs_dpsi.tsv
(_by_cell: one panel per immune cell type)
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
    human = means[['H1', 'H2', 'H3']].mean(axis=1)
    gap = (human - means[['M1', 'M2', 'M3']].mean(axis=1)).abs()
    return gap, means.mean(axis=1), human


def event_dpsi(gap, mean_psi, clu, se, two, human=None):
    """Skipped exons: the skipping junction (the longest intron); two-junction events: the minor junction.
    With human: the mean human dataset PSI of that junction instead of the gap."""
    if human is not None:
        gap = human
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
                     usecols=['cell', 'cluster', 'symbol', 'event_type', 'status_high', 'minor_usage'])
    mu = mu[(mu['status_high'] != 'not testable') & mu['minor_usage'].notna() & mu['event_type'].isin(['SE'] + TWO)]
    se = set(mu.loc[mu['event_type'] == 'SE', 'cluster'])
    two = set(mu.loc[mu['event_type'].isin(TWO), 'cluster'])
    d = {}
    h = {}
    for cell in CELLS:
        gap, mp, hp = junction_psi(counts, design, clu, cell)
        d[cell] = event_dpsi(gap, mp, clu, se, two)
        h[cell] = event_dpsi(gap, mp, clu, se, two, human=hp)
    mu['abs_dpsi_hm'] = [d[c].get(k, np.nan) for c, k in zip(mu['cell'], mu['cluster'])]
    mu['junction'] = np.where(mu['event_type'] == 'SE', 'skipping', 'minor')
    # x: skipped exons, PSI of the skipping junction in human (0-100%); two-junction events, minor-product usage
    mu['human_skip_psi'] = [h[c].get(k, np.nan) if t == 'SE' else np.nan
                            for c, k, t in zip(mu['cell'], mu['cluster'], mu['event_type'])]
    mu['x'] = np.where(mu['event_type'] == 'SE', mu['human_skip_psi'], mu['minor_usage'])
    kinds = [('Skipped exons', mu['event_type'] == 'SE', 'PSI of the skipping junction in human (%)',
              'human-mouse |ΔPSI| of the skipping junction', 101),
             ('Two-junction events (A3SS, A5SS, AFE, ALE)', mu['event_type'].isin(TWO),
              'minor product usage in human (%)', 'human-mouse |ΔPSI| of the minor junction', 51)]

    def draw(ax, x, xlab, ylab, xmax, title, letter=None, size=4):
        x = x.sample(frac=1, random_state=0)            # random drawing order, so no cell type hides another
        ax.scatter(100 * x['x'], x['abs_dpsi_hm'], s=size, c=x['cell'].map(CELL_COLORS), alpha=0.55, lw=0,
                   rasterized=True)
        ax.set_title(title, fontsize=7)
        ax.set_xlim(-1, xmax)
        ax.set_ylim(-0.02, 1.0)
        ax.set_xlabel(xlab, fontsize=6.5)
        ax.set_ylabel(ylab, fontsize=6.5)
        ax.tick_params(labelsize=6)
        if letter:
            ax.text(-0.2, 1.06, letter, transform=ax.transAxes, fontsize=10, fontweight='bold')

    # all cell types together
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 3.3), gridspec_kw={'wspace': 0.5})
    for ax, letter, (title, sel, xlab, ylab, xmax) in zip(axes, 'AB', kinds):
        draw(ax, mu[sel], xlab, ylab, xmax, f'{title}\n(n = {sel.sum():,} events x cell types)', letter)
    fig.legend([Line2D([], [], marker='o', ls='', color=CELL_COLORS[c], markersize=4) for c in CELLS],
               [CELL_NAMES[c] for c in CELLS], loc='lower center', ncol=5, frameon=False, fontsize=6.5,
               bbox_to_anchor=(0.5, -0.06))
    save(fig, 'Figure_minor_usage_vs_dpsi')

    # one panel per cell type: row A skipped exons, row B two-junction events
    fig, axes = plt.subplots(2, 5, figsize=(7.2, 3.9), sharey=True, gridspec_kw={'wspace': 0.15, 'hspace': 0.75})
    for r, (title, sel, xlab, ylab, xmax) in enumerate(kinds):
        for k, cell in enumerate(CELLS):
            m = sel & (mu['cell'] == cell)
            ax = axes[r, k]
            draw(ax, mu[m], xlab if k == 2 else '', ylab.replace('human-mouse ', 'human-mouse\n') if k == 0 else '',
                 xmax, f'{CELL_NAMES[cell]} (n = {m.sum():,})', 'AB'[r] if k == 0 else None, size=3)
            if k == 0:
                ax.text(0, 1.32, title, transform=ax.transAxes, fontsize=7.5)
    save(fig, 'Figure_minor_usage_vs_dpsi_by_cell')
    out = mu.rename(columns={'status_high': 'classification', 'symbol': 'gene'})   # manuscript names (user, 2026-11-24)
    out['classification'] = out['classification'].replace({'divergent': 'DS', 'conserved': 'splicing conserved'})
    out.to_csv(OUT + 'Figure_minor_usage_vs_dpsi.tsv', sep='\t', index=False)


if __name__ == '__main__':
    main()
