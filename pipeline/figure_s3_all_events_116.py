#!/usr/bin/env python3
"""
Figure S3 (user, 2026-12-02; replaces the all-events version of figures_main_116.figure2, then numbered S2):
  A  number of comparable events in every single comparison: in each immune cell type the three human-human, three
     mouse-mouse and nine human-mouse dataset pairs and the human-mouse classification over all six datasets
     (6 ds), then human vs mouse fibroblasts (Fb)
  B  the same comparisons: % of the comparable events that are differentially spliced, splicing conserved or
     inconclusive (single pairs: LeafCutter rule of Figure S1; six datasets: the classification of Figure 1C)
  C, D  events that are differentially spliced or splicing conserved in exactly two immune cell types: C, the events
     differentially spliced in at least one of them; D, the others; status in each cell type and in fibroblasts,
     one row per event, labelled by gene
Output: revision_6ds/HN7/figures/Figure_S3.pdf / .tif (then combine_figures_116.sh and relabel_figures_116.py)
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

import figures_hn2_116 as H
from figures_main_116 import (CELL_LABEL, CELLS, HC_COLORS, KIND_COLORS, NOT_TESTABLE, STATUS, STATUS_COLORS,
                              heatmap, label)

PAIRS = {'HH': ['H1_H2', 'H1_H3', 'H2_H3'], 'MM': ['M1_M2', 'M1_M3', 'M2_M3'],
         'cross': [f'H{h}_M{m}' for h in (1, 2, 3) for m in (1, 2, 3)]}
SIX = '6 ds'


def bars_data(ev, status):
    """[(group, x label, kind, n comparable, {class: %})] in plotting order."""
    out = []
    for c in CELLS:
        e = ev[ev['cell'] == c]
        for k, comps in PAIRS.items():
            for comp in comps:
                s = e.loc[(e['comparison'] == comp) & (e[STATUS] != 'not_testable'), STATUS]
                out.append((c, comp.replace('_', '-'), k, len(s), (s.value_counts(normalize=True) * 100).to_dict()))
        s = status.loc[(status['cell'] == c) & (status['status_high'] != 'not testable'), 'status_high']
        pct = (s.value_counts(normalize=True) * 100).rename({'divergent': 'DS', 'conserved': 'equivalent'}).to_dict()
        out.append((c, SIX, 'six', len(s), pct))
    s = ev.loc[(ev['comparison'] == 'FH_FM') & (ev[STATUS] != 'not_testable'), STATUS]
    out.append(('Fibro', 'FH-FM', 'fib', len(s), (s.value_counts(normalize=True) * 100).to_dict()))
    return out


def main():
    ev, status = H.load()
    rows = bars_data(ev, status)
    x, xs, groups = 0.0, [], {}
    for i, (g, *_r) in enumerate(rows):
        if i and g != rows[i - 1][0]:
            x += 1.2                                    # gap between cell types
        elif i and rows[i - 1][2] != _r[1] and g != 'Fibro':
            x += 0.4                                    # small gap between kinds of comparison
        xs.append(x)
        groups.setdefault(g, []).append(x)
        x += 1
    fig = plt.figure(figsize=(7.2, 9.6))
    gs = fig.add_gridspec(3, 2, height_ratios=[0.6, 1.0, 2.9], hspace=0.28, wspace=0.9,
                          left=0.09, right=0.97, top=0.95, bottom=0.04)
    axa = fig.add_subplot(gs[0, :])
    axb = fig.add_subplot(gs[1, :], sharex=axa)
    kcol = {**KIND_COLORS, 'six': '#4d4d4d', 'fib': '#8c6d31'}
    for xi, (g, lab, k, n, pct) in zip(xs, rows):
        axa.bar(xi, n, width=0.8, color=kcol[k], linewidth=0)
        bottom = 0
        colors = ({'DS': HC_COLORS['divergent'], 'equivalent': HC_COLORS['conserved'],
                   'inconclusive': HC_COLORS['inconclusive']} if k == 'six' else STATUS_COLORS)
        for s_, c in colors.items():
            v = pct.get(s_, 0)
            axb.bar(xi, v, bottom=bottom, width=0.8, color=c, linewidth=0)
            bottom += v
    axa.set_ylabel('Comparable\nevents', fontsize=7)
    axa.tick_params(axis='x', bottom=False, labelbottom=False)
    axa.tick_params(axis='y', labelsize=6)
    for s in ('top', 'right'):
        axa.spines[s].set_visible(False)
        axb.spines[s].set_visible(False)
    for g, gx in groups.items():
        axa.text(np.mean(gx), axa.get_ylim()[1] * 1.02, CELL_LABEL.get(g, g) if g != 'Fibro' else 'Fb',
                 ha='center', va='bottom', fontsize=7, fontweight='bold')
    axb.set_ylim(0, 100)
    axb.set_ylabel('% of comparable events', fontsize=7)
    axb.set_xticks(xs, [r[1] for r in rows], rotation=90, fontsize=4)
    axb.tick_params(axis='x', length=0, pad=1)
    axb.tick_params(axis='y', labelsize=6)
    axb.set_xlim(xs[0] - 0.8, xs[-1] + 0.8)
    label(axa, 'A', x=-0.06, y=1.1)
    label(axb, 'B', x=-0.06, y=1.04)
    ka = [Patch(color=kcol[k]) for k in ('HH', 'MM', 'cross', 'six', 'fib')]
    axa.legend(ka, ['Human-human pairs', 'Mouse-mouse pairs', 'Human-mouse pairs', 'Six datasets (Figure 1C)',
                    'Fibroblasts'], fontsize=5.5, frameon=False, ncol=5, loc='lower center',
               bbox_to_anchor=(0.5, 1.12), handlelength=1.2, columnspacing=1.0)
    kb = [Patch(color=STATUS_COLORS['DS']), Patch(color=STATUS_COLORS['equivalent']),
          Patch(color=STATUS_COLORS['inconclusive']), Patch(color=HC_COLORS['divergent']),
          Patch(color=HC_COLORS['conserved'])]
    axb.legend(kb, ['Differentially spliced (pair)', 'Splicing conserved (pair)', 'Inconclusive',
                    'Differentially spliced (six datasets)', 'Splicing conserved (six datasets)'],
               fontsize=5.5, frameon=False, ncol=5, loc='lower center', bbox_to_anchor=(0.5, 1.0),
               handlelength=1.2, columnspacing=0.8)
    fib = ev[ev['comparison'] == 'FH_FM'].set_index('cluster')[STATUS]
    for k, (cls, title) in enumerate((('divergent', 'Differentially spliced in at least one'),
                                      ('conserved', 'Splicing conserved only'))):
        ax = fig.add_subplot(gs[2, k])
        n = heatmap(ax, status, 'status_high', fib, (2, 2), only=cls, genes=True)
        ax.set_title(f'Classified in exactly two immune cell types:\n{title.lower()} (n = {n})', fontsize=6.5,
                     pad=16)
        label(ax, 'CD'[k], x=-0.45, y=1.04)
        row_pt = ax.get_position().height * fig.get_figheight() * 72 / max(n, 1)   # height of one row (pt)
        ax.tick_params(axis='y', labelsize=min(5.0, 0.95 * row_pt))
    leg = [Patch(color=STATUS_COLORS['DS']), Patch(color=STATUS_COLORS['equivalent']),
           Patch(color=STATUS_COLORS['inconclusive']), Patch(facecolor=NOT_TESTABLE, edgecolor='#bdbdbd', lw=0.5)]
    fig.legend(leg, ['Differentially spliced', 'Splicing conserved', 'Inconclusive', 'Not comparable'],
               fontsize=6, frameon=False, ncol=4, loc='lower center', bbox_to_anchor=(0.55, 0.005))
    fig.text(0.02, 0.005, 'Figure S3', fontsize=8)
    fig.savefig(H.OUT + 'Figure_S3.pdf')
    fig.savefig(H.OUT + 'Figure_S3.tif', dpi=300, pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)
    print('wrote Figure_S3')


if __name__ == '__main__':
    main()
