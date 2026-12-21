#!/usr/bin/env python3
"""
Main and new supplementary figures of the HN2 figure set (PI layout of Main_figures_rebuttal_TS1.pdf, 2026-11-29):

  Figure 1   A orthology schematic (submitted figure); B datasets (immune cell types and fibroblasts);
             C classification per cell type: example PSI bars of a differentially spliced and a splicing conserved
             event in three human and three mouse datasets, with the criteria
  Figure 2   differentially spliced events: A % of comparable events per immune cell type and in fibroblasts;
             B number of junctions of the events per cell type; C UpSet; D heatmap (DS in >= 3 immune cell types);
             E, F USP16 (event diagram, JSR and PSI per sample)
  Figure 3   splicing conserved events: A-D as in Figure 2; E dPSI as in Figure 2E; F, G SRSF7 skipped exon (the minor
             product usage panels were removed, user 2026-11-30)
  Figure 4   fibroblasts (figures_main_116.figure6)
  Figure 5   MED17 (assemble_gene_figures_116)
  Figure S3  classification by number of junctions, all five immune cell types
  Figure S12 classification in single dataset pairs: human-human, mouse-mouse, human-mouse and fibroblasts
  Figure S13 amplitude of the differences: cumulative max|dPSI|, PSI correlation, PSI density (NK)
Output: ensembl116/revision_6ds/HN7/figures/work/HN2/Figure_<n>.pdf / .tif
Usage: figures_hn2_116.py
"""
import os
import subprocess

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from PIL import Image
from scipy import stats

import figures_main_116 as FM
from figures_main_116 import (CELL_LABEL, CELLS, ED, HC_COLORS, KIND_COLORS, KIND_LABEL, NOT_TESTABLE, STATUS,
                              STATUS_COLORS, heatmap, kind, label, status_bars, upset)

OUT = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN7/figures/'   # the HN7 figure set
SUB = ''   # HN7: every figure is written to OUT
UP = '/gpfs0/tals/users/nergaon/home/.claude/uploads/local_8a84ed4e-ab88-45b4-b7d9-0727a9d85737/'
PANELS = FM.OUT + 'panels/'
NAME = {'divergent': 'Differentially spliced', 'conserved': 'Splicing conserved'}
# number of junctions: sequential ramps, light (2 junctions) to dark (>= 7), green for DS and blue for conserved
RAMP = {'divergent': ['#a1d99b', '#74c476', '#41ab5d', '#238b45', '#006d2c', '#00441b'],
        'conserved': ['#9ecae1', '#6baed6', '#4292c6', '#2171b5', '#08519c', '#08306b']}
MAX_J = 7


def save(fig, name):
    FM.save(fig, SUB + name)


def crop_white(im, pad=10):
    g = np.asarray(im.convert('L'))
    ys, xs = np.where(g < 245)
    return im.crop((max(xs.min() - pad, 0), max(ys.min() - pad, 0), min(xs.max() + pad, im.size[0]),
                    min(ys.max() + pad, im.size[1])))


def image_ax(fig, rect_or_spec, im, letter=None, lx=-0.02, ly=1.0):
    ax = fig.add_subplot(rect_or_spec) if not isinstance(rect_or_spec, list) else fig.add_axes(rect_or_spec)
    ax.imshow(im, interpolation='lanczos')
    ax.set_anchor('W')
    ax.axis('off')
    if letter:
        ax.text(lx, ly, letter, transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom', ha='right')
    return ax


# ------------------------------------------------------------------ data
def load():
    ev = pd.read_csv(ED + 'effects/event_effects.tsv', sep='\t')
    ev['kind'] = ev['comparison'].map(kind)
    status = pd.read_csv(ED + 'classification/event_status_by_cell.tsv', sep='\t')
    ids = pd.read_csv(ED + 'AS_clusters_value.txt', sep='\t', usecols=[0]).iloc[:, 0]
    nj = ids.str.rsplit(':', n=1).str[1].value_counts()
    status['junctions'] = status['cluster'].map(nj)
    return ev, status


def class_bars(ax, status, fib, cls, counts=True):
    """Number of events of the class in each immune cell type (the number above the bar; fibroblasts are in Figure 4)."""
    t = status[status['status_high'] != 'not testable']
    n = [int((t.loc[t['cell'] == c, 'status_high'] == cls).sum()) for c in CELLS]
    x = np.arange(len(n))
    ax.bar(x, n, color=HC_COLORS[cls], width=0.7)
    for xi, k in zip(x, n):
        ax.text(xi, k + max(n) * 0.015, f'{k:,}', ha='center', va='bottom', fontsize=5)
    ax.set_xticks(x, [CELL_LABEL[c] for c in CELLS])
    ax.set_title(f'{NAME[cls]} events', fontsize=7)
    ax.set_ylabel('Number of events')
    ax.set_ylim(0, max(n) * 1.15)


def junction_bars(ax, status, cls):
    """By the number of junctions in the event (x groups), one bar per immune cell type: % of the comparable events
    with that number of junctions in that cell type that are in the class."""
    t = status[status['status_high'] != 'not testable'].copy()
    t['j'] = t['junctions'].clip(upper=MAX_J)
    js = list(range(2, MAX_J + 1))
    pct = t.groupby(['j', 'cell'])['status_high'].apply(lambda s: 100 * (s == cls).mean()).unstack() \
        .reindex(index=js, columns=CELLS).fillna(0)
    x = np.arange(len(js))
    w = 0.16
    shades = RAMP[cls][1:]   # five shades of the class color, light (T4) to dark (Mo)
    for k, c in enumerate(CELLS):
        ax.bar(x + (k - 2) * w, pct[c].values, width=w, color=shades[k], label=CELL_LABEL[c])
    ax.set_xticks(x, [str(j) if j < MAX_J else f'≥{MAX_J}' for j in js])
    ax.set_xlabel('Junctions in the event')
    ax.set_ylabel('% of comparable events')
    ax.set_ylim(0, pct.values.max() * 1.15)
    ax.set_title(f'{NAME[cls]}, by number of junctions', fontsize=7, pad=14)
    ax.legend(fontsize=5, frameon=False, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=5,
              handlelength=0.9, handleheight=0.8, columnspacing=0.6, handletextpad=0.3)


def event_dpsi(status, ev_order, cls='divergent'):
    """Signed dPSI (mean of the three human dataset PSIs - mean of the three mouse) of one junction per event, in each
    immune cell type in which the event is comparable, and in fibroblasts (FH - FM). The junction is the junction with
    the largest human-mouse difference (species_junction) in most of the cell types in which the event is in cls."""
    je = pd.read_csv(ED + 'effects/junction_effects.tsv', sep='\t',
                     usecols=['intron', 'comparison', 'cell', 'cluster', 'psi1', 'psi2', 'testable'])
    ds = status[status['status_high'] == cls]
    junc = ds.groupby('cluster')['species_junction'].agg(lambda x: x.value_counts().index[0]).reindex(ev_order)
    je = je[je['intron'].isin(set(junc.dropna()))]
    hm = je[je['comparison'].str.match(r'^H\d_M\d$')].copy()
    hm['H'], hm['M'] = hm['comparison'].str[:2], hm['comparison'].str[3:]
    hpsi = hm.groupby(['cell', 'intron', 'H'])['psi1'].mean().groupby(['cell', 'intron']).mean()
    mpsi = hm.groupby(['cell', 'intron', 'M'])['psi2'].mean().groupby(['cell', 'intron']).mean()
    d = (hpsi - mpsi).rename('dpsi').reset_index()
    comp = status[status['status_high'] != 'not testable'][['cell', 'cluster']]
    d['cluster'] = d['intron'].str.rsplit(':', n=1).str[1]
    d = d[d['intron'].isin(set(junc))].merge(comp, on=['cell', 'cluster'])
    w = d.pivot_table(index='cluster', columns='cell', values='dpsi').reindex(index=ev_order, columns=CELLS)
    fb = je[(je['comparison'] == 'FH_FM') & je['testable'].astype(str).eq('True')].set_index('intron')
    w['Fibro'] = junc.map(fb['psi1'] - fb['psi2']).values
    return w


def dpsi_heatmap(ax, cax, w, F1, absolute=False):
    """absolute: |dPSI| on a one-hue sequential scale, 0 to 0.6 (Figure 2E, user 2026-12-02); otherwise the signed
    dPSI on the mouse-human diverging scale."""
    from matplotlib.colors import LinearSegmentedColormap
    if absolute:
        cmap = LinearSegmentedColormap.from_list('abs', ['#f2f0f7', '#9e9ac8', '#54278f', '#2d0a4e'])
        vmin, vmax = 0, 0.6
    else:
        cmap = LinearSegmentedColormap.from_list('hm', [F1.MOUSE_EC, '#f7f7f7', F1.HUMAN_EC])
        vmin, vmax = -0.6, 0.6
    cmap.set_bad(NOT_TESTABLE)
    im = ax.imshow(np.ma.masked_invalid(w.values.astype(float)), aspect='auto', cmap=cmap, vmin=vmin, vmax=vmax,
                   interpolation='none')
    ax.set_yticks([])
    ax.set_xticks(range(w.shape[1]))
    ax.set_xticklabels([CELL_LABEL[c] for c in w.columns], rotation=45, ha='left', fontsize=4.5)
    ax.xaxis.tick_top()
    ax.tick_params(axis='x', length=1, width=0.3, pad=1)
    ax.axvline(len(CELLS) - 0.5, color='white', lw=3)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = plt.colorbar(im, cax=cax, orientation='horizontal', ticks=[0, 0.3, 0.6] if absolute else [-0.6, 0, 0.6])
    cb.ax.tick_params(labelsize=4.5, length=1.5, width=0.3, pad=1)
    cb.outline.set_linewidth(0.3)
    if absolute:
        cb.ax.set_xticklabels(['0', '0.3', '≥0.6'])
        cax.set_title('|ΔPSI|', fontsize=5, pad=2)
        return
    cax.set_title('ΔPSI (human − mouse)', fontsize=5, pad=2)
    cax.text(-0.1, -3.0, '← mouse', transform=cax.transAxes, fontsize=4.5, color=F1.MOUSE_EC, ha='left', va='top')
    cax.text(1.1, -3.0, 'human →', transform=cax.transAxes, fontsize=4.5, color=F1.HUMAN_EC, ha='right', va='top')


def heatmap_legend(ax):
    entries = [(Patch(facecolor=STATUS_COLORS['DS'], linewidth=0), 'Differentially spliced'),
               (Patch(facecolor=STATUS_COLORS['equivalent'], linewidth=0), 'Splicing conserved'),
               (Patch(facecolor=STATUS_COLORS['inconclusive'], linewidth=0), 'Inconclusive'),
               (Patch(facecolor=NOT_TESTABLE, edgecolor='#bdbdbd', linewidth=0.5), 'Not comparable')]
    ax.legend(*zip(*entries), fontsize=5, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.004),
              ncol=1, handlelength=1.2, handleheight=0.9, labelspacing=0.25)


def usp16_images():
    page = Image.open(load_pdf(UP + 'figure_3_v11_USP16.pdf')).convert('RGB')
    page = page.resize((2480, int(page.size[1] * 2480 / page.size[0])))
    a = page.crop((0, 0, page.size[0], 1469 - 15))
    w = a.size[0]
    a.paste('white', (0, 0, int(0.065 * w), int(0.09 * a.size[1])))    # the submitted panel letter
    return crop_white(a), crop_white(Image.open(PANELS + 'USP16_clu_52830.png').convert('RGB'))


def load_pdf(path):
    out = OUT + 'tmp_src'
    subprocess.run(['pdftoppm', '-r', '300', '-png', '-f', '1', '-l', '1', '-singlefile', path, out], check=True)
    return out + '.png'


def minor_usage_panels(ax_pct, ax_n):
    from minor_usage_116 import BINS, BIN_LABELS
    u = pd.read_csv(ED + 'revision/minor_usage_by_event.tsv', sep='\t')
    u = u[(u['status_high'] != 'not testable') & u['minor_usage'].notna()].copy()
    u['bin'] = pd.cut(u['minor_usage'], BINS, labels=BIN_LABELS)
    nb = len(BIN_LABELS)
    g = u.groupby('bin', observed=False)['status_high']
    x = np.arange(nb)
    for cls in ('divergent', 'conserved'):
        ax_pct.plot(x, g.apply(lambda s: 100 * (s == cls).mean()).values, '-', color=HC_COLORS[cls], marker='o',
                    ms=2.5, lw=1, label=NAME[cls])
    ax_pct.set_ylabel('% of comparable classifications')
    ax_pct.legend(fontsize=5, frameon=False, loc='upper left')
    tot = g.size().values
    w = 0.38
    for k, cls in enumerate(('divergent', 'conserved')):
        v = g.apply(lambda s: (s == cls).sum()).values
        ax_n.bar(x + (k - 0.5) * w, v, width=w, color=HC_COLORS[cls], label=NAME[cls])
        for xi, vi in zip(x + (k - 0.5) * w, v):
            ax_n.text(xi, vi + 4, str(vi), ha='center', va='bottom', fontsize=4, rotation=90)
    ax_n.set_ylim(0, 520)
    tr = ax_n.get_xaxis_transform()
    for xi, t in zip(x, tot):   # comparable classifications in the bin, above the axes
        ax_n.text(xi, 1.02, f'{t:,}', transform=tr, ha='center', va='bottom', fontsize=4.2, rotation=90,
                  color='#555555')
    ax_n.text(-0.9, 1.02, 'n', transform=tr, ha='right', va='bottom', fontsize=5, color='#555555')
    ax_n.set_ylabel('Classifications (event x cell type)')
    for ax in (ax_pct, ax_n):
        ax.set_xticks(x, BIN_LABELS, rotation=45, ha='right', fontsize=5)
        ax.set_xlabel('Minor product usage in human (%)')


def class_figure(ev, status, cls, name):
    fib = ev[ev['comparison'] == 'FH_FM'].set_index('cluster')[STATUS]
    conserved = cls == 'conserved'
    fig = plt.figure(figsize=(7.2, 8.6 if conserved else 10.2))
    heights = [1, 1.15, 2.5] if conserved else [1, 1.15, 2.6]   # no minor product usage panels (user, 2026-11-30)
    # Figure 3: no heatmaps (D, E removed, user 2026-12-02); the panels use the full width
    widths = [1] if conserved else [2.55, 0.27, 0.62, 0.42]
    gs = fig.add_gridspec(len(heights), len(widths), width_ratios=widths, height_ratios=heights,
                          hspace=0.4 if conserved else 0.55,
                          wspace=0.04)
    row = gs[0, 0].subgridspec(1, 3 if conserved else 2, width_ratios=[1, 1.15, 0.5] if conserved else [1, 1.15],
                               wspace=0.55)
    ax = fig.add_subplot(row[0]); class_bars(ax, status, fib, cls, counts=True); label(ax, 'A', x=-0.3)
    ax = fig.add_subplot(row[1]); junction_bars(ax, status, cls); label(ax, 'B', x=-0.42)
    a1 = upset(fig, gs[1, 0], status, 'status_high', cls, HC_COLORS[cls], NAME[cls])
    label(a1, 'C', x=-0.08)
    if conserved:
        a = crop_white(Image.open(PANELS + 'CCAR2_clu_87415_A.png').convert('RGB'))
        b = crop_white(Image.open(PANELS + 'CCAR2_clu_87415.png').convert('RGB'))
        sub = gs[2, 0].subgridspec(2, 1, height_ratios=[0.8, 1], hspace=0.08)
        image_ax(fig, sub[0], a, 'D')
        image_ax(fig, sub[1], b, 'E')
        fig.text(0.02, 0.06, name.replace('_', ' '), fontsize=8)
        save(fig, name)
        return None
    hm = fig.add_subplot(gs[:, 2])
    rows = []
    # SC: all five cell types (221 events are SC in >= 3, too many to label; user, 2026-11-30); DS: >= 3
    span = (5, 5) if conserved else (3, 5)
    n = heatmap(hm, status, 'status_high', fib, span, only=cls, genes=True, rows_out=rows)
    where = 'in all five\nimmune\ncell types' if conserved else 'in ≥3 immune\ncell types'
    hm.set_title(f'{NAME[cls]}\n{where} (n = {n})', fontsize=6, pad=20)
    heatmap_legend(hm)
    pos = hm.get_position()
    fig.text(pos.x0 - 0.075, pos.y1 + 0.03, 'D', fontsize=10, fontweight='bold', va='bottom')
    if True:
        import figure1_116 as F1
        hd = fig.add_subplot(gs[:, 3])
        hd.set_title('|ΔPSI|', fontsize=6, pad=20)
        w = event_dpsi(status, rows[0]['Event'].tolist(), cls).abs()   # |dPSI| (user, 2026-12-02)
        w.to_csv(OUT + f'{name}E_dpsi.tsv'.replace('_', '_', 1), sep='\t', float_format='%.3f')
        p2 = hd.get_position()
        cax = fig.add_axes([p2.x0 + 0.1 * p2.width, p2.y0 - 0.022, 0.8 * p2.width, 0.006])
        dpsi_heatmap(hd, cax, w, F1, absolute=True)
        hd.set_ylim(hm.get_ylim())
        fig.text(p2.x0 - 0.004, pos.y1 + 0.03, 'E', fontsize=10, fontweight='bold', va='bottom')
    if conserved:
        a = crop_white(Image.open(PANELS + 'CCAR2_clu_87415_A.png').convert('RGB'))
        b = crop_white(Image.open(PANELS + 'CCAR2_clu_87415.png').convert('RGB'))
        sub = gs[2, :].subgridspec(2, 1, height_ratios=[0.55, 1], hspace=0.12)
        letters = 'FG'
    else:
        a = crop_white(Image.open(PANELS + 'SRRT_clu_82204_A.png').convert('RGB'))   # replaces USP16 (2026-11-30)
        b = crop_white(Image.open(PANELS + 'SRRT_clu_82204.png').convert('RGB'))
        sub = gs[2, 0].subgridspec(2, 1, height_ratios=[0.75, 1], hspace=0.1)
        letters = 'FG'
    image_ax(fig, sub[0], a, letters[0])
    image_ax(fig, sub[1], b, letters[1])
    fig.text(0.02, 0.06, name.replace('_', ' '), fontsize=8)
    save(fig, name)
    return n


# ------------------------------------------------------------------ Figure 1
def gap_panel(ax, psi, F1):
    """The separation criterion on one junction: dataset mean PSIs of a:c, within-species ranges and the gap."""
    mouse = [psi[d] for d in ('M1', 'M2', 'M3')]
    human = [psi[d] for d in ('H1', 'H2', 'H3')]
    for xpos, vals, ec, labs in ((0, mouse, F1.MOUSE_EC, ('M1', 'M2', 'M3')),
                                 (1, human, F1.HUMAN_EC, ('H1', 'H2', 'H3'))):
        ax.scatter([xpos] * 3, vals, s=16, color=F1.GREEN, edgecolor=ec, linewidth=0.9, zorder=3)
        lo, hi = min(vals), max(vals)
        bx = xpos - 0.28 if xpos == 0 else xpos + 0.28
        ax.plot([bx, bx], [lo, hi], color=ec, lw=1.2)
        for yy in (lo, hi):
            ax.plot([bx - 0.05, bx + 0.05], [yy, yy], color=ec, lw=1.2)
        ax.text(bx + (-0.08 if xpos == 0 else 0.08), (lo + hi) / 2, 'within', fontsize=5.8, color=ec,
                ha='right' if xpos == 0 else 'left', va='center', rotation=90)
    top, bot = min(mouse), max(human)
    ax.annotate('', xy=(0.5, bot), xytext=(0.5, top),
                arrowprops=dict(arrowstyle='<->', color='#333333', lw=1.0, shrinkA=0, shrinkB=0))
    for yy, x1, x2 in ((top, 0.08, 0.5), (bot, 0.5, 0.92)):
        ax.plot([x1, x2], [yy, yy], color='#9e9e9e', lw=0.6, ls=(0, (2, 2)))
    ax.text(0.55, (top + bot) / 2, 'gap', fontsize=6.5, ha='left', va='center', fontweight='bold')
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0, 1)
    ax.set_xticks([0, 1], ['M', 'H'], fontsize=7.5)
    ax.get_xticklabels()[0].set_color(F1.MOUSE_EC)
    ax.get_xticklabels()[1].set_color(F1.HUMAN_EC)
    ax.tick_params(axis='x', length=0)
    ax.set_yticks([0, 0.5, 1])
    ax.tick_params(axis='y', labelsize=6.5)
    ax.set_ylabel('a:c PSI (dataset mean)', fontsize=6.5)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    ax.set_title('gap > 1.5 × within', fontsize=7, pad=4)


def equiv_panel(ax, psi, F1):
    """The equivalence criterion on one junction: 90% CI of mean(human) - mean(mouse) dataset PSI within +-0.05."""
    from scipy import stats as st
    h = np.array([psi[d] for d in ('H1', 'H2', 'H3')])
    m = np.array([psi[d] for d in ('M1', 'M2', 'M3')])
    d = h.mean() - m.mean()
    vh, vm = h.var(ddof=1) / 3, m.var(ddof=1) / 3
    df = (vh + vm) ** 2 / (vh ** 2 / 2 + vm ** 2 / 2)
    half = st.t.ppf(0.95, df) * np.sqrt(vh + vm)
    ax.axhspan(-0.05, 0.05, color='#deebf7', zorder=0)
    for yy in (-0.05, 0.05):
        ax.axhline(yy, color='#2171b5', lw=0.8, ls=(0, (2, 2)))
    ax.axhline(0, color='#9e9e9e', lw=0.5)
    ax.errorbar([0], [d], yerr=[[half], [half]], fmt='o', color=F1.GREEN, ms=4, mec='#333333', mew=0.6,
                ecolor='#333333', elinewidth=1.1, capsize=3, zorder=3)
    ax.set_xlim(-1, 1)
    ax.set_ylim(-0.1, 0.1)
    ax.set_xticks([])
    ax.set_yticks([-0.1, -0.05, 0, 0.05, 0.1], ['−0.1', '−0.05', '0', '0.05', '0.1'])
    ax.tick_params(axis='y', labelsize=6)
    ax.set_ylabel('a:c ΔPSI (H − M)', fontsize=6.5, labelpad=1)
    for s in ('top', 'right', 'bottom'):
        ax.spines[s].set_visible(False)
    ax.set_title('90% CI within ±0.05', fontsize=7, pad=4)


# panel A schematic: exon blocks and junction arcs of the submitted figure (generate_figure1_A4_v6.py), in its
# native point coordinates (y down), now drawn as vectors instead of the cropped raster (HN13, user, 2026-12-16)
A_HUMAN_EXONS = [(78.48, 93.79), (176.48, 191.79), (268.34, 283.65)]
A_MOUSE_EXONS = [(90.73, 106.04), (158.10, 173.41), (237.72, 253.03)]
A_YH, A_YM = (50.34, 59.18), (115.05, 123.89)
A_ARCS = {
    'H12': [(93.794, 50.34), (101.260, 49.059), (108.450, 44.636), (115.639, 41.264), (122.276, 39.083),
            (128.913, 37.797), (135.549, 37.405), (142.186, 37.909), (148.823, 39.307), (155.459, 41.599),
            (162.372, 44.939), (169.562, 49.443), (176.475, 50.34)],
    'H23': [(191.786, 50.34), (198.956, 48.870), (205.613, 44.487), (212.270, 41.155), (218.415, 39.011),
            (224.560, 37.763), (230.705, 37.408), (236.850, 37.949), (242.995, 39.384), (249.140, 41.714),
            (255.797, 45.248), (262.454, 49.833), (268.343, 50.34)],
    'H13': [(93.794, 50.34), (104.886, 46.499), (115.394, 39.704), (125.902, 33.916), (136.410, 29.135),
            (146.918, 25.360), (157.426, 22.592), (167.934, 20.830), (177.858, 20.091), (187.198, 20.215),
            (196.539, 21.135), (207.047, 23.120), (217.554, 26.112), (228.062, 30.110), (238.570, 35.115),
            (249.078, 41.127), (259.586, 48.146), (268.343, 50.34)],
    'M12': [(106.043, 123.89), (111.266, 125.735), (116.141, 130.324), (120.842, 133.596), (125.369, 135.676),
            (129.548, 136.664), (131.637, 136.822), (133.726, 136.757), (137.905, 135.955), (142.083, 134.259),
            (146.610, 131.412), (151.311, 127.343), (156.360, 121.712), (158.102, 123.89)],
    'M23': [(173.413, 123.89), (179.650, 125.549), (185.457, 130.037), (191.049, 133.288), (196.426, 135.424),
            (201.588, 136.561), (206.749, 136.803), (211.911, 136.151), (217.073, 134.604), (222.450, 132.041),
            (228.042, 128.345), (233.849, 123.396), (237.720, 123.89)],
    'M13': [(106.043, 123.89), (114.851, 128.135), (123.659, 135.561), (132.026, 141.464), (139.953, 146.021),
            (147.880, 149.573), (155.807, 152.117), (163.734, 153.655), (171.221, 154.183), (178.267, 153.860),
            (185.754, 152.645), (193.681, 150.380), (201.608, 147.109), (209.535, 142.831), (217.462, 137.546),
            (225.830, 130.876), (234.638, 122.643), (237.720, 123.89)]}


def orthology_schematic(axA, F1):
    """Human exons a, b, c and their mouse orthologs a', b', c', with the three junction arcs in each species."""
    from matplotlib.patches import Rectangle
    green = '#6dbf6d'
    for (hx0, hx1), (mx0, mx1) in zip(A_HUMAN_EXONS, A_MOUSE_EXONS):
        for hx, mx in ((hx0, mx0), (hx1, mx1)):
            axA.plot([hx, mx], [A_YH[1], A_YM[0]], color='#999999', lw=0.6, ls=(0, (2, 2)), zorder=0)
    for exons, (y0, y1), labs in ((A_HUMAN_EXONS, A_YH, 'abc'), (A_MOUSE_EXONS, A_YM, ("a'", "b'", "c'"))):
        for (x0, x1), lab in zip(exons, labs):
            axA.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fc='#333333', ec='black', lw=0.8, zorder=4))
            axA.text((x0 + x1) / 2, y0 - 2.5, lab, ha='center', va='bottom', fontsize=10, zorder=5,
                     bbox=dict(fc='white', ec='none', pad=0.4))   # the label covers the dashed connectors
    axA.text(70, sum(A_YH) / 2, 'Human', ha='right', va='center', fontsize=10, fontweight='bold')
    axA.text(83, sum(A_YM) / 2, 'Mouse', ha='right', va='center', fontsize=10, fontweight='bold')
    for key, color, lw, z in (('H13', green, 1.2, 2), ('H12', F1.BLUE, 2.0, 3), ('H23', F1.ORANGE, 2.0, 3),
                              ('M13', green, 1.2, 2), ('M12', F1.BLUE, 2.0, 3), ('M23', F1.ORANGE, 2.0, 3)):
        axA.plot(*zip(*A_ARCS[key]), color=color, lw=lw, solid_capstyle='round', zorder=z)
    axA.set_xlim(30, 290)
    axA.set_ylim(160, 12)
    axA.set_aspect('equal')
    axA.axis('off')
    return green


def figure1():
    """Outline of the analysis: A orthologous exons and junctions, B datasets, C classification (three boxes;
    A and B separate boxes again, HN13, user, 2026-12-16)."""
    import figure1_116 as F1
    from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
    W, H = F1.W, 7.0
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis('off')
    yin = lambda inch: inch / H                       # inches from the bottom -> figure fraction
    xin = lambda inch: inch / W
    yb = lambda old: yin((old - 0.472) * 8.6 + 3.43)   # datasets block: old layout (8.6 in) -> new
    yc = lambda old: yin((old - 0.09) * 8.6 + 0.2)    # classification: old layout -> new
    boxes = {'A': (yin(5.27), yin(6.92), 'Orthologous alternative splicing events'),
             'B': (yin(3.27), yin(5.12), 'Datasets'),
             'C': (yc(0.095), yc(0.425), 'Human-mouse classification of each event in each immune cell type')}
    for k, (y0, y1, title) in boxes.items():
        ax.add_patch(FancyBboxPatch((0.04, y0), 0.92, y1 - y0, boxstyle='round,pad=0,rounding_size=0.025',
                                    fc='white', ec='#8c8c8c', lw=1.0))
        ax.text(0.015, y1, k, fontsize=13, fontweight='bold', va='top')
        ax.text(0.065, y1 - yin(0.1), title, fontsize=10, va='top')   # same x in every box (A and B aligned)
    # no arrow between B and C (HN13, user, 2026-12-16)
    # A: the orthology schematic, then the orthologous exons and the orthologous junctions next to it
    hA = 1.42
    axA = fig.add_axes([xin(0.9), yin(5.30), xin(hA * 260 / 148), yin(hA)])
    green = orthology_schematic(axA, F1)
    rows = [yin(6.30), yin(6.02), yin(5.74)]
    for x, head, items in ((4.30, 'Orthologous exons', [('#333333', "a / a'"), ('#333333', "b / b'"),
                                                         ('#333333', "c / c'")]),
                           (5.95, 'Orthologous junctions', [(F1.BLUE, "a:b / a':b'"), (F1.ORANGE, "b:c / b':c'"),
                                                             (green, "a:c / a':c'")])):
        ax.text(xin(x), yin(6.58), head, fontsize=10, fontweight='bold', va='center')
        for (col, lab), y in zip(items, rows):
            ax.add_patch(Rectangle((xin(x), y - yin(0.035)), xin(0.09), yin(0.07), fc=col, ec=col, lw=0))
            ax.text(xin(x + 0.14), y, lab, fontsize=10, va='center')
    # B: datasets
    ax.text(0.22, yb(0.612), 'Human', fontsize=10, fontweight='bold', ha='center', color=F1.HUMAN_EC)
    ax.text(0.70, yb(0.612), 'Mouse (one study per cell type)', fontsize=10, fontweight='bold', ha='center',
            color=F1.MOUSE_EC)
    for x, lab, acc in [(0.11, 'H1', 'GSE60424'), (0.22, 'H2', 'GSE115736'), (0.33, 'H3', 'GSE107011')]:
        F1.tag(ax, x, yb(0.580), lab, 'H', fs=9.5)
        ax.text(x, yb(0.560), acc, fontsize=7.5, ha='center', va='top')
    ax.text(0.22, yb(0.535), 'each with T4, T8, B, NK and Mo', fontsize=7.5, ha='center', va='top', color='#555555')
    mouse = {'B': ('GSE287527', 'GSE307667', 'GSE231772'), 'T4': ('GSE215775', 'GSE184496', 'GSE134322'),
             'T8': ('GSE313371', 'GSE263132', 'GSE284441'), 'NK': ('GSE261448', 'GSE236819', 'GSE180053'),
             'Mo': ('GSE261448', 'GSE254202', 'PRJNA797236')}
    xs = [0.62, 0.74, 0.86]
    for x, lab in zip(xs, ['M1', 'M2', 'M3']):
        F1.tag(ax, x, yb(0.580), lab, 'M', fs=9.5)
    for i, (cell, accs) in enumerate(mouse.items()):
        y = yb(0.556 - 0.0135 * i)
        ax.text(0.555, y, cell, fontsize=7.5, ha='right', va='center', fontweight='bold')
        for x, acc in zip(xs, accs):
            ax.text(x, y, acc, fontsize=7.5, ha='center', va='center')
    ax.plot([0.07, 0.93], [yb(0.488), yb(0.488)], color='#d0d0d0', lw=0.6)
    ax.text(0.5, yb(0.472), 'Fb: human and mouse dermal fibroblasts of the same study (E-MTAB-5919)', fontsize=8.5,
            ha='center', va='center')
    # C: two examples (one skipped exon, two isoforms) and the criteria
    rng = np.random.default_rng(3)
    ds = {'M1': 0.25, 'M2': 0.33, 'M3': 0.28, 'H1': 0.78, 'H2': 0.86, 'H3': 0.72}
    sc = {'M1': 0.59, 'M2': 0.62, 'M3': 0.60, 'H1': 0.61, 'H2': 0.60, 'H3': 0.62}
    order = ['M1', 'M2', 'M3', 'H1', 'H2', 'H3']   # M1, M2, M3 (HN13, user, 2026-12-16)
    # criteria wording (HN13, user, 2026-12-16)
    for x0, prof, noise, title, crit, color in (
            (0.09, ds, 0.015, 'Differentially spliced',
             ['Multi groups test: adjusted P ≤ 0.05 &',
              'pairwise adjusted P ≤ 0.05 in every human-mouse dataset pair &',
              '| mean human − mean mouse PSI | ≥ 0.1 &',
              '> 1.5 × every within-species difference.'], '#238b45'),
            (0.56, sc, 0.006, 'Splicing conserved',
             ['All junctions (90% confidence interval of',
              'mean human − mean mouse PSI) ≤ 0.05'], '#2171b5')):
        sub = fig.add_axes([x0, yc(0.215), 0.35, yc(0.35) - yc(0.215)])
        x, ticks = 0, []
        for k, d in enumerate(order):
            if k == 3:
                x += 0.8
            xs_ = [x + i * 0.85 for i in range(3)]
            ticks.append((np.mean(xs_), d))
            for xi in xs_:
                f = float(np.clip(prof[d] + rng.normal(0, noise), 0.02, 0.98))
                inc, skip = f / (1 + f), (1 - f) / (1 + f)
                sub.bar(xi, inc, color=F1.BLUE, width=0.72)
                sub.bar(xi, skip, bottom=inc, color=F1.GREEN, width=0.72)
                sub.bar(xi, inc, bottom=inc + skip, color=F1.ORANGE, width=0.72)
            x += 2.9
        sub.set_xticks([t for t, _ in ticks], [l for _, l in ticks], fontsize=8)
        sub.tick_params(axis='x', length=0)
        sub.set_yticks([0, 0.5, 1])
        sub.tick_params(axis='y', labelsize=7)
        sub.set_ylabel('PSI', fontsize=8)
        sub.set_ylim(0, 1)
        for sp in ('top', 'right'):
            sub.spines[sp].set_visible(False)
        sub.set_title(title, fontsize=10, fontweight='bold', color=color, pad=16)
        sub.text(0.25, 1.03, 'Mouse', transform=sub.transAxes, ha='center', va='bottom', fontsize=8,
                 color=F1.MOUSE_EC, fontweight='bold')
        sub.text(0.77, 1.03, 'Human', transform=sub.transAxes, ha='center', va='bottom', fontsize=8,
                 color=F1.HUMAN_EC, fontweight='bold')
        for i, line in enumerate(crit):
            ax.text(x0 + 0.175, yc(0.178 - 0.020 * i), line, fontsize=8, ha='center', va='top')
    ax.text(0.015, yin(0.02), 'Figure 1', fontsize=10, fontweight='bold')
    fig.savefig(OUT + 'Figure_1.pdf')
    fig.savefig(OUT + 'Figure_1.tif', dpi=300, pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)
    print('wrote Figure_1')


# ------------------------------------------------------------------ supplementary
def figure_s12(ev):
    """Classification in single dataset pairs (Figure 2A-C of the earlier layout)."""
    fib = ev[ev['comparison'] == 'FH_FM']
    fig, axes = plt.subplots(1, 3, figsize=(6.0, 2.6), gridspec_kw={'wspace': 0.35, 'width_ratios': [1, 1, 1.2]})
    for ax, k, t, letter, f in zip(axes, ('HH', 'MM', 'cross'), ('Human-Human', 'Mouse-Mouse', 'Human-Mouse'), 'ABC',
                                   (None, None, fib)):
        status_bars(ax, ev, k, t, f)
        label(ax, letter)
        if letter != 'A':
            ax.set_ylabel('')
    entries = [(Patch(facecolor=STATUS_COLORS[s], linewidth=0), FM.STATUS_LABEL[s]) for s in STATUS_COLORS]
    fig.legend(*zip(*entries), fontsize=6.5, frameon=False, loc='upper center', ncol=3, bbox_to_anchor=(0.5, 1.07))
    fig.text(0.02, -0.04, 'Figure S9', fontsize=8)
    save(fig, 'Figure_S9')    # HN7 numbering (S6, S10, S11 dropped, 2026-11-30)


def figure_s13(ev):
    """Amplitude of the splicing differences (Figure 3A, B, D of the earlier layout), x axis 0-1, legend and color bar."""
    jun = pd.read_csv(ED + 'effects/junction_effects.tsv', sep='\t')
    e = ev[ev['kind'].isin(['HH', 'MM', 'cross'])]
    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(3, 5, height_ratios=[1, 0.9, 1.1], hspace=0.75, wspace=0.15)
    common_by_cell = {}
    for i, cell in enumerate(CELLS):
        ax = fig.add_subplot(gs[0, i])
        ec = e[e['cell'] == cell]
        tested = ec[ec['testable']].groupby('cluster')['comparison'].nunique()
        common = tested[tested == ec['comparison'].nunique()].index
        common_by_cell[cell] = set(common)
        for comp, g in ec[ec['cluster'].isin(common)].groupby('comparison'):
            x = np.sort(g['max_abs_dpsi'].dropna())
            ax.step(np.r_[x, 1.0], np.r_[np.arange(1, len(x) + 1) / len(x), 1.0], where='post',
                    color=KIND_COLORS[kind(comp)], lw=0.9, alpha=0.85)
        ax.axvline(0.1, color='#6b6b6b', lw=0.6, ls=':')
        ax.set_xlim(0, 1)
        ax.set_xticks([0, 0.5, 1], ['0', '0.5', '1'])
        ax.set_ylim(0, 1.01)
        ax.set_title(f'{CELL_LABEL[cell]} (n={len(common)})', fontsize=7)
        ax.set_xlabel('event max |ΔPSI|')
        if i == 0:
            ax.set_ylabel('cumulative fraction of events')
            label(ax, 'A', x=-0.45)
        else:
            ax.tick_params(labelleft=False)
    handles = [plt.Line2D([], [], color=c, lw=1.5) for c in KIND_COLORS.values()]
    fig.legend(handles, KIND_LABEL.values(), title='Dataset pair', title_fontsize=7, loc='upper center', ncol=3,
               frameon=False, bbox_to_anchor=(0.5, 0.99), fontsize=7)
    row = gs[1, :].subgridspec(1, 2, width_ratios=[1.6, 1], wspace=0.3)
    ax = fig.add_subplot(row[0])
    keep = pd.DataFrame([(c, k) for c, ks in common_by_cell.items() for k in ks], columns=['cell', 'cluster'])
    jc = jun[jun['testable']].merge(keep, on=['cell', 'cluster'])
    corr = jc.groupby(['comparison', 'cell']).apply(
        lambda g: stats.pearsonr(g['psi1'], g['psi2'])[0]).rename('r').reset_index()
    corr = corr[corr['comparison'].map(kind).isin(KIND_COLORS)]
    offs = {'HH': -0.22, 'MM': 0.0, 'cross': 0.22}
    rng = np.random.default_rng(1)
    for _, r in corr.iterrows():
        k = kind(r['comparison'])
        ax.scatter(CELLS.index(r['cell']) + offs[k] + rng.uniform(-0.05, 0.05), r['r'], s=12,
                   color=KIND_COLORS[k], edgecolor='white', linewidth=0.3)
    ax.set_xticks(range(len(CELLS)), [CELL_LABEL[c] for c in CELLS])
    ax.set_ylabel('Pearson r of junction PSI')
    ax.set_ylim(0.65, 1.0)
    ax.legend([plt.Line2D([], [], marker='o', ls='', color=c, markersize=4) for c in KIND_COLORS.values()],
              KIND_LABEL.values(), fontsize=5.5, frameon=False, loc='lower left', ncol=3)
    label(ax, 'B', x=-0.1)
    pairs = [('H1_H2', 'H1 (GSE60424) PSI', 'H2 (GSE115736) PSI'), ('M2_M3', 'M2 PSI', 'M3 PSI'),
             ('H2_M1', 'Human (H2) PSI', 'Mouse (M1) PSI')]
    sgs = gs[2, :].subgridspec(1, 4, wspace=0.55, width_ratios=[1, 1, 1, 0.06])
    for i, (comp, xl, yl) in enumerate(pairs):
        ax = fig.add_subplot(sgs[i])
        j = jun[(jun['comparison'] == comp) & (jun['cell'] == 'NK') & jun['testable']]
        hb = ax.hexbin(j['psi1'], j['psi2'], gridsize=30, bins='log', cmap='Greys', mincnt=1, linewidths=0,
                       vmin=1, vmax=1000)
        ax.plot([0, 1], [0, 1], color=KIND_COLORS[kind(comp)], lw=1)
        r = stats.pearsonr(j['psi1'], j['psi2'])[0]
        ax.set_title(f'{KIND_LABEL[kind(comp)]}, NK: r = {r:.2f}', fontsize=7, color=KIND_COLORS[kind(comp)])
        ax.set_xlabel(xl)
        ax.set_ylabel(yl)
        ax.set_aspect('equal')
        if i == 0:
            label(ax, 'C', x=-0.35)
    cb = fig.colorbar(hb, cax=fig.add_subplot(sgs[3]))
    cb.set_label('junctions per bin', fontsize=6)
    cb.ax.tick_params(labelsize=5.5)
    fig.text(0.02, 0.0, 'Figure S9', fontsize=8)   # S10 until S9 (single pairs) was removed (user, 2026-12-02)
    save(fig, 'Figure_S9')


def figure_s3():
    from figure_status_by_junctions_116 import COLORS, NAMES, ORDER, data, draw
    pct, n = data()
    fig, axes = plt.subplots(1, len(CELLS), figsize=(7.6, 2.6), sharey=True, gridspec_kw={'wspace': 0.12})
    for i, (ax, cell) in enumerate(zip(axes, CELLS)):
        draw(ax, cell, pct, n, ylabel=(i == 0))
    fig.legend([Patch(facecolor=COLORS[s], edgecolor='#9a9a9a' if s == 'not testable' else 'none') for s in ORDER[::-1]],
               [NAMES[s] for s in ORDER[::-1]], loc='center left', bbox_to_anchor=(0.91, 0.5), frameon=False,
               fontsize=6)
    fig.text(0.02, -0.06, 'Figure S2', fontsize=8)   # renumbered by citation order (user, 2026-12-02)
    save(fig, 'Figure_S2')


def main():
    os.makedirs(OUT, exist_ok=True)
    FM.OUT = OUT   # FM.save and FM.figure6 write to the HN7 figure folder
    np.random.seed(1)
    ev, status = load()
    figure1()
    print('Figure 2D events:', class_figure(ev, status, 'divergent', 'Figure_2'))
    class_figure(ev, status, 'conserved', 'Figure_3')
    FM.figure6(ev, status, name=SUB + 'Figure_4')
    import assemble_gene_figures_116 as AG
    AG.assemble_drawn('Figure_5', PANELS + 'MED17_clu_9039_A.png', PANELS + 'MED17_clu_9039.png', folder=OUT,
                      label=True)
    figure_s3()
    # figure_s12(ev): the single dataset pairs figure was removed (user, 2026-12-02)
    figure_s13(ev)
    for f in ('tmp_src.png',):
        if os.path.exists(OUT + f):
            os.remove(OUT + f)


if __name__ == '__main__':
    main()
