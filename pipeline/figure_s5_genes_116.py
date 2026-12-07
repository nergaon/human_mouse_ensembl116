#!/usr/bin/env python3
"""
The supplementary figure of the two alternative first exons that are differentially spliced in one immune cell type
and splicing conserved in another (Figure S5 in the HN11 numbering, by first citation; written as Figure_S5 here):
  A-C  ARHGAP45 (chr19:clu_35977): DS in monocytes, splicing conserved in CD4 T cells
  D-F  ATF7IP (chr12:clu_11464): DS in CD8 T and NK cells, splicing conserved in B cells
A, D: event diagram (gene_diagram_116.py --direction --key-left);
B, E: (new, HN11) the PSI of the alternative junction (light blue in A, D) in each human and mouse dataset (mean over
      the samples with at least 20 JSRs in the event, as in the classification) per immune cell type and in
      fibroblasts, with the class of the event in that cell type above it: this is what the classification compares;
C, F: JSR counts and PSI per sample (gene_panel_116.py).
Panels A, C, D, F are made by make_gene_panels_6ds.sh.
Output: revision_6ds/HN7/figures/Figure_S5.pdf / .tif (then hn11_figures_116.py)
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from PIL import Image

import figures_hn2_116 as H

E = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/events/id50_6ds_anova/'
CELLS = ['CD4T', 'CD8T', 'NveB', 'NK', 'Mono', 'Fibro']
LABEL = {'CD4T': 'T4', 'CD8T': 'T8', 'NveB': 'B', 'NK': 'NK', 'Mono': 'Mo', 'Fibro': 'Fb'}
CLASS = {'divergent': ('DS', '#238b45'), 'DS': ('DS', '#238b45'), 'conserved': ('SC', '#2171b5'),
         'equivalent': ('SC', '#2171b5'), 'inconclusive': ('Inc.', '#777777'),
         'not testable': ('NC', '#aaaaaa'), 'not_testable': ('NC', '#aaaaaa')}
HUMAN, MOUSE = '#2c5f8e', '#b4541a'   # species colors of Figure 1
GENES = (('ARHGAP45', 'clu_35977'), ('ATF7IP', 'clu_11464'))
MIN_JSR = 20


def dataset_psi(cluster):
    """PSI of the second junction (genomic order; light blue in the diagrams) per cell type and dataset."""
    cnt = pd.read_csv(E + 'AS_clusters_value.txt', sep='\t', index_col=0)
    cnt = cnt[cnt.index.str.endswith(':' + cluster)]
    cnt = cnt.loc[sorted(cnt.index, key=lambda j: (int(j.split(':')[1]), int(j.split(':')[2])))]
    design = pd.read_csv(E + 'leafcutter/sample_design.tsv', sep='\t')
    design = design[design['sample'].isin(cnt.columns)]
    tot = cnt.sum()
    psi = cnt.iloc[1] / tot
    rows = []
    for (cell, ds), g in design.groupby(['cell', 'dataset']):
        s = g['sample'][tot[g['sample']].values >= MIN_JSR]
        rows.append(dict(cell=cell, dataset=ds, psi=psi[s].mean() if len(s) else float('nan'), n=len(s)))
    return pd.DataFrame(rows)


def classes(cluster):
    st = pd.read_csv(E + 'classification/event_status_by_cell.tsv', sep='\t', usecols=['cell', 'cluster', 'status_high'])
    out = st[st['cluster'] == cluster].set_index('cell')['status_high'].to_dict()
    ee = pd.read_csv(E + 'effects/event_effects.tsv', sep='\t', usecols=['cluster', 'comparison', 'testable', 'status_m0.05'])
    f = ee[(ee['cluster'] == cluster) & (ee['comparison'] == 'FH_FM')]
    out['Fibro'] = f['status_m0.05'].iloc[0] if len(f) and f['testable'].iloc[0] else 'not testable'
    return out


def psi_panel(ax, cluster, gene):
    d = dataset_psi(cluster)
    cls = classes(cluster)
    for i, cell in enumerate(CELLS):
        x = d[d['cell'] == cell]
        hum = x[x['dataset'].str.startswith(('H', 'FH'))]
        mou = x[x['dataset'].str.startswith(('M', 'FM'))]
        for k, (_, r) in enumerate(hum.sort_values('dataset').iterrows()):
            ax.plot(i - 0.22 + 0.07 * k, r['psi'], 'o', ms=4, color=HUMAN, mec='white', mew=0.4, clip_on=False, zorder=3)
        for k, (_, r) in enumerate(mou.sort_values('dataset').iterrows()):
            ax.plot(i + 0.08 + 0.07 * k, r['psi'], 's', ms=3.6, color=MOUSE, mec='white', mew=0.4, clip_on=False, zorder=3)
        lab, col = CLASS[cls.get(cell, 'not testable')]
        ax.text(i, 1.04, lab, transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=7,
                fontweight='bold', color=col)
    ax.axvline(4.5, color='#999999', lw=0.6)
    ax.set_xticks(range(len(CELLS)))
    ax.set_xticklabels([LABEL[c] for c in CELLS], fontsize=7)
    ax.set_xlim(-0.5, len(CELLS) - 0.5)
    hi = max(0.1, d['psi'].max() * 1.15)
    ax.set_ylim(-0.03 * min(1, hi), min(1, hi))
    ax.spines['bottom'].set_position(('data', -0.03 * min(1, hi)))
    ax.set_ylabel('PSI of the light\nblue junction', fontsize=7)
    ax.tick_params(labelsize=6.5)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    h = ax.plot([], [], 'o', ms=4, color=HUMAN, label='Human datasets (H1-H3; Fb: H)')[0]
    m = ax.plot([], [], 's', ms=3.6, color=MOUSE, label='Mouse datasets (M1-M3; Fb: M)')[0]
    ax.legend(handles=[h, m], fontsize=6, frameon=False, loc='upper left', bbox_to_anchor=(1.01, 1.0))
    ax.text(1.01, 0.35, 'DS, differentially spliced\nSC, splicing conserved\nInc., inconclusive\nNC, not comparable',
            transform=ax.transAxes, fontsize=6, va='top')
    return d, cls


def main():
    fig = plt.figure(figsize=(7.2, 11.4))
    gs = fig.add_gridspec(6, 1, height_ratios=[0.75, 0.42, 1, 0.75, 0.42, 1], hspace=0.2)
    for k, (g, c) in enumerate(GENES):
        a = H.crop_white(Image.open(H.PANELS + f'{g}_{c}_A.png').convert('RGB'))
        b = H.crop_white(Image.open(H.PANELS + f'{g}_{c}.png').convert('RGB'))
        H.image_ax(fig, gs[3 * k], a, 'AD'[k])
        sub = gs[3 * k + 1].subgridspec(1, 2, width_ratios=[0.72, 0.28])
        ax = fig.add_subplot(sub[0])
        d, cls = psi_panel(ax, c, g)
        ax.text(-0.13, 1.12, 'BE'[k], transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom')
        H.image_ax(fig, gs[3 * k + 2], b, 'CF'[k])
        print(g, c, cls, d.round(3).to_dict('records'))
    fig.text(0.02, 0.06, 'Figure S5', fontsize=8)
    fig.savefig(H.OUT + 'Figure_S5.pdf', bbox_inches='tight')
    fig.savefig(H.OUT + 'Figure_S5.tif', dpi=300, bbox_inches='tight', pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)
    print('wrote Figure_S5')


if __name__ == '__main__':
    main()
