#!/usr/bin/env python3
"""
Gene figure of ADGRE5 (CD97), the Discussion example (user, 2026-12-13), drawn like Figure S5; no figure number (user, 2026-12-13):
  ADGRE5 skipped exon (chr19:clu_36607; EGF-like domain 4 in human, 3 in mouse): DS in CD8 T, B, NK cells and
  monocytes, inconclusive in CD4 T cells.
A: event diagram (gene_diagram_116.py --direction --key-left --below 1);
B: inclusion of the alternative exon (1 - PSI of the skipping junction, light blue in A) in each human and mouse
   dataset (mean over the samples with at least 20 JSRs in the event, as in the classification) per immune cell type
   and in fibroblasts, with the class of the event in that cell type above it. These are the numbers of the
   manuscript text (6-22% human, 24-74% mouse over the five immune cell types);
C: JSR counts and PSI per sample (gene_panel_116.py).
Panels A and C are made by make_gene_panels_6ds.sh.
Output: revision_6ds/HN7/figures/Figure_ADGRE5.pdf / .tif, copied to revision_6ds/HN11/figures/
"""
import shutil

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from PIL import Image

import figures_hn2_116 as H
import figure_s5_genes_116 as S

GENE, CLUSTER = 'ADGRE5', 'clu_36607'
HN11 = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN11/figures/'


def exon_inclusion(cluster, psi_skip=S.dataset_psi):
    """1 - PSI of the skipping junction (second in genomic order) per cell type and dataset."""
    d = psi_skip(cluster)
    d['psi'] = 1 - d['psi']
    return d


def main():
    S.dataset_psi = exon_inclusion   # psi_panel plots exon inclusion instead of the skipping-junction PSI
    fig = plt.figure(figsize=(7.2, 5.9))
    gs = fig.add_gridspec(3, 1, height_ratios=[0.75, 0.42, 1], hspace=0.2)
    a = H.crop_white(Image.open(H.PANELS + f'{GENE}_{CLUSTER}_A.png').convert('RGB'))
    b = H.crop_white(Image.open(H.PANELS + f'{GENE}_{CLUSTER}.png').convert('RGB'))
    H.image_ax(fig, gs[0], a, 'A')
    sub = gs[1].subgridspec(1, 2, width_ratios=[0.72, 0.28])
    ax = fig.add_subplot(sub[0])
    d, cls = S.psi_panel(ax, CLUSTER, GENE)
    ax.set_ylabel('Inclusion of the\nalternative exon', fontsize=7)
    ax.text(-0.13, 1.12, 'B', transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom')
    H.image_ax(fig, gs[2], b, 'C')
    print(GENE, CLUSTER, cls, d.round(3).to_dict('records'))
    for ext, kw in (('pdf', {}), ('tif', dict(dpi=300, pil_kwargs={'compression': 'tiff_lzw'}))):
        fig.savefig(H.OUT + f'Figure_{GENE}.{ext}', bbox_inches='tight', **kw)
        shutil.copyfile(H.OUT + f'Figure_{GENE}.{ext}', HN11 + f'Figure_{GENE}.{ext}')
    plt.close(fig)
    print('wrote', H.OUT + f'Figure_{GENE}', 'and', HN11 + f'Figure_{GENE}')

if __name__ == '__main__':
    main()
