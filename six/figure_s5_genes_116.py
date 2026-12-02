#!/usr/bin/env python3
"""
Figure S5 (user, 2026-12-02; Figure S6 until renumbered by citation order; replaces the co-occurrence heatmap of figure_status_cooccurrence_116.py): the two
alternative first exons that are differentially spliced in one immune cell type and splicing conserved in another.
  A, B  ARHGAP45 (chr19:clu_35927): DS in monocytes, splicing conserved in CD4 T cells
  C, D  ATF7IP (chr12:clu_11444): DS in CD8 T and NK cells, splicing conserved in B cells
A, C: event diagram (gene_diagram_116.py --direction --key-left); B, D: JSR counts and PSI per sample
(gene_panel_116.py); panels made by make_gene_panels_6ds.sh.
Output: revision_6ds/HN7/figures/Figure_S5.pdf / .tif (then combine_figures_116.sh and relabel_figures_116.py)
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image

import figures_hn2_116 as H


def main():
    fig = plt.figure(figsize=(7.2, 10.2))
    gs = fig.add_gridspec(4, 1, height_ratios=[0.8, 1, 0.8, 1], hspace=0.12)
    for k, (g, c) in enumerate((('ARHGAP45', 'clu_35927'), ('ATF7IP', 'clu_11444'))):
        a = H.crop_white(Image.open(H.PANELS + f'{g}_{c}_A.png').convert('RGB'))
        b = H.crop_white(Image.open(H.PANELS + f'{g}_{c}.png').convert('RGB'))
        H.image_ax(fig, gs[2 * k], a, 'AC'[k])
        H.image_ax(fig, gs[2 * k + 1], b, 'BD'[k])
    fig.text(0.02, 0.06, 'Figure S5', fontsize=8)
    fig.savefig(H.OUT + 'Figure_S5.pdf', bbox_inches='tight')
    fig.savefig(H.OUT + 'Figure_S5.tif', dpi=300, bbox_inches='tight', pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)
    print('wrote Figure_S5')


if __name__ == '__main__':
    main()
