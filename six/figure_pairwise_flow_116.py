#!/usr/bin/env python3
"""
Figure S1 of the revision: the status of an alternative splicing event in a single comparison of two datasets
(LeafCutter p.adjust, max|ΔPSI| and the 90% CI of ΔPSI), used for the within-species, single human-mouse pair,
fibroblast and sex / age / tissue comparisons. The human-mouse classification across all six datasets is in
Figure 1B. Panel B lists the comparisons (without where they are shown; panel C, the decision
process, removed: user, 2026-12-02).  Usage: figure_s11_116.py   -> revision_6ds/HN7/figures/work/Figure_S1.pdf / .tif
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from figure1_116 import OUT, INK, H as A4_H, dataset_pairs_panel, diamond, down, elbow

matplotlib.rcParams.update({'font.family': 'Liberation Sans', 'pdf.fonttype': 42})
W, H_LOW = 8.27, 6.6 * 0.45   # panel C (decision process) removed (user, 2026-12-02)
H_TOP = 0.25 * 0.805 * A4_H   # panel A at the same scale as in the submitted Figure 1B
H = H_LOW + H_TOP + 0.1

COMPARISONS = [
    ('Human-human', '3 dataset pairs (H1-H2, H1-H3, H2-H3), five immune cell types', 'Table 1, Figure S9, Table S8'),
    ('Mouse-mouse', '3 dataset pairs (M1-M2, M1-M3, M2-M3), five immune cell types', 'Table 1, Figure S9, Table S8'),
    ('Fibroblasts', 'human vs mouse dermal fibroblasts (E-MTAB-5919)', 'Table 1, Figure 4'),
    ('Sex', 'male vs female (human, five cell types; mouse B cells)', 'Figure S6, Table S12'),
    ('Age', 'young vs old (human and mouse naive CD4 T cells)', 'Figure S6, Table S12'),
    ('Tissue', 'human NK blood vs spleen; mouse NK spleen vs liver;\nmouse monocytes bone marrow vs blood and blood vs spleen',
     'Figure S6, Table S12'),
]


def main():
    fig = plt.figure(figsize=(W, H))
    top = fig.add_axes([0, (H - H_TOP - 0.05) / H, 1, H_TOP / H])
    top.set_xlim(0, 1)
    top.set_ylim(0.735, 0.995)
    top.axis('off')
    dataset_pairs_panel(top, label='A')
    ax = fig.add_axes([0, 0, 1, H_LOW / H])
    ax.set_xlim(0, 1)
    ax.set_ylim(0.55, 1)
    ax.axis('off')
    # ---------------- panel A: the comparisons that use the single-comparison status
    ax.text(0.03, 0.975, 'B', fontsize=12, fontweight='bold', va='top')
    ax.text(0.5, 0.955, 'Comparisons of two datasets (or two sample groups) in one cell type', fontsize=9,
            ha='center', style='italic')
    y = 0.91
    for name, what, where in COMPARISONS:
        ax.text(0.07, y, name, fontsize=8.5, fontweight='bold', va='center')
        ax.text(0.30, y, what, fontsize=8.5, va='center', linespacing=1.3)
        y -= 0.05 if '\n' not in what else 0.065
    ax.text(0.5, y + 0.005, 'The human-mouse classification of each event across all six datasets is shown in '
            'Figure 1B.', fontsize=7.5, ha='center', color='#555555')
    ax.text(0.03, 0.555, 'Figure S1', fontsize=10, fontweight='bold')
    fig.savefig(OUT + 'Figure_S1.pdf')
    fig.savefig(OUT + 'Figure_S1.tif', dpi=300, pil_kwargs={'compression': 'tiff_lzw'})
    print('wrote Figure_S1')


if __name__ == '__main__':
    main()
