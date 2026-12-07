#!/usr/bin/env python3
"""
HN11 figure set (user, 2026-12-07): the figures rebuilt after the human-side boundary correction, numbered by first
citation in the HN11 manuscript (main text first, then the Supplementary Notes), copied to revision_6ds/HN11/figures/,
fitted on A4 / half-A4 pages (combine_figures_116.sh) and labelled 'Figure <n>' in Times New Roman 12 pt
(relabel_figures_116.relabel). The figure scripts write to revision_6ds/HN7/figures (and its work/ folder) under their
older names; SOURCES maps them.

  HN11  content (cited in)                                  script / source name
  1-5   main figures                                         figures_hn2_116.py: Figure_1-5
  S1    comparisons of two datasets or sample groups (2.6)   figure_pairwise_flow_116.py: work/Figure_S1
  S2    classification by number of junctions (3.1)          figures_hn2_116.figure_s3: Figure_S2
  S3    every single comparison and the classification (3.2) figure_s3_all_events_116.py: Figure_S3
  S4    max|dPSI| of the DS events in every comparison (3.2) figure_classified_dpsi_116.py: work/Figure_S4
  S5    ARHGAP45, ATF7IP: DS in one immune cell type and
        splicing conserved in another (3.3)                  figure_s5_genes_116.py: Figure_S5
  S6    PUF60 exon 5 (Discussion)                            assemble_gene_figures_116.py: work/Figure_S7
  S7    amplitude of the differences (Supplementary Note 2)  figures_hn2_116.figure_s13: Figure_S9
  S8    sex, age and tissue controls (Supplementary Note 3)  confounder_outputs_116.py: work/Figure_S6
The UCKL1 figure (work/Figure_S8) is not cited in HN11 and is not included.
Output: revision_6ds/HN11/figures/Figure_<n>.pdf/.tif, Main_figures_HN11.pdf, Supplementary_figures_HN11.pdf,
        All_figures_HN11.pdf
"""
import os
import shutil
import subprocess

import relabel_figures_116 as R

SRC = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN7/figures/'
DST = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN11/figures/'
SIX = os.path.dirname(os.path.abspath(__file__))
SOURCES = {f'Figure_{i}': f'Figure_{i}' for i in range(1, 6)}
SOURCES.update({'Figure_S1': 'work/Figure_S1', 'Figure_S2': 'Figure_S2', 'Figure_S3': 'Figure_S3',
                'Figure_S4': 'work/Figure_S4', 'Figure_S5': 'Figure_S5', 'Figure_S6': 'work/Figure_S7',
                'Figure_S7': 'Figure_S9', 'Figure_S8': 'work/Figure_S6'})
MAIN = [f'Figure_{i}' for i in range(1, 6)]
SUPP = [f'Figure_S{i}' for i in range(1, 9)]


def main():
    os.makedirs(DST, exist_ok=True)
    for new, old in SOURCES.items():
        shutil.copyfile(SRC + old + '.pdf', DST + new + '.pdf')
    env = dict(os.environ, F=DST.rstrip('/'), NMAIN='5', NSUPP='8', MAIN_OUT=DST + 'Main_figures_HN11.pdf',
               SUPP_OUT=DST + 'Supplementary_figures_HN11.pdf')
    subprocess.run(['bash', os.path.join(SIX, 'combine_figures_116.sh')], env=env, check=True)
    R.FIG = DST
    for n in MAIN + SUPP:
        R.relabel(n, n.replace('_', ' '))
    subprocess.run(['pdfunite'] + [DST + n + '.pdf' for n in MAIN] + [DST + 'Main_figures_HN11.pdf'], check=True)
    subprocess.run(['pdfunite'] + [DST + n + '.pdf' for n in SUPP] + [DST + 'Supplementary_figures_HN11.pdf'], check=True)
    subprocess.run(['pdfunite'] + [DST + n + '.pdf' for n in MAIN + SUPP] + [DST + 'All_figures_HN11.pdf'], check=True)
    print('wrote', DST)


if __name__ == '__main__':
    main()
