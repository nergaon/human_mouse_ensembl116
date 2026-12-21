#!/bin/bash
# Gene panels of the HN7 figures (six-dataset events, H3 = GSE107011; cluster IDs of the id50_6ds event set, 2026-11-30)
# and the assembled supplementary gene figures. Figure 2 = SRRT A3SS, Figure 3 = CCAR2 A3SS, Figure 5 = MED17 exon 8;
# supplementary: PUF60 exon 5, UCKL1 (RPL22L1, PTPRC and CD47 were dropped: not comparable or inconclusive).
set -e
cd $(dirname $(readlink -f $0))
P=/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN7/figures/work/panels
PY=../.venv/bin/python
mkdir -p $P
C2='#2c5f8e,#a8c8e8'
C3='#2c5f8e,#a8c8e8,#e08a3c'
$PY gene_diagram_116.py clu_82204 $P/SRRT_clu_82204_A --colors "$C2" --below 1 --direction --key-left --zoom 0.6   # Figure 2F
$PY gene_panel_116.py clu_82204 $P/SRRT_clu_82204 --title SRRT --colors "$C2" --no-legend
$PY gene_diagram_116.py clu_87415 $P/CCAR2_clu_87415_A --colors "$C2" --below 1 --direction --key-left --zoom 0.6   # Figure 3D (user, 2026-12-02)
$PY gene_panel_116.py clu_87415 $P/CCAR2_clu_87415 --title CCAR2 --colors "$C2" --no-legend
$PY gene_diagram_116.py clu_9039 $P/MED17_clu_9039_A --colors "$C3"
$PY gene_panel_116.py clu_9039 $P/MED17_clu_9039 --title MED17 --colors "$C3" --no-legend
$PY gene_panel_116.py clu_86760 $P/PUF60_clu_86760 --title PUF60
$PY gene_panel_116.py clu_52828 $P/UCKL1_clu_52828 --title UCKL1
# Figure S5 (figure_s5_genes_116.py): ARHGAP45 and ATF7IP, DS in one cell type and SC in another
$PY gene_diagram_116.py clu_35977 $P/ARHGAP45_clu_35977_A --colors "$C2" --below 1 --direction --key-left
$PY gene_panel_116.py clu_35977 $P/ARHGAP45_clu_35977 --title ARHGAP45 --colors "$C2" --no-legend
$PY gene_diagram_116.py clu_11464 $P/ATF7IP_clu_11464_A --colors "$C2" --below 1 --direction --key-left
$PY gene_panel_116.py clu_11464 $P/ATF7IP_clu_11464 --title ATF7IP --colors "$C2" --no-legend
$PY figure_s5_genes_116.py
# ADGRE5 (CD97) skipped exon (EGF-like domain), the Discussion example; figure without a number (user, 2026-12-13)
$PY gene_diagram_116.py clu_36607 $P/ADGRE5_clu_36607_A --colors "$C3" --below 1 --direction --key-left
$PY gene_panel_116.py clu_36607 $P/ADGRE5_clu_36607 --title ADGRE5 --colors "$C3" --no-legend
$PY figure_adgre5_116.py
# candidate figure (figures/work/candidates): ADAR exon 7 alternative 5' splice site, DS in all five immune cell types
$PY gene_diagram_116.py clu_43036 $P/ADAR_clu_43036_A --colors "$C2" --below 1 --direction --key-left
$PY gene_panel_116.py clu_43036 $P/ADAR_clu_43036 --title ADAR --colors "$C2" --no-legend
$PY assemble_gene_figures_116.py
