#!/bin/bash
# Step 5: figures, supplementary tables and the tracked-change manuscript / Supplementary Material (HN11).
#   bash 05_figures_tables_text.sh
# The figure scripts write to revision_6ds/HN7/figures (and figures/work); hn11_figures_116.py copies them under the
# HN11 numbers (first citation) to revision_6ds/HN11/figures and fits them on A4. Tables -> revision_6ds/HN11/tables.
# The manuscript edits (hn11_docx_116.py, hn11_supp_docx_116.py) are tracked changes on the PI's HN11 manuscript and
# the HN9 Supplementary Material; their numbers come from hn11_numbers_116.py (old = pre_humanfix_20261207).
set -euo pipefail
P=/gpfs0/tals/projects/Analysis/human_mouse_exons/scripts/ensembl116/pipeline
VPY=$P/../.venv/bin/python
R=/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds
cd $P
# figures
bash make_gene_panels_6ds.sh                 # gene panels; Figure S5 (ARHGAP45, ATF7IP); Figure_ADGRE5 (no number); assembled gene figures
$VPY figures_hn2_116.py                      # Figures 1-5, S2 (by number of junctions), amplitude (S7)
$VPY figure_pairwise_flow_116.py             # Figure S1
$VPY figure_s3_all_events_116.py             # Figure S3
$VPY figure_classified_dpsi_116.py           # Figure S4
mkdir -p $R/HN11/tables/full_tables
SUP=$R/HN11/tables/full_tables/ $VPY confounder_outputs_116.py   # Figure S8 and the control table
$VPY hn11_figures_116.py                     # HN11 numbering, A4 pages, labels, combined PDFs
# tables S1-S12
$VPY hn11_tables_116.py
# numbers and the tracked-change documents
$VPY hn11_numbers_116.py
$VPY hn11_docx_116.py
$VPY hn11_supp_docx_116.py
