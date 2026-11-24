#!/bin/bash
# One PDF with the main figures (Figures 1-7) and one with the supplementary figures (Figures S1-S11), in order.
#   bash six/combine_figures_116.sh  -> revision_6ds/figures/Main_figures.pdf, Supplementary_figures.pdf
set -euo pipefail
F=/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/figures
pdfunite $(for i in 1 2 3 4 5 6 7; do echo $F/Figure_$i.pdf; done) $F/Main_figures.pdf
pdfunite $(for i in $(seq 1 11); do echo $F/Figure_S$i.pdf; done) $F/Supplementary_figures.pdf
echo "wrote $F/Main_figures.pdf $F/Supplementary_figures.pdf"
