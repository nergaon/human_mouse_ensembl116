#!/bin/bash
# One PDF with the main figures (Figures 1-7) and one with the supplementary figures (Figures S1-S11), in order.
# Every figure is placed on an A4 page (595 x 842 pt) or, if it fits, on a half-A4 page (595 x 421 pt, A4 width),
# with margins of 2 cm on the left, right and top and 3 cm at the bottom: the drawn content (non-white pixels) is
# scaled to fill the box inside the margins, centered horizontally and placed at the top. The single-figure files are replaced by the fitted
# page: Figure_<n>.pdf, and Figure_<n>.tif rendered from it at 300 dpi (LZW). Rerunning it is harmless (the content
# box of a fitted page already fills the margins).
#   bash six/combine_figures_116.sh  -> revision_6ds/HN7/figures/work/Main_figures.pdf, Supplementary_figures.pdf
# HN2 figure set (figures_hn2_116.py; the unchanged supplementary figures are copied into figures/HN2):
#   F=.../figures/HN2 NMAIN=5 NSUPP=13 MAIN_OUT=.../Main_figures_rebuttal_HN2.pdf SUPP_OUT=.../Supplementary_figures_HN2.pdf bash six/combine_figures_116.sh
set -euo pipefail
F=${F:-/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN7/figures/work}
NMAIN=${NMAIN:-7}; NSUPP=${NSUPP:-11}
MAIN_OUT=${MAIN_OUT:-$F/Main_figures.pdf}; SUPP_OUT=${SUPP_OUT:-$F/Supplementary_figures.pdf}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

VPY=/gpfs0/tals/projects/Analysis/human_mouse_exons/scripts/ensembl116/.venv/bin/python
M=56.69; MB=85.04   # 2 cm; 3 cm at the bottom (pt)
fit() {  # $1 figure name -> $TMP/$1.pdf on an A4 or half-A4 page with the margins
    local bb x0 y0 x1 y1 H tf
    # content box: the non-white pixels of the page rendered at 144 dpi (also trims the white of full-page images)
    pdftoppm -r 144 -gray -singlefile "$F/$1.pdf" "$TMP/bb"
    bb=$($VPY -c "
import sys; from PIL import Image, ImageOps
im = Image.open(sys.argv[1]); w, h = im.size; k = 72 / 144
x0, y0, x1, y1 = ImageOps.invert(im.point(lambda v: 255 if v > 245 else 0)).getbbox()
print(x0 * k, (h - y1) * k, x1 * k, (h - y0) * k)   # PDF coordinates (origin bottom left)
" "$TMP/bb.pgm")
    read -r x0 y0 x1 y1 <<< "$bb"
    # half A4 if the content, scaled to the width inside the margins, fits the height inside the half-A4 margins
    H=$(awk -v w="$(echo "$x1 - $x0" | bc -l)" -v h="$(echo "$y1 - $y0" | bc -l)" -v m=$M -v mb=$MB \
        'BEGIN{aw = 595 - 2 * m; print (h / w * aw <= 421 - m - mb) ? 421 : 842}')
    # scale s and translation (tx, ty): the content box centered in the box inside the margins
    tf=$(awk -v x0=$x0 -v y0=$y0 -v x1=$x1 -v y1=$y1 -v H=$H -v m=$M -v mb=$MB 'BEGIN{
        aw = 595 - 2 * m; ah = H - m - mb; w = x1 - x0; h = y1 - y0
        s = (aw / w < ah / h) ? aw / w : ah / h
        tx = m + (aw - s * w) / 2 - s * x0; ty = mb + (ah - s * h) - s * y0   # top-aligned
        printf "%.4f %.4f %.6f", tx, ty, s}')
    read -r tx ty sc <<< "$tf"
    gs -q -dBATCH -dNOPAUSE -dSAFER -sDEVICE=pdfwrite -dAutoRotatePages=/None -dFIXEDMEDIA \
       -dDEVICEWIDTHPOINTS=595 -dDEVICEHEIGHTPOINTS=$H -o "$TMP/$1.pdf" \
       -c "<</BeginPage {$tx $ty translate $sc $sc scale}>> setpagedevice" -f "$F/$1.pdf"
    cp "$TMP/$1.pdf" "$F/$1.pdf"
    gs -q -dBATCH -dNOPAUSE -dSAFER -sDEVICE=tiff24nc -sCompression=lzw -r300 -dTextAlphaBits=4 -dGraphicsAlphaBits=4 \
       -o "$F/$1.tif" "$TMP/$1.pdf"
    echo "$1: content $(printf '%.0f x %.0f' "$(echo "$x1 - $x0" | bc -l)" "$(echo "$y1 - $y0" | bc -l)") pt -> page 595 x $H pt, scale $sc"
}

main=(); supp=()
for i in $(seq 1 $NMAIN); do fit Figure_$i; main+=("$TMP/Figure_$i.pdf"); done
for i in $(seq 1 $NSUPP); do fit Figure_S$i; supp+=("$TMP/Figure_S$i.pdf"); done
pdfunite "${main[@]}" "$MAIN_OUT"
pdfunite "${supp[@]}" "$SUPP_OUT"
echo "wrote $MAIN_OUT $SUPP_OUT"
