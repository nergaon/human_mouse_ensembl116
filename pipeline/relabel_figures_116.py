#!/usr/bin/env python3
"""
Figure labels of the fitted figure pages (after combine_figures_116.sh): the label drawn inside each figure ("Figure
S12" etc., written by the figure scripts in different fonts and sizes, and with the numbering before the figures were
renumbered) is covered by white and "Figure <n>" is written in its place in Times New Roman 12 pt (user, 2026-12-01).
Times New Roman is not installed on the server; Liberation Serif, which has the same metrics, is used.

The old label is the lowest band of non-white rows of the page, if it is short (<= 20 pt) and lies in the left third
of the page. The new label starts at the left margin (2 cm), with its baseline at the bottom of the old label.

  python six/relabel_figures_116.py                 # Figures S1-S10 -> Supplementary_figures_HN7.pdf
  python six/relabel_figures_116.py --main          # also Figures 1-5 -> Main_figures_HN7.pdf
Pages that already have the new label are skipped; relabel only freshly fitted pages.
"""
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
from PIL import Image

FIG = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN7/figures/'
FONT_DIR = '/usr/share/fonts/liberation-serif'
FONT = 'LiberationSerif'
SIZE = 12
MARGIN = 56.69   # 2 cm (pt), left margin of combine_figures_116.sh
DPI = 144
K = 72 / DPI     # pt per pixel


def page_size(pdf):
    out = subprocess.run(['pdfinfo', pdf], capture_output=True, text=True, check=True).stdout
    w, h = [float(x) for x in next(l for l in out.splitlines() if l.startswith('Page size')).split()[2:5:2]]
    return w, h


def text_label(pdf):
    """Box of the lowest 'Figure <n>' text in the left third of the page (vector figures), or None."""
    import re
    out = subprocess.run(['pdftotext', '-l', '1', '-bbox', pdf, '-'], capture_output=True, text=True).stdout
    words = re.findall(r'<word xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">([^<]*)</word>', out)
    w, h = page_size(pdf)
    best = None
    for a, b in zip(words, words[1:]):
        if a[4] == 'Figure' and re.fullmatch(r'S?\d+', b[4]) and float(a[0]) < w / 3 and abs(float(a[1]) - float(b[1])) < 2:
            box = (float(a[0]), h - max(float(a[3]), float(b[3])), float(b[2]), h - min(float(a[1]), float(b[1])))
            if best is None or box[1] < best[1]:
                best = box
    return best


def find_label(pdf, tmp):
    """(x0, y0, x1, y1) in PDF points (origin bottom left) of the label, or None: from the text of the page, else
    (raster figures) the lowest band of non-white pixels."""
    box = text_label(pdf)
    if box is not None:
        return box
    subprocess.run(['pdftoppm', '-r', str(DPI), '-gray', '-singlefile', pdf, tmp + '/pg'], check=True)
    g = np.asarray(Image.open(tmp + '/pg.pgm')) < 200
    rows = np.where(g.any(axis=1))[0]
    if not len(rows):
        return None
    # lowest band: rows from the bottom up to the first white gap of >= 4 pt
    bottom = rows[-1]
    top = bottom
    gap = int(4 / K)
    for r in rows[::-1]:
        if top - r > gap:
            break
        top = r
    band = g[top:bottom + 1]
    cols = np.where(band.any(axis=0))[0]
    h, w = g.shape
    if (bottom - top) * K > 20 or cols[-1] > w / 3:
        return None
    return (cols[0] * K, (h - bottom - 1) * K, (cols[-1] + 1) * K, (h - top) * K)


def relabel(name, label):
    pdf = FIG + name + '.pdf'
    # not rerunnable: a second pass covers only the new label and can uncover parts of the original one, so a page
    # that already has the Liberation Serif label is skipped (2026-12-02)
    if FONT in subprocess.run(['pdffonts', pdf], capture_output=True, text=True).stdout:
        print(f'{name}: already relabelled, skipped')
        return
    with tempfile.TemporaryDirectory() as tmp:
        box = find_label(pdf, tmp)
        if box is None:
            raise SystemExit(f'{name}: no label found at the bottom left')
        x0, y0, x1, y1 = box
        w, h = page_size(pdf)
        pad = 2
        ps = (f'<</EndPage {{exch pop 0 eq {{gsave 1 setgray {x0 - pad:.2f} {y0 - pad:.2f} '
              f'{x1 - x0 + 2 * pad:.2f} {y1 - y0 + 2 * pad:.2f} rectfill 0 setgray /{FONT} findfont {SIZE} '
              f'scalefont setfont {MARGIN:.2f} {y0 + 0.2 * SIZE:.2f} moveto ({label}) show grestore true}} '
              f'{{false}} ifelse}}>> setpagedevice')
        out = tmp + '/out.pdf'
        subprocess.run(['gs', '-q', '-dBATCH', '-dNOPAUSE', '-dNOSAFER', '-sDEVICE=pdfwrite', '-dAutoRotatePages=/None',
                        '-dFIXEDMEDIA', f'-dDEVICEWIDTHPOINTS={w}', f'-dDEVICEHEIGHTPOINTS={h}',
                        f'-sFONTPATH={FONT_DIR}', '-o', out, '-c', ps, '-f', pdf], check=True)
        shutil.copyfile(out, pdf)
    subprocess.run(['gs', '-q', '-dBATCH', '-dNOPAUSE', '-dSAFER', '-sDEVICE=tiff24nc', '-sCompression=lzw', '-r300',
                    '-dTextAlphaBits=4', '-dGraphicsAlphaBits=4', '-o', FIG + name + '.tif', pdf], check=True)
    print(f'{name}: old label at x {x0:.0f}-{x1:.0f}, y {y0:.0f}-{y1:.0f} pt -> "{label}"')


def main():
    supp = [f'Figure_S{i}' for i in range(1, 10)]   # S1-S9 (HN9)
    for n in supp:
        relabel(n, n.replace('_', ' '))
    subprocess.run(['pdfunite'] + [FIG + n + '.pdf' for n in supp] + [FIG + 'Supplementary_figures_HN7.pdf'], check=True)
    if '--main' in sys.argv:
        main_figs = [f'Figure_{i}' for i in range(1, 6)]
        for n in main_figs:
            relabel(n, n.replace('_', ' '))
        subprocess.run(['pdfunite'] + [FIG + n + '.pdf' for n in main_figs] + [FIG + 'Main_figures_HN7.pdf'], check=True)


if __name__ == '__main__':
    main()
