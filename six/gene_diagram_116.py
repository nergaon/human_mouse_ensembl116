#!/usr/bin/env python3
"""
Panel A of the gene figures, drawn from the Ensembl 116 data: the exons at the ends of the junctions of one AS
event in human and in mouse (transcript orientation, introns compressed), with one arc per junction in the colors
of panel B (gene_panel_116.py). Exon labels: rank in the Ensembl canonical transcript (* = not in it) and coding
length (exon widths are proportional to it); exons that share a boundary (alternative 5'/3' splice sites) are drawn
as one block with the longer exon hatched.

Usage: gene_diagram_116.py <cluster> <output prefix> --colors '#..,#..'   (one per junction, in genomic order)
"""
import argparse

import matplotlib
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Rectangle

matplotlib.rcParams['font.family'] = 'Liberation Sans'
matplotlib.rcParams['pdf.fonttype'] = 42

B = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/'
NT = 0.012          # display units per nucleotide
INTRON = 2.2        # display width of every intron
MIN_EXON = 0.6
HB = 0.45          # height of an arc drawn below the exons
MIN_ALT = 0.0      # minimum display width of the offset between alternative sites (--zoom; 0 = to scale)


def coord(p):
    return int(str(p).split(':')[1])


def junctions(cluster):
    idx = pd.read_csv(B + 'events/id50_6ds_anova/AS_clusters_value.txt', sep='\t', usecols=[0]).iloc[:, 0]
    rows = idx[idx.str.endswith(':' + cluster)]
    return [tuple(r.split(':')[:3]) for r in rows]


def species_exons(pairs, sp, ends):
    """Exons (acceptor, donor, rank, coding length) with a boundary at a junction end; canonical preferred."""
    e = pairs[[f'exon_{sp}', f'rank_{sp}', f'start_{sp}', f'end_{sp}', f'len_{sp}']].drop_duplicates(f'exon_{sp}')
    e = e.assign(acc=e[f'start_{sp}'].map(coord), don=e[f'end_{sp}'].map(coord))
    minus = (e['acc'] > e['don']).iloc[0]
    hit = e[e['acc'].isin(ends) | e['don'].isin(ends)]
    out = []
    for g in sorted(ends):
        h = hit[(hit['acc'] == g) | (hit['don'] == g)]
        if h.empty:
            continue
        h = h.assign(canon=h[f'rank_{sp}'] != '*').sort_values(['canon', f'len_{sp}'], ascending=[False, True])
        r = h.iloc[0]
        out.append((r['acc'], r['don'], r[f'rank_{sp}'], int(r[f'len_{sp}'])))
    return sorted(set(out), key=lambda x: (-x[0] if minus else x[0])), minus


def layout(exons):
    """Exons sharing an acceptor or a donor form one block (alternative 5'/3' splice sites); blocks in transcript
    order. Returns [(block x0, block width, [(exon, x_acceptor, x_donor)])] and the total width."""
    blocks = []
    for ex in exons:
        for bl in blocks:
            if any(ex[0] == o[0] or ex[1] == o[1] for o in bl):
                bl.append(ex)
                break
        else:
            blocks.append([ex])
    out, x = [], 0.0
    for bl in blocks:
        main = sorted(bl, key=lambda o: o[2] == '*')[0]
        core = max(main[3] * NT, MIN_EXON)
        shared_donor = len(bl) > 1 and len({o[1] for o in bl}) == 1
        side = 0 if shared_donor else 1          # the alternative site: acceptor (0) or donor (1)
        if len(bl) > 1:
            # offset of each alternative site from the canonical one, in genomic nucleotides
            off = {o: (max(abs(o[side] - main[side]) * NT, MIN_ALT) if o[side] != main[side] else 0) for o in bl}
            longer = {o: abs(o[side] - main[1 - side]) > abs(main[side] - main[1 - side]) for o in bl}
            ext = max(off[o] for o in bl if longer[o]) if any(longer.values()) else 0
            w = core + ext
            items = []
            for o in bl:
                d = off[o] if longer[o] else -off[o]
                if shared_donor:
                    items.append((o, x + ext - d, x + w))
                else:
                    items.append((o, x, x + core + d))
        else:
            w = core
            items = [(bl[0], x, x + w)]
        out.append((x, w, items))
        x += w + INTRON
    return out, x - INTRON


def draw_track(ax, y, exons, juncs, colors, name, coords=None, below=(), direction=False, key_left=False):
    blocks, width = layout(exons)
    xpos = {}
    for _, _, items in blocks:
        for ex, xa, xd in items:
            xpos.setdefault(ex[0], xa)
            xpos.setdefault(ex[1], xd)
    ax.plot([0, width], [y, y], color='#555555', lw=0.8, zorder=0)
    if direction:   # transcription direction: the track is drawn 5' (left) to 3' (right)
        ax.annotate('', xy=(width + 0.55, y), xytext=(width, y),
                    arrowprops=dict(arrowstyle='-|>', color='#555555', lw=0.8, mutation_scale=7), zorder=0)
        ax.text(-0.12, y + 0.22, "5'", ha='right', va='bottom', fontsize=6.5, color='#555555')
        ax.text(width + 0.12, y + 0.22, "3'", ha='left', va='bottom', fontsize=6.5, color='#555555')
    for x0, w, items in blocks:
        items = sorted(items, key=lambda i: i[2] - i[1], reverse=True)
        for k, (ex, xa, xd) in enumerate(items):
            alt = len(items) > 1 and k == 0
            ax.add_patch(Rectangle((xa, y - 0.18), xd - xa, 0.36, facecolor='white' if alt else '#7f7f7f',
                                   edgecolor='#333333', hatch='////' if alt else None, lw=0.6, zorder=2))
        main = sorted(items, key=lambda i: i[0][2] == '*')[0][0]
        lab = [f'{main[2]} ({main[3]} nt)']
        if len(items) > 1:
            d = max(abs(i[0][0] - main[0]) or abs(i[0][1] - main[1]) for i in items)
            lab.append(f'alternative sites {d} nt apart' + (' (enlarged)' if MIN_ALT and d * NT < MIN_ALT else ''))
        ax.text(x0 + w / 2, y - 0.3 - (HB + 0.1 if below else 0), '\n'.join(lab), ha='center', va='top', fontsize=6.5,
                linespacing=1.2)
    for k, ((s, e), c) in enumerate(zip(juncs, colors)):
        a, b = sorted((xpos[s], xpos[e]))
        h = 0.35 + 0.08 * (b - a)
        t = [i / 50 for i in range(51)]
        if k in below:   # arc below the exons (as the light blue junction of Figure 4)
            ax.plot([a + (b - a) * u for u in t], [y - 0.18 - HB * 4 * u * (1 - u) for u in t], color=c, lw=2,
                    zorder=1)
        else:
            ax.plot([a + (b - a) * u for u in t], [y + 0.18 + h * 4 * u * (1 - u) for u in t], color=c, lw=2,
                    zorder=1)
    ax.text(-0.4, y, name, ha='right', va='center', fontsize=9, fontweight='bold')
    if coords:   # (header, [junction labels]) at the right of the track, as in Figure 4
        header, labels = coords
        x = coords_x = max(width, 0) + (1.25 if direction else 0.8)
        ax.text(x, y + 0.55, header, ha='left', va='center', fontsize=8, fontweight='bold')
        for k, (lab, c) in enumerate(zip(labels, colors)):
            yy = y + 0.25 - 0.32 * k
            if key_left:   # colour key before the label
                k_ = ax.text(x, yy, '\u25A0', ha='left', va='center', fontsize=9, color=c)
                ax.annotate(lab, xy=(1, 0.5), xycoords=k_, xytext=(3, 0), textcoords='offset points',
                            ha='left', va='center', fontsize=7.5)
                continue
            t = ax.text(x, yy, lab, ha='left', va='center', fontsize=7.5)
            # colour key just after the label (placed relative to the text, so long coordinates do not overlap it)
            ax.annotate('\u25A0', xy=(1, 0.5), xycoords=t, xytext=(4, 0), textcoords='offset points',
                        ha='left', va='center', fontsize=9, color=c)
    return width


def plot(cluster, out, colors, title, coords=True, mouse_symbol=None, below=(), direction=False, key_left=False):
    pts = pd.read_csv(B + 'orthology/unique_points_116_id50.txt', sep='\t', index_col=0)
    h2m = dict(zip(pts['position_h'], pts['position_m']))
    jh = junctions(cluster)
    jm = [(coord(h2m[f'{c}:{s}']), coord(h2m[f'{c}:{e}'])) for c, s, e in jh]
    chr_h, chr_m = jh[0][0], h2m[f'{jh[0][0]}:{jh[0][1]}'].split(':')[0]
    fmt = lambda a, b: f'{min(a, b):,}-{max(a, b):,}'
    lab_h = (f'Human GRCh38 {chr_h}', [fmt(int(s), int(e)) for _, s, e in jh])
    lab_m = (f'Mouse GRCm39 {chr_m}', [fmt(s, e) for s, e in jm])
    jh = [(int(s), int(e)) for _, s, e in jh]
    row = pts.loc[pts['position_h'] == f'{junctions(cluster)[0][0]}:{jh[0][0]}'].iloc[0]
    gene, symbol = row['ensembl'], row['symbol']
    pairs = pd.read_csv(B + 'orthology/exon_pairs_116.tsv', sep='\t')
    pairs = pairs[pairs['ensembl'] == gene]
    fig, ax = plt.subplots(figsize=(10.0 if coords else 8.5, 3.3 if below else 2.6))
    yh = 2.4 if below else 1.7
    widths = []
    for y, sp, jj, lab in ((yh, 'h', jh, lab_h), (0.0, 'm', jm, lab_m)):
        ends = {p for j in jj for p in j}
        ex, _ = species_exons(pairs, sp, ends)
        name = f'Human {symbol}' if sp == 'h' else f'Mouse {mouse_symbol or symbol.capitalize()}'   # as in Figure 4
        if direction and coords:   # strand of the gene in the coordinate header
            lab = (lab[0] + (' (− strand)' if species_exons(pairs, sp, ends)[1] else ' (+ strand)'), lab[1])
        widths.append(draw_track(ax, y, ex, jj, colors, name, lab if coords else None, below, direction, key_left))
    ax.set_xlim(-1.6, max(widths) + (2.9 if coords else 0.5) + (0.45 if direction else 0))
    ax.set_ylim(-0.95 - (0.55 if below else 0), yh + 1.3)
    ax.axis('off')
    if title:
        ax.set_title(title, fontsize=10)
    fig.savefig(out + '.png', dpi=300, bbox_inches='tight')
    fig.savefig(out + '.pdf', bbox_inches='tight')
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cluster')
    ap.add_argument('out_prefix')
    ap.add_argument('--colors', required=True)
    ap.add_argument('--title')
    ap.add_argument('--no-coords', action='store_true', help='omit the junction coordinates')
    ap.add_argument('--mouse-gene', help='mouse gene symbol (default: human symbol capitalised)')
    ap.add_argument('--direction', action='store_true', help="5'/3' ends, arrow and strand (transcription direction)")
    ap.add_argument('--key-left', action='store_true', help='colour key before the junction coordinates')
    ap.add_argument('--zoom', type=float, default=0.0,
                    help='minimum display width of the offset between alternative splice sites (e.g. 0.6)')
    ap.add_argument('--below', default='', help='junctions (0-based, genomic order) drawn below the exons, e.g. 0')
    a = ap.parse_args()
    global MIN_ALT
    MIN_ALT = a.zoom
    plot(a.cluster, a.out_prefix, a.colors.split(','), a.title, coords=not a.no_coords, mouse_symbol=a.mouse_gene,
         below=tuple(int(i) for i in a.below.split(',') if i != ''), direction=a.direction, key_left=a.key_left)


if __name__ == '__main__':
    main()
