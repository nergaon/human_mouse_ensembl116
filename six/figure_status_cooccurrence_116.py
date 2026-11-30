#!/usr/bin/env python3
"""
Figure S6: co-occurrence of the human-mouse classes of an event across the immune cell types.
Rows = (class, cell type) for differentially spliced (DS) and splicing conserved (SC) x the five immune cell types;
columns = (class, cell type) for DS, SC, inconclusive and not comparable (NC) x the five immune cell types; value =
number of events with the row class in the row cell type and the column class in the column cell type (diagonal of
the DS and SC blocks: number of events with that class in that cell type).
Every cell shows its number.
Output: revision_6ds/HN7/figures/work/Figure_S6.pdf / .tif and .tsv
"""
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from figures_main_116 import CELL_LABEL, CELLS, ED, OUT, save

CLASSES = [('divergent', 'DS'), ('conserved', 'SC'), ('inconclusive', 'Inc'), ('not testable', 'NC')]
ROW_CLASSES = 2                                           # rows: DS and SC only


def main():
    st = pd.read_csv(ED + 'classification/event_status_by_cell.tsv', sep='\t', usecols=['cell', 'cluster', 'status_high'])
    w = st.pivot(index='cluster', columns='cell', values='status_high')[CELLS]
    keys = [(c, cell) for c, _ in CLASSES for cell in CELLS]
    ind = pd.DataFrame({k: (w[k[1]] == k[0]).astype(int) for k in keys})
    m = ind.T.dot(ind)                                    # events with both (class, cell) pairs
    labels = [f'{short} {CELL_LABEL[cell]}' for (c, cell), short in
              zip(keys, [s for _, s in CLASSES for _ in CELLS])]
    m.index = m.columns = labels
    m = m.iloc[:ROW_CLASSES * len(CELLS)]
    m.to_csv(OUT + 'Figure_S6.tsv', sep='\t')
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    top = int(m.values.max())
    ax.imshow(m.values, cmap='Greys', vmin=0, vmax=top, interpolation='none')
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            v = m.values[i, j]
            ax.text(j, i, f'{v:,}' if v < 10000 else f'{v / 1000:.0f}k', ha='center', va='center', fontsize=4.8,
                    color='white' if v > top * 0.55 else '#1f2328')
    n = len(CELLS)
    for b in range(1, len(CLASSES)):                      # block borders between classes
        if b < ROW_CLASSES:
            ax.axhline(b * n - 0.5, color='black', lw=0.8)
        ax.axvline(b * n - 0.5, color='black', lw=0.8)
    cells = [CELL_LABEL[c] for c in CELLS]
    ax.set_xticks(range(m.shape[1]))
    ax.set_xticklabels(cells * len(CLASSES), rotation=90, fontsize=6)
    ax.set_yticks(range(m.shape[0]))
    ax.set_yticklabels(cells * ROW_CLASSES, fontsize=6)
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    tr_x = matplotlib.transforms.blended_transform_factory(ax.transData, ax.transAxes)
    tr_y = matplotlib.transforms.blended_transform_factory(ax.transAxes, ax.transData)
    for k, (_, short) in enumerate(CLASSES):              # class name above each column block
        ax.text(k * n + (n - 1) / 2, 1.11, short, transform=tr_x, ha='center', va='bottom', fontsize=7.5,
                fontweight='bold')
        if k < ROW_CLASSES:                               # and left of each row block
            ax.text(-0.045, k * n + (n - 1) / 2, short, transform=tr_y, ha='right', va='center', fontsize=7.5,
                    fontweight='bold')
    sm = matplotlib.cm.ScalarMappable(cmap='Greys', norm=matplotlib.colors.Normalize(0, top))
    cb = fig.colorbar(sm, ax=ax, fraction=0.02, pad=0.015)
    cb.set_label('events', fontsize=6.5)
    cb.ax.tick_params(labelsize=6)
    fig.text(0.02, -0.02, 'Figure S6', fontsize=8)
    save(fig, 'Figure_S6')
    ds_sc = m.loc[[l for l in m.index if l.startswith('DS')], [l for l in labels if l.startswith('SC')]]
    print('DS x SC (events DS in the row cell type and SC in the column cell type):')
    print(ds_sc.to_string())


if __name__ == '__main__':
    main()
