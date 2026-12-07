#!/usr/bin/env python3
"""
Pooled LeafCutter design: ALL human samples (H1 GSE60424, H2 GSE115736, H3 GSE118165) against ALL mouse samples
(M1 GSE116177, M2 GSE287527 / GSE261448 / ENCODE4 / GSE313371), one LeafCutter run per immune cell type.

Comparisons (directory <out>/<set>/<comparison>/<cell>/groups_file.txt)
  original/HM          human (H1+H2+H3) vs mouse (M1+M2), M1 groups as in the manuscript
  matched/HM           same with M1 restricted to naive CD4/CD8 T and blood monocytes (reviewer 4)
  <set>/null_<..>      the nine other splits of the five datasets into three and two that mix the species
                       (e.g. null_H1H2M1 = H1+H2+M1 vs H3+M2), for both sample sets. They estimate the events
                       called by dataset differences alone (expected false positives / FDR of the human-mouse call).
The first group of a groups file is the three-dataset side (human for HM), the second the two-dataset side
(mouse for HM), so dPSI = second - first = mouse - human for HM.
Cell types without >= 2 samples in a group are skipped.

Output: <out>/<set>/<comparison>/<cell>/groups_file.txt, <out>/jobs.txt (one directory per line),
        <out>/sample_design.tsv
Usage: merge_design_116.py --counts AS_clusters_value.txt --out-dir DIR
"""
import argparse
import itertools
import os

import pandas as pd

from leafcutter_design_116 import assign

CELLS = ['NveB', 'CD4T', 'CD8T', 'NK', 'Mono']
DATASETS = ['H1', 'H2', 'H3', 'M1', 'M2']
HUMAN = ('H1', 'H2', 'H3')


def comparisons():
    """(name, three-dataset side, other side) -- the species split first, then the nine mixed splits."""
    out = [('HM', HUMAN, ('M1', 'M2'))]
    for s in itertools.combinations(DATASETS, 3):
        if s != HUMAN:
            out.append(('null_' + ''.join(s), s, tuple(d for d in DATASETS if d not in s)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--counts', required=True)
    ap.add_argument('--out-dir', required=True)
    args = ap.parse_args()
    columns = pd.read_csv(args.counts, sep='\t', index_col=0, nrows=1).columns
    design = pd.DataFrame([(c, *a) for c in columns if (a := assign(c))],
                          columns=['sample', 'dataset', 'cell', 'matched'])
    os.makedirs(args.out_dir, exist_ok=True)
    design.to_csv(os.path.join(args.out_dir, 'sample_design.tsv'), sep='\t', index=False)
    print(design[design['cell'].isin(CELLS)].groupby(['cell', 'dataset']).size().unstack(fill_value=0))

    jobs = []
    for sample_set in ('original', 'matched'):
        d = design if sample_set == 'original' else design[design['matched']]
        for name, side_a, side_b in comparisons():
            for cell in CELLS:
                ga = d[d['dataset'].isin(side_a) & (d['cell'] == cell)]['sample']
                gb = d[d['dataset'].isin(side_b) & (d['cell'] == cell)]['sample']
                if len(ga) < 2 or len(gb) < 2:
                    print(f'skip {sample_set} {name} {cell}: {len(ga)} vs {len(gb)} samples')
                    continue
                path = os.path.join(args.out_dir, sample_set, name, cell)
                os.makedirs(path, exist_ok=True)
                pd.concat([pd.DataFrame({'s': ga, 'g': 'A_' + ''.join(side_a)}),
                           pd.DataFrame({'s': gb, 'g': 'B_' + ''.join(side_b)})]) \
                    .to_csv(os.path.join(path, 'groups_file.txt'), sep='\t', header=False, index=False)
                jobs.append(path)
    with open(os.path.join(args.out_dir, 'jobs.txt'), 'w') as f:
        f.write('\n'.join(jobs) + '\n')
    print(len(jobs), 'LeafCutter runs')


if __name__ == '__main__':
    main()
