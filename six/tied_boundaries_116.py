#!/usr/bin/env python3
"""
Orthologous boundary pairs whose partner was chosen arbitrarily (Methods 2.1): the human boundary had two or more mouse
candidates tied on the ratio-based score, the canonical-transcript criterion and the average identity, and the first
in genomic coordinate order was taken (human side, 4,794 of the 390,686 human boundaries); or the same in reverse for
the mouse boundary (mouse side). Pairs whose partner was later replaced by the liftOver rule are not counted.
Same order and criteria as orthology_points_116.select_best.
Output: orthology/tied_boundaries_116_<variant>.tsv (position_h, position_m, tie: human / mouse / both, n_tied)
Usage: tied_boundaries_116.py [variant]   (default id50)
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import orthology_points_116 as O  # noqa: E402

KEY = ['Ratio_based_score', 'star_count', 'Average %id']


def tied_boundaries(variant='id50'):
    out = O.ORTH_DIR + f'tied_boundaries_116_{variant}.tsv'
    if os.path.exists(out):
        return pd.read_csv(out, sep='\t')
    min_id, rbh = O.VARIANTS[variant]
    pairs = pd.read_csv(O.ORTH_DIR + 'exon_pairs_116.tsv', sep='\t')
    pairs['min_id'] = pairs[['%id_human', '%id_mouse']].min(axis=1)
    p = pairs[pairs['min_id'] >= min_id]
    if rbh:
        p = p[p['reciprocal_best']]
    n = p.groupby('ensembl').size()
    df = O.to_points(p[p['ensembl'].isin(n[n > 1].index)])
    df['star_count'] = df['rank_h'].astype(str).add(df['rank_m'].astype(str)).str.count(r'\*')
    df = df.sort_values(KEY, ascending=[False, True, False])

    def ties(side, other):
        top = df.groupby(side)[KEY].transform('first')
        best = df[(df[KEY] == top).all(axis=1)]
        k = best.groupby(side)[other].nunique()
        return k[k > 1]

    th, tm = ties('position_h', 'position_m'), ties('position_m', 'position_h')
    pre = O.select_best(df.drop(columns='star_count'))[['position_h', 'position_m']]   # before the liftOver rule
    final = pd.read_csv(O.ORTH_DIR + f'unique_points_116_{variant}.txt', sep='\t', index_col=0)[['position_h', 'position_m']]
    final = final.merge(pre, on=['position_h', 'position_m'])   # partner not replaced by the liftOver rule
    final['human'] = final['position_h'].isin(th.index)
    final['mouse'] = final['position_m'].isin(tm.index)
    t = final[final['human'] | final['mouse']].copy()
    t['tie'] = t.apply(lambda r: 'both' if r['human'] and r['mouse'] else 'human' if r['human'] else 'mouse', axis=1)
    t['n_tied'] = [max(th.get(h, 1), tm.get(m, 1)) for h, m in zip(t['position_h'], t['position_m'])]
    t = t[['position_h', 'position_m', 'tie', 'n_tied']]
    t.to_csv(out, sep='\t', index=False)
    return t


def tie_liftover(variant='id50'):
    """liftOver check of the tied pairs (PI, 2026-11-29): the human boundary lifted to mm39 (UCSC hg38ToMm39 chain,
    as in liftover/liftover_boundaries.py) lands within 2 nt of the chosen mouse partner ('confirmed'), elsewhere
    ('not confirmed'), or cannot be lifted ('no liftOver'). Output: orthology/tied_boundaries_116_<variant>_liftover.tsv"""
    out = O.ORTH_DIR + f'tied_boundaries_116_{variant}_liftover.tsv'
    if os.path.exists(out):
        return pd.read_csv(out, sep='\t')
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'liftover'))
    import liftover_boundaries as L
    t = tied_boundaries(variant)
    chain = L.Chain(L.CHAIN, set(t['position_h'].str.split(':').str[0]))

    def check(h, m):
        c, p = h.split(':')
        x = chain.lift(c, int(p))
        if x is None:
            return 'no liftOver'
        mc, mp = m.split(':')
        return 'confirmed' if x[0] == mc and abs(x[1] - int(mp)) <= 2 else 'not confirmed'
    t['liftover'] = [check(h, m) for h, m in zip(t['position_h'], t['position_m'])]
    t.to_csv(out, sep='\t', index=False)
    return t


if __name__ == '__main__':
    t = tied_boundaries(sys.argv[1] if len(sys.argv) > 1 else 'id50')
    print(len(t), 'tied pairs;', t['tie'].value_counts().to_dict())
