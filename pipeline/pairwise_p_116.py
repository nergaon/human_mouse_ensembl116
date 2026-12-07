#!/usr/bin/env python3
"""
LeafCutter P values (not adjusted) of the single dataset-pair comparisons, for the DS requirement added on 2026-11-29
(user): a differentially spliced event must also have LeafCutter P <= 0.05 in every human-mouse dataset pair
(every pair across the two groups, for the splits) in which it could be tested (pairs in which LeafCutter did not
test the event, e.g. too few samples with reads, are ignored).
Source: events/<variant>/leafcutter/original/<A>_<B>/<cell>/leafcutter_ds_cluster_significance.txt
"""
import os
from functools import lru_cache

import numpy as np
import pandas as pd

BASE = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/events/'
ORDER = ['H1', 'H2', 'H3', 'M1', 'M2', 'M3']
PAIR_P = 0.05


def available(variant):
    return os.path.isdir(BASE + f'{variant}/leafcutter/original/H1_M1')


@lru_cache(maxsize=None)
def pair_p(variant, a, b, cell):
    a, b = sorted((a, b), key=ORDER.index)
    d = pd.read_csv(BASE + f'{variant}/leafcutter/original/{a}_{b}/{cell}/leafcutter_ds_cluster_significance.txt',
                    sep='\t')
    return pd.Series(d['p'].to_numpy(), index=d['cluster'].str.split(':').str[1])


def all_tested_significant(variant, cell, clusters, pairs):
    """Boolean Series over clusters: P <= 0.05 in every pair in which the event was tested (NaN pairs ignored)."""
    ok = pd.Series(True, index=pd.Index(clusters))
    for a, b in pairs:
        p = pair_p(variant, a, b, cell).reindex(ok.index)
        ok &= p.isna() | (p <= PAIR_P)
    return ok


def n_failing(variant, cell, clusters, pairs):
    n = pd.Series(0, index=pd.Index(clusters))
    for a, b in pairs:
        p = pair_p(variant, a, b, cell).reindex(n.index)
        n += (p > PAIR_P).astype(int)
    return n
