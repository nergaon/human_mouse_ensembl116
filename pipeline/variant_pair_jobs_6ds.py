#!/usr/bin/env python3
"""
LeafCutter designs of the 9 human-mouse dataset pairs x 5 immune cell types for an orthology variant other than id50
(the pairwise P <= 0.05 requirement of the DS rule, pairwise_p_116.py). id50 gets all 15 pairs + FH-FM from
build_events_6ds.py. Output: events/<variant>_6ds/leafcutter/original/<H>_<M>/<cell>/groups_file.txt and jobs.txt.
Usage: variant_pair_jobs_6ds.py <variant>   (id70, id80, id50_rbh)
"""
import itertools
import os
import sys

import pandas as pd

E = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/events/'
CELLS = ['CD4T', 'CD8T', 'NveB', 'NK', 'Mono']
v = sys.argv[1]
out = E + f'{v}_6ds/leafcutter/'
design = pd.read_csv(E + f'{v}_6ds/sample_design.tsv', sep='\t')
jobs = []
for a, b in itertools.product(['H1', 'H2', 'H3'], ['M1', 'M2', 'M3']):
    for cell in CELLS:
        ga = design.loc[(design['dataset'] == a) & (design['cell'] == cell), 'sample']
        gb = design.loc[(design['dataset'] == b) & (design['cell'] == cell), 'sample']
        if len(ga) < 2 or len(gb) < 2:
            continue
        path = out + f'original/{a}_{b}/{cell}'
        os.makedirs(path, exist_ok=True)
        pd.concat([pd.DataFrame({'s': ga, 'g': a}), pd.DataFrame({'s': gb, 'g': b})]).to_csv(
            path + '/groups_file.txt', sep='\t', header=False, index=False)
        jobs.append(path)
open(out + 'jobs.txt', 'w').write('\n'.join(jobs) + '\n')
print(v, len(jobs), 'LeafCutter runs')
