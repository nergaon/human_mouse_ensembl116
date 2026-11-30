#!/usr/bin/env python3
"""
Tables S4 (datasets summary) and S5 (compared samples) as Excel sheets, without building the old supplementary docx
(the supplement is now built from the PI's TS2 version by sm_docx_116.py). Rows from make_supplementary_docx_116.py.
Output: revision_6ds/HN7/supplementary/Table_S4.xlsx, Table_S5.xlsx
"""
import pandas as pd

import build_supp_tables_116 as bst
import make_supplementary_docx_116 as M

bst.write('Table_S4', 'Supplementary Table S4: Datasets summary',
          '-i (min_samples_per_intron) and -g (min_samples_per_group) of LeafCutter were set to 60% of the smallest '
          'group, and at least 2: 3 for H2 vs M2 in CD4T, CD8T and NK, and 2 in all other comparisons. Mapped '
          'reads: SAMtools flagstat mapped reads (alignments of paired reads are counted per mate).',
          {'datasets': pd.DataFrame(M.table_s1(), columns=['Dataset', 'Accession', 'Cell type', 'Replicates',
                                                           'Average mapped reads'])})
bst.write('Table_S5', 'Supplementary Table S5: Compared samples',
          'Each row is one comparison of group 1 vs group 2. Group = dataset:cell type (datasets as in Table S4); '
          'the samples of each group are listed in Table S2 (column group_name). FH vs FM (fibroblasts) were '
          'compared as a single pair.',
          {'comparisons': pd.DataFrame(M.compared_samples(), columns=['Group 1', 'Group 2', 'Reason'])})
