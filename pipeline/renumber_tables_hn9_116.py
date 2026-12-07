#!/usr/bin/env python3
"""
HN9 supplementary tables (user, 2026-12-02): the published tables of revision_6ds/HN7/supplementary/ (the short
versions where there is one; nothing is rebuilt, so no full table is created) copied to revision_6ds/HN9/tables/
with the numbers of their first citation in the HN9 manuscript, and the table numbers in their titles and legends
changed accordingly. Table S1 gets the sheet short_alignment_pairs (short_alignment_pairs_116.py): the boundary pairs
aligned over fewer than 20 nt that were kept because their liftOver projection lands on the partner.

HN7 number -> HN9 number: S1-S5 unchanged, S7 -> S6, S9 -> S7, S10 -> S8, S6 -> S9, S11 -> S10, S12 -> S11, S8 -> S12.
"""
import os
import re

import openpyxl
import pandas as pd
from openpyxl.styles import Font

SRC = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN7/supplementary/'
DST = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN9/tables/'
SHORT_PAIRS = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN7/short_alignment_pairs.xlsx'
HN7_TO_HN9 = {1: 1, 2: 2, 3: 3, 4: 4, 5: 5, 6: 9, 7: 6, 8: 12, 9: 7, 10: 8, 11: 10, 12: 11}
REF = re.compile(r'(Tables? S\d+(?:(?:, | and |-|–)S\d+)*)')
FONT = 'Times New Roman'


def renum(text):
    if not isinstance(text, str):
        return text
    text = REF.sub(lambda m: re.sub(r'S(\d+)', lambda k: f'S{HN7_TO_HN9[int(k.group(1))]}', m.group(0)), text)
    # Methods section numbers of the HN9 numbering (2.2 liftOver, 2.5 event definition and exclusion)
    return text.replace('(Methods 2.4): gene', '(Methods 2.5): gene').replace('(Methods 2.1: the human', '(Methods 2.2: the human')


def short_pairs_sheet(wb):
    t = pd.read_excel(SHORT_PAIRS, 'boundaries')
    t = t.drop(columns=['source']).rename(columns={'events using it': 'alternative splicing events using the pair'})
    ws = wb.create_sheet('short_alignment_pairs')
    ws['A1'] = wb.worksheets[0]['A1'].value
    ws['A2'] = (f'The {len(t)} orthologous boundary pairs used by the alternative splicing events whose exon pairs were '
                'all aligned over fewer than 20 nt (longest compared length given), but whose human boundary projects '
                'within 2 nt of the mouse partner (UCSC hg38ToMm39 liftOver), so they were kept in the analysis '
                '(Methods 2.2). The pairs whose projection is not on the partner are unsupported, and their events are '
                'in the sheet excluded_events.')
    ws.append(list(t.columns))   # header in row 3, as in the other sheets
    for r in t.itertuples(index=False):
        ws.append([None if pd.isna(v) else v for v in r])
    ws.freeze_panes = 'A4'
    for col in ws.iter_cols(min_row=3, max_row=ws.max_row):
        ws.column_dimensions[col[0].column_letter].width = min(max(len(str(c.value or '')) for c in col) + 2, 40)


def main(only=None):
    os.makedirs(DST, exist_ok=True)
    for old, new in HN7_TO_HN9.items():
        if only and old not in only:
            continue
        wb = openpyxl.load_workbook(SRC + f'Table_S{old}.xlsx')
        for ws in wb.worksheets:
            for row in ws.iter_rows(min_row=1, max_row=2):
                for c in row:
                    c.value = renum(c.value)
        if new == 1:
            short_pairs_sheet(wb)
        for ws in wb.worksheets:   # Times New Roman everywhere (the new sheet included)
            for row in ws.iter_rows():
                for c in row:
                    if c.value is not None and c.font.name != FONT:
                        f = c.font
                        c.font = Font(name=FONT, size=f.size, bold=f.bold, italic=f.italic, color=f.color,
                                      underline=f.underline)
        wb.save(DST + f'Table_S{new}.xlsx')
        print(f'Table_S{old} -> Table_S{new}:', wb.worksheets[0]['A1'].value)


if __name__ == '__main__':
    import sys
    main([int(a) for a in sys.argv[1:]] or None)   # HN7 numbers to redo, e.g. 1
