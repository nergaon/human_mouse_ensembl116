#!/usr/bin/env python3
"""
HN11 supplementary tables (user, 2026-12-07): rebuilt after the human-side boundary correction, numbered by first
citation in the HN11 manuscript (table_numbers_116.OLD2NEW), written to revision_6ds/HN11/tables/.

  HN11  table                                   built by (internal name)
  S1    exon orthology                          make_tables_b_116 s1 (S1) from build_supp_tables_116.table_s4;
                                                + sheets short_alignment_pairs and human_side_liftover
  S2    datasets of this study and candidates   unchanged (no analysis input): HN9 Table_S3
  S3    samples                                 unchanged: HN9 Table_S2
  S4    datasets summary                        unchanged: HN9 Table_S4
  S5    compared samples                        unchanged: HN9 Table_S5
  S6    junction-level results                  build_supp_tables_116.table_s5 (S8)
  S7    human-mouse classification counts       build_supp_tables_116.table_s8 (S10)
  S8    classification of each event            build_supp_tables_116.table_s9 (S11)
  S9    sensitivity analyses                    build_supp_tables_116.table_s11 (S6)
  S10   functional enrichment                   build_supp_tables_116.table_s10 (S12)
  S11   single dataset pairs                    build_supp_tables_116.table_s7 (S9)
  S12   sex, age and tissue controls            make_tables_b_116 s13 (S13) from confounder_outputs_116 (run first with
                                                SUP=revision_6ds/HN11/tables/full_tables/)
The table and figure numbers inside the titles and legends are rewritten to the HN11 numbers.
"""
import os
import re
import shutil

import openpyxl
import pandas as pd
from openpyxl.styles import Font

import build_supp_tables_116 as bst
import make_tables_b_116 as mtb
import renumber_tables_hn9_116 as rn9
import table_numbers_116 as tn

E = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/'
OUT = E + 'revision_6ds/HN11/tables/'
FULL = OUT + 'full_tables/'
HN9 = E + 'revision_6ds/HN9/tables/'
FONT = 'Times New Roman'
UNCHANGED = {2: 3, 3: 2, 4: 4, 5: 5}   # HN11 number: HN9 number
# figure / Methods / Note references written by the table scripts (HN7-era names) -> HN11, explicit per legend
LEGEND_FIXES = [('(Figure S10, Supplementary Note 1)', '(Figure S7, Supplementary Note 2)'),
                ('Human-mouse pairs (Figure S9C)', 'Human-mouse pairs (Figure S3)'),
                ('queries of Methods 2.2', 'queries of Methods 2.3'),
                ('Selection criteria in Methods 2.2', 'Selection criteria in Methods 2.3'),
                ('(Methods 2.4): gene', '(Methods 2.5): gene'),
                ('(Methods 2.1: the human', '(Methods 2.2: the human')]
HN9_TABLE_TO_HN11 = {1: 1, 2: 3, 3: 2, 4: 4, 5: 5, 6: 6, 7: 7, 8: 8, 9: 9, 10: 10, 11: 12, 12: 11}


def fix_refs(text, tables_from_hn9=False):
    if not isinstance(text, str):
        return text
    if tables_from_hn9:
        text = re.sub(r'(Tables? S\d+(?:(?:, | and |-|–)S\d+)*)',
                      lambda m: re.sub(r'S(\d+)', lambda k: f'S{HN9_TABLE_TO_HN11[int(k.group(1))]}', m.group(0)), text)
    for a, b in LEGEND_FIXES:
        text = text.replace(a, b)
    return text


def human_side_sheet(wb):
    d = pd.read_csv(E + 'revision_6ds/HN11/orthology/human_boundary_decisions_id50.tsv', sep='\t')
    d = d[['symbol', 'old_human', 'mouse', 'new_human', 'projection', 'decision']].rename(columns={
        'symbol': 'gene', 'old_human': 'human boundary (paired by exon identity)', 'mouse': 'mouse partner',
        'new_human': 'human site projecting onto the partner', 'projection': 'projected position (mm39)',
        'decision': 'decision'}).replace({'decision': {'switch': 'replaced',
                                                       'keep_already_paired': 'kept (site already paired)'}})
    ws = wb.create_sheet('human_side_liftover')
    ws['A1'] = wb.worksheets[0]['A1'].value
    ws['A2'] = ('The ambiguous boundary pairs whose paired human boundary is not a splice site of the Ensembl canonical '
                'transcript and does not project (UCSC hg38ToMm39 liftOver) within 2 nt of the mouse partner, while '
                'another annotated human site of the same type within 30 nt, which is a splice site of the canonical '
                'transcript, does (Methods 2.2). replaced: the human boundary of the pair was replaced by that site; kept: '
                'that site is already paired with another mouse boundary.')
    ws.append(list(d.columns))
    for r in d.itertuples(index=False):
        ws.append(list(r))
    ws.freeze_panes = 'A4'
    for col in ws.iter_cols(min_row=3, max_row=ws.max_row):
        ws.column_dimensions[col[0].column_letter].width = min(max(len(str(c.value or '')) for c in col) + 2, 45)


def finish(path, tables_from_hn9=False, extra=None):
    wb = openpyxl.load_workbook(path)
    for ws in wb.worksheets:
        for row in ws.iter_rows(min_row=1, max_row=2):
            for c in row:
                c.value = fix_refs(c.value, tables_from_hn9)
    if extra:
        extra(wb)
    for ws in wb.worksheets:
        for row in ws.iter_rows():
            for c in row:
                if c.value is not None and c.font.name != FONT:
                    f = c.font
                    c.font = Font(name=FONT, size=f.size, bold=f.bold, italic=f.italic, color=f.color,
                                  underline=f.underline)
    wb.save(path)


def main():
    os.makedirs(FULL, exist_ok=True)
    # unchanged tables
    for new, old in UNCHANGED.items():
        shutil.copyfile(HN9 + f'Table_S{old}.xlsx', OUT + f'Table_S{new}.xlsx')
        finish(OUT + f'Table_S{new}.xlsx', tables_from_hn9=True)
    # analysis tables, built from the current events
    bst.OUT = FULL
    bst.table_s4()                                  # full orthology table, input of the short S1
    bst.OUT = OUT
    ann = pd.read_csv(bst.ED + 'classification/events_annotation.tsv', sep='\t')
    status = pd.read_csv(bst.ED + 'classification/event_status_by_cell.tsv', sep='\t')
    points = pd.read_csv(bst.BASE + f'orthology/unique_points_116_{bst.V}.txt', sep='\t', index_col=0)
    bst.table_s5(points, ann)
    bst.table_s7()
    bst.table_s8()
    bst.table_s9(status, bst.descriptions(), ann)
    bst.table_s10()
    bst.table_s11()
    mtb.SUP, mtb.FULL = OUT, FULL
    mtb.main(['S1', 'S13'])
    rn9.SHORT_PAIRS = E + 'revision_6ds/HN7/short_alignment_pairs.xlsx'   # rebuilt by rerun_humanfix_downstream.sh
    finish(OUT + 'Table_S1.xlsx', extra=lambda wb: (rn9.short_pairs_sheet(wb), human_side_sheet(wb)))
    for n in range(6, 13):
        finish(OUT + f'Table_S{n}.xlsx')
    for n in range(1, 13):
        wb = openpyxl.load_workbook(OUT + f'Table_S{n}.xlsx', read_only=True)
        print(f'Table_S{n}:', wb.worksheets[0]['A1'].value, '|', wb.sheetnames)


if __name__ == '__main__':
    main()
