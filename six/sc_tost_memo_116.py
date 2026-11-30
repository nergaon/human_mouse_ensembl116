#!/usr/bin/env python3
"""
Memo for the PI (2026-11-29): splicing conserved (SC) defined by an equivalence test (TOST, 90% CI of the human-mouse
dPSI within +-0.05) instead of ANOVA P > 0.1 and dataset-PSI range <= 0.05. Numbers from the scratch analysis
(sc_options*.py, sc_ci.py, sc_tost_impact.py); nothing in the pipeline outputs was changed.
Output: ensembl116/revision_6ds/SC_definition_equivalence_test.docx
"""
from docx import Document
from docx.shared import Pt

import docx_style_116 as S

OUT = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/SC_definition_equivalence_test.docx'

doc = Document()
S.apply_style(doc)


def para(text, bold=False, italic=False):
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.bold, r.italic = bold, italic
    return p


def heading(text):
    para(text, bold=True)


def bullet(text):
    doc.add_paragraph(text, style='List Bullet')


def table(rows, bold_first=True):
    t = doc.add_table(rows=len(rows), cols=len(rows[0]))
    t.style = 'Table Grid'
    for i, row in enumerate(rows):
        for j, v in enumerate(row):
            c = t.cell(i, j)
            c.text = ''
            r = c.paragraphs[0].add_run(str(v))
            r.bold = bold_first and i == 0
            for p in c.paragraphs:
                p.paragraph_format.space_after = Pt(0)
    doc.add_paragraph()


para('Splicing conserved events: an equivalence test instead of ANOVA P > 0.1 and range ≤ 0.05', bold=True)
para('Nothing in the manuscript, figures or tables was changed; all numbers below are from a separate calculation '
     'on the current data (id50, six datasets, five immune cell types).', italic=True)

heading('1. Why almost all splicing conserved events have one dominant isoform')
para('Splicing conserved (SC) currently requires LeafCutter ANOVA P > 0.1 and a range of the six dataset PSIs ≤ 0.05 in '
     'every junction. Both conditions are much easier to meet when one isoform dominates:')
table([['Minor product usage', 'Comparable classifications', 'Range ≤ 0.05', 'ANOVA P > 0.1', 'SC'],
       ['< 1%', '3,730', '21.8%', '10.8%', '8.9%'],
       ['1-5%', '2,828', '13.4%', '6.3%', '4.0%'],
       ['5-10%', '1,241', '0.9%', '3.0%', '0.5%'],
       ['10-20%', '1,139', '0.1%', '2.4%', '0.1%'],
       ['20-50%', '1,265', '≈0%', '≈2%', '≈0%']])
bullet('The range is an absolute PSI distance. The variation of PSI between samples and laboratories scales roughly with '
       'PSI × (1 − PSI): it is close to zero when one isoform is at 99% and largest at 50%. Six datasets from different '
       'laboratories rarely stay within 0.05 of each other when both isoforms are used.')
bullet('ANOVA P > 0.1 is absence of evidence: with good coverage, small differences between laboratories are detected '
       'in balanced events, but not in near-constitutive ones.')
para('So the dominance of one isoform is largely built into the definition, and partly reflects that balanced events '
     'really do vary more between datasets.')

heading('2. Alternative definitions')
para('Each row gives the SC classifications (event × cell type), the SC events, and how many SC classifications have a '
     'minor product of at least 10% (24% of all comparable classifications do).')
table([['Rule', 'SC classifications', 'SC events', 'Minor ≥ 10%', 'Shared with current'],
       ['Current: ANOVA P > 0.1, range ≤ 0.05', '473', '267', '2', '473'],
       ['ANOVA P > 0.1, range ≤ 0.10', '585', '354', '13', '473'],
       ['Range ≤ 0.10, no ANOVA', '2,240', '926', '25', '473'],
       ['90% CI within ±0.05 (TOST, α = 0.05)', '1,185', '436', '2', '458'],
       ['80% CI within ±0.05 (TOST, α = 0.10)', '1,416', '535', '7', '473'],
       ['90% CI within ±0.10', '2,210', '934', '22', '473'],
       ['80% CI within ±0.10', '3,066', '1,337', '45', '473']])
para('No definition yields many SC events with two clearly used isoforms. Rescaled ranges (logit or arcsine-square-root '
     'of PSI, threshold set to give 473 classifications) add 10-23 such events, but these vary by 0.08-0.21 PSI between '
     'datasets.')

heading('3. The proposed rule: 90% CI of the human-mouse ΔPSI within ±0.05')
para('For each event, cell type and junction: (1) the mean PSI of each dataset (over its samples); (2) ΔPSI = mean of the '
     'three human datasets − mean of the three mouse datasets; (3) the 90% CI of ΔPSI (Welch t), from the variation among '
     'the three human and among the three mouse datasets; (4) the event is SC if the CI of every junction lies within '
     '−0.05 to +0.05. There is no ANOVA condition. Comparable events and the DS rule are unchanged.')
para('This is the standard equivalence test (TOST, two one-sided tests at α = 0.05): it shows that the human-mouse '
     'difference is smaller than 0.05, rather than failing to detect a difference. It is the same test that already '
     'defines SC in the single human-mouse fibroblast pair (effect_size_analysis.py), so immune cells and fibroblasts '
     'would use one definition. It compares the human mean with the mouse mean; differences between datasets of the '
     'same species widen the CI but do not by themselves prevent SC.')
para('Example, SRSF7 skipped exon, NK cells (SC): inclusion junctions ΔPSI 0.004 (90% CI −0.034 to 0.042) and −0.007 '
     '(−0.033 to 0.019), skipping junction 0.003 (−0.030 to 0.036). In B cells the same event is inconclusive: one '
     'inclusion junction has ΔPSI −0.017 but a CI of −0.067 to 0.032, because M1 (0.502) and M3 (0.439) differ.')

heading('4. What would change')
table([['', 'Current', '90% CI within ±0.05'],
       ['SC per cell type (T4, T8, B, NK, Mo)', '103, 83, 76, 74, 137', '220, 254, 219, 213, 279'],
       ['SC, % of comparable', '2.8-4.9%', '8.3-9.9%'],
       ['Inconclusive, % of comparable', '89-93%', '84-88%'],
       ['SC classifications / events / genes', '473 / 267 / 250', '1,185 / 436 / 387'],
       ['Genes with DS and SC events / SC-only genes', '39 / 211', '57 / 330'],
       ['SC in all five immune cell types', '2 (DBNL, JAK1)', '91'],
       ['SC in ≥ 3 cell types (Figure 3D heatmap)', '61', '212'],
       ['SC classifications of two-junction events', '96%', '93%'],
       ['Mean (max) dataset range of SC classifications', '0.018 (0.050)', '0.022 (0.061)'],
       ['Classifications with minor ≥ 5% that are SC', '0.2% (8 of 3,645)', '0.3% (11 of 3,645)'],
       ['Classifications with minor < 5% that are SC', '6.8%', '17.2%'],
       ['Immune SC events, status in fibroblasts (DS / SC / inconclusive)', '0-3 / 31-38 / 62-69%',
        '0-1 / 28-30 / 69-70%'],
       ['Fibroblast SC events that are SC in immune cells', '4-6%', '9-11%'],
       ['Events DS in one immune cell type and SC in another', '0', '2 (section 5)']])
bullet('DS is unchanged (783 classifications, 471 events).')
bullet('458 of the 473 current SC classifications remain SC; the 15 that drop out have CI bounds of 0.050-0.062.')
bullet('The 91 events SC in all five cell types are mostly alternative 3\' splice sites in ribosomal protein and '
       'translation genes (RPL/RPS, EIF3I, EIF3L, EIF4A1, EIF4B, EEF1B2) and RNA-binding proteins (HNRNPA1, HNRNPU, '
       'RBM39, DDX5).')
bullet('Enrichment of the SC-only genes (FDR ≤ 0.1): 33 Reactome terms (translation elongation and initiation, NMD, rRNA '
       'processing), 11 GO biological processes (cytoplasmic translation, ribosome biogenesis, aerobic respiration) and '
       'two hallmark sets (oxidative phosphorylation, MYC targets); currently 23, 5 and 3 (fatty acid metabolism drops '
       'out). The DS-only genes are still enriched only for UV_RESPONSE_DN (FDR 0.018).')
bullet('The one-isoform pattern remains: 99% of the SC classifications of two-junction events and skipped exons have a '
       'minor product below 5%.')
bullet('Figure 3D would need a stricter cutoff (SC in ≥ 4 or all 5 cell types), and the SC numbers in the text, Table 1, '
       'Figure 3 and Tables S9-S11 would change.')

heading('5. The two events that would be DS in one cell type and SC in another')
para('Under the current rule no event is DS in one immune cell type and SC in another. Under the equivalence test two '
     'events are. In both, human almost always uses one product, mouse lymphocytes use the minor product in about 10% '
     'of reads, and mouse monocytes do not:')
table([['Event', 'Cell type', 'Mean human PSI (major junction)', 'Mean mouse PSI (major junction)', 'Status'],
       ['HMGB1, complex (clu_15590)', 'T4', '0.98', '0.86', 'DS (gap 0.12)'],
       ['', 'T8, B, NK', '0.97, 1.00, 0.95', '0.93, 0.90, 0.88', 'inconclusive'],
       ['', 'Mo', '0.98', '0.97', 'SC (90% CI within ±0.048)'],
       ['', 'Fibroblasts', '', '', 'inconclusive'],
       ['KLF3, skipped exon (clu_70891)', 'T8', '0.99 (skipping)', '0.87 (skipping)', 'DS (gap 0.12)'],
       ['', 'T4, B', '0.97, 0.99', '0.93, 0.91', 'inconclusive'],
       ['', 'Mo', '0.99', '0.96', 'SC (90% CI within ±0.040)'],
       ['', 'NK', '', '', 'not comparable'],
       ['', 'Fibroblasts', '', '', 'inconclusive']])
para('In monocytes both events have a highly significant ANOVA (adjusted P < 0.001) but a difference of only 0.01-0.03 '
     'PSI. The equivalence test calls them SC because the difference is reliably smaller than 0.05; the current rule '
     'does not, because the ANOVA is significant. These two events could be described as differentially spliced in '
     'mouse lymphocytes and conserved in monocytes, i.e. a cell-type-specific species difference. Alternatively, the '
     'claim "no event is SC in one cell type and DS in another" could be dropped.')

heading('6. Points to decide')
bullet('Keep the current definition (and the Discussion caveat that a similar use ratio is easier to demonstrate when '
       'one product dominates), or adopt the equivalence test (one definition for immune cells and fibroblasts, a larger '
       'and more robust SC set, but many numbers and Figure 3 change).')
bullet('If adopted: the cutoff for the Figure 3D heatmap (≥ 4 or 5 cell types), and how to describe HMGB1 and KLF3.')

S.finalize(doc)
doc.save(OUT)
print('wrote', OUT)
