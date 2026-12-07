#!/usr/bin/env python3
"""
HN11 Supplementary Material (user, 2026-12-07): HN9's Supplementary_Material_HN9.docx with its earlier (HN9) tracked
changes accepted, and the HN11 changes tracked (author Hadas Ner-gaon):
  - Notes in the order of the HN11 manuscript: Note 1, exon orthology definitions (moved out of the HN9 Note 1);
    Note 2, within-species differences and the splits (HN9 Note 1); Note 3, sex, age and tissue (HN9 Note 2)
  - numbers after the human-side boundary correction (events/id50_6ds_anova, HN11/tables)
  - table and figure numbers of HN11 (hn11_tables_116.py, hn11_figures_116.py); the table list in the new order;
    legends S1-S8 in order: S2 junction counts, S3 every single comparison, S5 ARHGAP45/ATF7IP (new panels B, E),
    S6 PUF60, S7 amplitude, S8 controls (in Note 3); the legends of figures that are not in HN11 (co-occurrence,
    UCKL1, single dataset pairs) deleted
Output: revision_6ds/HN11/Supplementary_Material_HN11_tracked.docx
Run with a python that has lxml (Anaconda3-2025.06).
"""
import pandas as pd
from lxml import etree

import accept_tracked_116 as A
import tracked_docx_116 as T

E = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/'
IN = E + 'HN9/Supplementary_Material_HN9.docx'
OUT = E + 'HN11/Supplementary_Material_HN11_tracked.docx'

NOTE1_HEAD = 'Supplementary Note 1 – Effect of the definition of exon orthology on the human-mouse classification'
NOTE1 = ('Because a 50% identity threshold may be permissive, particularly for short aligned sequences, the whole analysis '
         'was repeated with orthologous exons defined by at least 70% or 80% identity, and by 50% identity with reciprocal '
         'best matches only (Table S1). With these definitions, 333, 279 and 386 events were differentially spliced in at '
         'least one immune cell type (compared with 380 at 50% identity), and 101-137, 84-119 and 118-156 events in each '
         'cell type, compared with 117-155 (Table S9, sheet orthology_cutoff). When only the events with well-supported '
         'splice-site correspondence were considered (the same distance between the alternative splice sites, or the same '
         'skipped exon length, in human and mouse), 58-93 of the 1,616-1,871 comparable events in each cell type were '
         'differentially spliced (Table S9, sheet splice_site_subset).')
S3 = ('Figure S3 - Classification of the orthologous alternative splicing events in every single comparison. A. Number of '
      'comparable events in each immune cell type in each of the three human-human, three mouse-mouse and nine '
      'human-mouse dataset pairs, in the human-mouse classification over the six datasets (Figure 1C), and between human '
      'and mouse fibroblasts (Fb). B. Percentage of the comparable events that are differentially spliced, splicing '
      'conserved or inconclusive in the same comparisons (dataset pairs: Figure S1C; six datasets: Figure 1C); the values '
      'of each dataset pair are in Table S11. C, D. The events that are differentially spliced or splicing conserved in '
      'exactly two immune cell types: (C) the events that are differentially spliced in at least one of them and (D) the '
      'other events; their status in each immune cell type and in fibroblasts (Fb), one row per event, labeled by gene '
      '(differentially spliced events in three or more immune cell types are shown in Figure 2D). T4, T8 – CD4 and CD8 '
      'T cells; B – B cells; NK – NK cells; Mo – monocytes.')
S5 = ('Figure S5 - Alternative first exons that are differentially spliced in one immune cell type and splicing conserved '
      'in another. (A-C) ARHGAP45: differentially spliced in monocytes and splicing conserved in CD4 T cells. (D-F) ATF7IP: '
      'differentially spliced in CD8 T cells and NK cells and splicing conserved in B cells. (A, D) The exons at the ends '
      'of the junctions of the event in human and mouse, drawn 5\' to 3\' in the direction of transcription; arcs, '
      'junctions, in the colors of C and F; exon labels, rank in the Ensembl canonical transcript (*, not in it) and '
      'length. (B, E) PSI of the light blue junction in each human (circles) and mouse (squares) dataset (the mean over '
      'its samples with at least 20 JSRs in the event) in each immune cell type and in fibroblasts (Fb, one human and one '
      'mouse dataset), and the class of the event in that cell type above it: DS, differentially spliced; SC, splicing '
      'conserved; Inc., inconclusive; NC, not comparable. (C, F) Junction spanning reads (top) and PSI (bottom) of each '
      'sample, by cell type and, within each cell type, by dataset. T4, CD4 T cells; T8, CD8 T cells; B, B cells; NK, NK '
      'cells; Mo, monocytes; M3, M2, M1, mouse datasets; H1, H2, H3, human datasets.')

TEXT = [
    # Note 2 (HN9 Note 1)
    ('Supplementary Note 1 – Within-species differences and robustness of the human-mouse classification',
     'Supplementary Note 2 – Within-species differences and splits of the datasets that mix the species', True),
    ('(Methods 2.6; Figure S1C, Figure S9, Table S8)', '(Methods 2.6; Figure S1C, Figure S3, Table S11)'),
    ('and in the mouse-mouse comparisons, 5-39% (Table 1, Figures S9A, B). Human-mouse dataset pairs differed more (35-59% differentially spliced; Figure S9C).',
     'and in the mouse-mouse comparisons, 5-40% (Table 1, Figure S3B). Human-mouse dataset pairs differed more (35-59% differentially spliced; Figure S3B).'),
    ('Among the 2,272-2,721 events per cell type', 'Among the 2,282-2,738 events per cell type'),
    ('(Figure S10A)', '(Figure S7A)'),
    ('(r = 0.89-0.99; Figures S10B, C, Table S6)', '(r = 0.89-0.99; Figures S7B, C, Table S9)'),
    ('had a mean max(|ΔPSI|) of 0.30-0.40', 'had a mean max(|ΔPSI|) of 0.31-0.40'),
    ('and 13-49% of them had', 'and 13-50% of them had'),
    ('In these nine splits, 0-15 events per cell type and split were differentially spliced, compared with 118-157 in the human-mouse split (Table S6).',
     'In these nine splits, 0-16 events per cell type and split were differentially spliced, compared with 117-155 in the human-mouse split (Table S9).'),
    # Note 3 (HN9 Note 2)
    ('Supplementary Note 2 – Sex, age and tissue effect on splicing', 'Supplementary Note 3 – Sex, age and tissue effect on splicing'),
    ('as for the mouse datasets of the main analysis (Methods 2.3)', 'as for the mouse datasets of the main analysis (Methods 2.4)'),
    ('(1,963-2,720 events per comparison; Figure S1C)', '(1,970-2,737 events per comparison; Figure S1C)'),
    ('and 0-5.4% between tissues (Figure S7A, Table S12)', 'and 0-5.5% between tissues (Figure S8A, Table S12)'),
    ('the median max(|ΔPSI|) was 0.015-0.044 in the controls', 'the median max(|ΔPSI|) was 0.015-0.045 in the controls'),
    ('respectively (Figures S7B, C)', 'respectively (Figures S8B, C)'),
    ('(median max(|ΔPSI|) 0.051-0.095)', '(median max(|ΔPSI|) 0.052-0.096)'),
    ('datasets of the same species (Figure S7, Table S12).', 'datasets of the same species (Figure S8, Table S12).'),
    ('Figure S7 - Sex, age and tissue of origin have a small effect on splicing.', 'Figure S8 - Sex, age and tissue of origin have a small effect on splicing.'),
    # table list
    ('Table S12 (Table_S12.xlsx, and in Supplementary Note 2)', 'Table S12 (Table_S12.xlsx, and in Supplementary Note 3)'),
    ('Table S2 (Table_S2.xlsx): Samples.', 'Table S2 (Table_S2.xlsx): Datasets of this study and candidate datasets.', True),
    ('Table S3 (Table_S3.xlsx): Datasets of this study and candidate datasets.', 'Table S3 (Table_S3.xlsx): Samples.', True),
    ('Table S6 (Table_S6.xlsx): Sensitivity analyses.', 'Table S6 (Table_S6.xlsx): Junction-level LeafCutter differential splicing results.', True),
    ('Table S7 (Table_S7.xlsx): Orthologous junctions.', 'Table S7 (Table_S7.xlsx): Human-mouse classification of the alternative splicing events.', True),
    ('Table S8 (Table_S8.xlsx): Single dataset pairs.', 'Table S8 (Table_S8.xlsx): Classification of each orthologous alternative splicing event.', True),
    ('Table S9 (Table_S9.xlsx): Human-mouse classification of the alternative splicing events.', 'Table S9 (Table_S9.xlsx): Sensitivity analyses.', True),
    ('Table S10 (Table_S10.xlsx): Classification of each orthologous alternative splicing event.',
     'Table S10 (Table_S10.xlsx): Functional enrichment of the genes with only differentially spliced or only splicing conserved events.', True),
    ('Table S11 (Table_S11.xlsx): Functional enrichment.', 'Table S11 (Table_S11.xlsx): Differential splicing output of all comparisons (single dataset pairs).', True),
    # legends
    ('Figure S3 - Human-mouse classification of the alternative splicing events by their number of junctions',
     'Figure S2 - Human-mouse classification of the alternative splicing events by their number of junctions'),
    ('Figure S4 - Splicing differences of the classified events in every comparison. For each immune cell type, the max(|ΔPSI|) of (A) the differentially spliced and (B) the splicing conserved events (n, number of events)',
     'Figure S4 - Splicing differences of the differentially spliced events in every comparison. For each immune cell type, the max(|ΔPSI|) of the differentially spliced events (n, number of events)', True),
    ('Dotted line, ΔPSI = 0.1; numbers above the boxes, mean max(|ΔPSI|).', 'Dotted line, ΔPSI = 0.1.', True),
    ('Figure S5 - The orthologous skipped exon 5 event in PUF60', 'Figure S6 - The orthologous skipped exon 5 event in PUF60'),
    ('Figure S10 - The amplitude of human-mouse splicing differences is larger than that of within-species differences (Supplementary Note 1).',
     'Figure S7 - The amplitude of human-mouse splicing differences is larger than that of within-species differences (Supplementary Note 2).'),
]
DELETE = ['Effect of definition of exon orthology on differential splicing events.',
          'Figure S2 - Classification of human-mouse orthologous alternative splicing events, all events.',
          'Figure S6 - Alternative first exons that are differentially spliced in one immune cell type',
          'Figure S6 - Co-occurrence of the human-mouse classes',
          'Figure S8 - The orthologous skipped exon event in UCKL1',
          'Figure S9 - Classification of the orthologous alternative splicing events in single dataset pairs.']


def para(doc, start):
    hits = [p for p in doc.paragraphs() if doc.text(p).startswith(start)]
    assert len(hits) == 1, (start, len(hits))
    return hits[0]


def fmt2(v):
    return f'{v:.2f}'


def control_table(doc):
    """Table S12 in Note 3: values of HN11/tables/Table_S12.xlsx (same row order)"""
    new = pd.read_excel(E + 'HN11/tables/Table_S12.xlsx', header=2)
    tbl = next(t for t in doc.root.iter(T.q('tbl')) if 'Pearson r' in ''.join(doc.text(p) for p in t.iter(T.q('p'))))
    rows = [tr for tr in tbl.iter(T.q('tr'))
            if (lambda c: c and c[0] in set(new['Dataset']))([doc.text(p) for tc in tr.iter(T.q('tc')) for p in tc.iter(T.q('p'))][:1])]
    assert len(rows) == len(new), (len(rows), len(new))
    changes = []
    for tr, (_, r) in zip(rows, new.iterrows()):
        cells = [[p for p in tc.iter(T.q('p'))] for tc in tr.iter(T.q('tc'))]
        texts = [' '.join(doc.text(p) for p in c).strip() for c in cells]
        assert texts[0] == r['Dataset'] and texts[4] == r['Cell type'], (texts, r.tolist())
        vals = [f"{int(r['Comparable events']):,}", f"{r['DS in the control (%)']:g}",
                fmt2(r['Median max(|ΔPSI|), control']), fmt2(r['Median max(|ΔPSI|), human-mouse pairs']),
                fmt2(r['Pearson r, control']), fmt2(r['Pearson r, human-mouse pairs'])]
        full = [None, None, r['Median max(|ΔPSI|), control'], r['Median max(|ΔPSI|), human-mouse pairs'],
                r['Pearson r, control'], r['Pearson r, human-mouse pairs']]
        for c, old, v, f in zip(cells[7:13], texts[7:13], vals, full):
            # 2-decimal cells: the table values are rounded to 3 decimals, so a change within the rounding is not one
            if old == v or (f is not None and abs(f - float(old)) <= 0.005 + 1e-9):
                continue
            if True:
                p = next(p for p in c if doc.text(p).strip() == old)
                doc.replace_at(p, doc.text(p).index(old), old, v)
                changes.append((texts[0], texts[4], old, v))
    return changes


def main():
    doc = T.Doc(IN, 'Hadas Ner-gaon')
    x = etree.tostring(doc.root, encoding='unicode')
    doc.root = etree.fromstring(A.accept_document(x).encode())
    # Note 1: new, before the HN9 Note 1 heading; its text was the last paragraph of HN9 Note 1
    head = para(doc, 'Supplementary Note 1 – Within-species')
    body = para(doc, 'In order to estimate if splicing differences')
    h1 = T.insert_paragraph_before(doc, head, head, NOTE1_HEAD)
    T.insert_paragraph_after(doc, h1, body, NOTE1)
    # legends: new S3 after S2 (HN9 S3), new S5 before PUF60 (S6)
    s2 = para(doc, 'Figure S3 - Human-mouse classification of the alternative splicing events by their number')
    T.insert_paragraph_after(doc, s2, s2, S3)
    puf = para(doc, 'Figure S5 - The orthologous skipped exon 5 event in PUF60')
    T.insert_paragraph_before(doc, puf, puf, S5)
    for start in DELETE:
        T.delete_paragraph(doc, para(doc, start))
    for e in TEXT:
        doc.replace(e[0], e[1], span=len(e) > 2 and e[2])
    ch = control_table(doc)
    for c in ch:
        print('Table S12', c)
    doc.save(OUT)
    print(len(doc.log) + len(ch), 'text edits; wrote', OUT)


if __name__ == '__main__':
    main()
