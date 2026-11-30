#!/usr/bin/env python3
"""
Supplementary Material, HN7: the PI's edited version (Supplementary_Material_TS2.docx: tracked changes and 5 comments,
2026-11-29) with her changes accepted, and the changes for the rerun with H3 = GSE107011 and splicing conserved =
equivalence test (2026-11-30) as tracked changes (author Hadas Ner-Gaon), with a reply to every comment.
  - Supplementary Note 1 (within-species differences; the PI renumbered the notes) is moved before Note 2;
    the PI's notes to the author ("Below, if a range is given...", "Figure 8 - In each subplot...", "Insert edited
    Supp Table 12 here") are carried out and deleted.
  - Note 1 cites Figure S4 (max|dPSI| of the DS and SC events in every comparison; user, 2026-11-30).
  - Table S12 (the PI's layout: groups as columns, medians) is a table in Note 2 (her inserted table was all tracked
    deletions, so it is rebuilt); Figure S7 (former S8) is redrawn per cell type with medians.
  - Supplementary figures: S6 (RPL22L1), S10 (PTPRC), S11 (CD47) removed; S7-S9 -> S6-S8, S12-S13 -> S9-S10.
  - Supplementary tables: title only (PI: "Tables have no legend, just a header with one short sentence").
  - Single line spacing (document default).
Numbers: events/id50_6ds_anova and revision/*.tsv of the rerun (2026-11-30).
Usage: python3 sm_docx_116.py   (system python3: needs defusedxml for the docx skill's comment.py)
Output: ensembl116/revision_6ds/HN7/supplementary/Supplementary_Material_HN7.docx
"""
import os
import re
import shutil
import subprocess
import tempfile
import zipfile

import openpyxl

import hn7_docx_116 as H
from accept_tracked_116 import accept_document

SRC = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/supplementary/Supplementary_Material_TS2.docx'
OUT = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN7/supplementary/' \
      'Supplementary_Material_HN7.docx'
S12 = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN7/supplementary/Table_S12.xlsx'

NOTE1 = [   # (template paragraph index in the accepted TS2, text)
    (18, 'Supplementary Note 1 – Within-species differences and robustness of the human-mouse classification'),
    (19, 'In order to estimate if splicing differences between datasets of the same species are smaller than between '
         'species, differential splicing analysis was performed in each immune cell type between each pair of human '
         'datasets (3 pairs), each pair of mouse datasets (3 pairs), and each human-mouse dataset pair (9 pairs) '
         '(Methods 2.6; Figure S1C, Figure S9, Table S8).'),
    (21, 'The results of the comparisons were compared in terms of percentage of differential splicing events. In the '
         'human-human comparisons of the five immune cell types, 22-45% of the comparable alternative splicing events '
         'were differentially spliced, and in the mouse-mouse comparisons, 5-39% (Table 1, Figures S9A, B). '
         'Human-mouse dataset pairs differed more (35-59% differentially spliced; Figure S9C). The differences between '
         'datasets of the same species reflect experimental variables, such as the cell extraction and sorting '
         'protocols and the sequencing technology, and the genetic background of the donors.'),
    (22, 'Within species, splicing conservation (LeafCutter P > 0.1 and max(|ΔPSI|) ≤ 0.05) could be demonstrated for '
         'only 16-29% (human) and 14-45% (mouse) of the comparable events. Between species, 9-18% of the comparable '
         'events displayed conserved splicing.'),
    (23, 'As significance depends on the number of replicates, we also looked at the magnitude of the differences, '
         'which is independent of the number of replicates. Among the 2,272-2,721 events per cell type that were '
         'comparable in all 15 comparisons, the max(|ΔPSI|) of an event was larger between species than within species '
         '(Figure S10A), and junction PSI values were less correlated between human and mouse (Pearson r = 0.80-0.93) '
         'than between datasets of the same species (r = 0.89-0.99; Figures S10B, C, Table S6).'),
    (23, 'The differentially spliced and the splicing conserved events also differ in the amplitude of their '
         'differences in each single comparison (Figure S4). In each human-mouse dataset pair, the mean max(|ΔPSI|) of '
         'the differentially spliced events of a cell type was 0.30-0.40, and 95-100% of them had max(|ΔPSI|) ≥ 0.1; '
         'in the human-human and mouse-mouse pairs, 0.05-0.12, and 13-49% of them had max(|ΔPSI|) ≥ 0.1. The splicing '
         'conserved events differed little in every comparison, within and between species (mean max(|ΔPSI|) '
         '0.007-0.013, none with max(|ΔPSI|) ≥ 0.1).'),
    (24, 'Splits of the datasets that mix the species'),
    (25, 'To support our definition of human-mouse differential splicing events, we checked whether the splicing '
         'differences between the three human datasets and the three mouse datasets are larger than in all nine other '
         'separations of the six datasets into two groups of three. In these nine splits, 0-15 events per cell type '
         'and split were differentially spliced, compared with 118-157 in the human-mouse split (Table S6). Counting '
         'each event separately in each immune cell type in which it was classified, 62% of the differentially spliced '
         'human-mouse events were also differentially spliced in at least one within-species dataset pair, albeit with '
         'a smaller ΔPSI (Figure S4).'),
    (26, 'Effect of definition of exon orthology on differential splicing events. Because a 50% identity threshold may '
         'be permissive, particularly for short aligned sequences, the whole analysis was repeated with orthologous '
         'exons defined by at least 70% or 80% identity, and by 50% identity with reciprocal best matches only (Table '
         'S1). With these definitions, 332, 278 and 386 events were differentially spliced in at least one immune cell '
         'type (compared with 380 at 50% identity), and 102-139, 83-119 and 120-158 events in each cell type, compared '
         'with 118-157 (Table S6).'),
]

EDIT = {   # accepted TS2 paragraph index -> new text (tracked)
    3: 'To estimate the contribution of differences in sex, age or tissue of origin to the splicing changes between the '
       'human and mouse samples, we compared between samples of the same dataset (species, laboratory and protocol) '
       'and cell type that differ in a single factor (sex, age or tissue; Table S12). Reads were processed as for the '
       'mouse datasets of the main analysis (Methods 2.3), and junction counts were added for the same alternative '
       'splicing events.',
    4: 'In each comparison, only the comparable events that were also comparable in all nine human-mouse pairs were '
       'tested (1,963-2,720 events per comparison; Figure S1C). Of these events, only 0-0.2% were differentially '
       'spliced between male and female, 0-1.1% between young and old, and 0-5.4% between tissues (Figure S7A, Table '
       'S12). As those comparisons had fewer replicates than some of the dataset comparisons, we also compared effect '
       'sizes, which do not depend on the number of replicates: the median max(|ΔPSI|) was 0.015-0.044 in the controls '
       'and 0.085-0.107 between human and mouse (median over the nine human-mouse dataset pairs), and PSI correlations '
       'were 0.98-0.995 and 0.86-0.91, respectively (Figures S7B, C). Thus, sex, age and tissue of origin cannot account '
       'for the human-mouse splicing differences; they caused even smaller differences than those between datasets of '
       'the same species (median max(|ΔPSI|) 0.051-0.095).',
    6: 'Samples of the same species, dataset and cell type that differ only in sex, age or tissue of origin display '
       'far fewer and smaller splicing differences than species, and even smaller differences than those between '
       'datasets of the same species (Figure S7, Table S12).',
    9: 'Figure S7 - Sex, age and tissue of origin have a small effect on splicing. For each immune cell type, the '
       'human-human, mouse-mouse and human-mouse dataset pairs (HH, MM, HM), and then the sex, age and tissue control '
       'comparisons of that cell type (H, human; M, mouse, hatched). A. Percentage of differentially spliced events: for '
       'the control comparisons, out of the events comparable in the control comparison and in all nine human-mouse '
       'pairs of the cell type (the value above the bar); for the human-human, mouse-mouse and human-mouse dataset '
       'pairs, out of all events comparable in each pair. B. Median max(|ΔPSI|) of the comparable events. C. Pearson '
       'correlation coefficient of junction PSI for all junctions in the comparable events. Dataset pairs: median over '
       'the pairs. T4 – CD4 T cells; T8 - CD8 T cells; B – B cells; NK – Natural killer cells; Mo – monocytes.',
    14: 'Supplementary References',
    31: 'Reads of GSE107011 (H3) and of all the mouse immune cell datasets were trimmed with cutadapt v2.6, with the '
        'same command for all samples. The reads of the other human datasets (H1, H2) and of the fibroblasts were '
        'aligned without trimming.',
    39: 'Table S1 (Table_S1.xlsx): Human-mouse exon orthology (Ensembl 116).',
    40: 'Table S2 (Table_S2.xlsx): Samples.',
    41: 'Table S3 (Table_S3.xlsx): Datasets of this study and candidate datasets.',
    42: 'Table S4 (Table_S4.xlsx): Datasets summary.',
    43: 'Table S5 (Table_S5.xlsx): Compared samples.',
    44: 'Table S6 (Table_S6.xlsx): Sensitivity analyses.',
    45: 'Table S7 (Table_S7.xlsx): Orthologous junctions.',
    46: 'Table S8 (Table_S8.xlsx): Single dataset pairs.',
    47: 'Table S9 (Table_S9.xlsx): Human-mouse classification of the alternative splicing events.',
    48: 'Table S10 (Table_S10.xlsx): Classification of each orthologous alternative splicing event.',
    49: 'Table S11 (Table_S11.xlsx): Functional enrichment.',
    50: 'Table S12 (Table_S12.xlsx, and in Supplementary Note 2): Sex, age and tissue control comparisons.',
    53: 'Figure S2 - Classification of human-mouse orthologous alternative splicing events, all events. A-C. As in '
        'Figure S9, but as percentages of all 6,344 orthologous alternative splicing events, including those that are '
        'not comparable in the comparison (fewer than the minimal number of samples with at least 20 JSRs in a group; '
        'Figure S1C). D. Percentage of the comparable events that are differentially spliced, splicing conserved or '
        'inconclusive between human and mouse (Figure 1C). E, F. As in Figures 2C and 3C. G. Heatmap of the events '
        'that are differentially spliced (green) or splicing conserved (blue) in exactly two immune cell types '
        '(differentially spliced events in three or more and splicing conserved events in all five immune cell types '
        'are shown in Figures 2D and 3D), and their status in fibroblasts (Fb).',
    58: 'Figure S6 - Co-occurrence of the human-mouse classes of an event in the five immune cell types. Rows: the '
        'differentially spliced (DS) and splicing conserved (SC) events of each immune cell type; columns: the DS, SC, '
        'inconclusive (Inc) and not comparable (NC) events of each immune cell type. Each value is the number of events '
        'with the row class in the row cell type and the column class in the column cell type; the diagonal of the DS '
        'and SC blocks is the number of events with that class in that cell type. Two events, alternative first exons '
        'in ARHGAP45 and ATF7IP, are DS in one cell type and SC in another. T4, CD4 T cells; T8, CD8 T cells; B, B '
        'cells; NK, NK cells; Mo, monocytes.',
    59: 'Figure S8 - The orthologous skipped exon event in UCKL1 displays differential splicing between human and mouse '
        'CD8 T cells, and is not differentially spliced between human and mouse fibroblasts. A. The schematics of the '
        'orthologous skipped exon event. Exons are represented by rectangles, splicing junctions by arcs. B. As in '
        'Figure S5B. Colors are as in A.',
    62: 'Figure S9 - Classification of the orthologous alternative splicing events in single dataset pairs. Stacked '
        'bars display the percentages of comparable orthologous alternative splicing events which are differentially '
        'spliced, splicing conserved or inconclusive in the (A) human-human (three dataset pairs), (B) mouse-mouse '
        '(three dataset pairs) and (C) human-mouse (nine dataset pairs) comparisons, in which each dataset pair is '
        'tested separately (Figure S1C), and between human and mouse fibroblasts (Fb, a single dataset pair). Each '
        'percentage is the mean over the dataset pairs (the number of events in the bar segments); the values of each '
        'pair are in Table S8 (Supplementary Note 1). T4, T8 – CD4 and CD8 T cells; B – B cells; NK – NK cells; Mo – '
        'monocytes.',
    63: 'Figure S10 - The amplitude of human-mouse splicing differences is larger than that of within-species '
        'differences (Supplementary Note 1). A. Cumulative distribution of the max(|ΔPSI|) of the events comparable in '
        'all 15 comparisons of each immune cell type (n, above each panel); each line is one dataset pair. Dotted line, '
        'ΔPSI = 0.1. B. Pearson correlation coefficient between the PSI values of all junctions of the same events as '
        'in A in the two datasets of each pair; each dot is one dataset pair. C. Density of the PSI of the junctions of '
        'the comparable events in NK cells for one human-human (H1 vs H2), mouse-mouse (M2 vs M3) and human-mouse (H2 '
        'vs M1) comparison, in hexagonal bins (color bar, number of junctions per bin); line, identity; r, Pearson '
        'correlation coefficient. Colors of the dataset pairs as in the legend: blue, human-human; orange, human-mouse; '
        'green, mouse-mouse.',
}
DELETE = {8, 10, 13, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 57, 60, 61}   # Note 1 (moved), PI notes, dropped figures

REPLIES = {   # PI comment id -> reply
    1: 'Fixed: the file is rebuilt from your version, with your changes accepted (my changes are tracked), in Times New '
       'Roman 12 with single spacing.',
    15: 'Done: Table S12 is now in this note, with your columns: the two groups as columns, medians instead of means '
        '(for the human-mouse pairs, the median over the nine pairs), and the ENCODE footnote. Table_S12.xlsx has the '
        'same columns.',
    1101: 'Yes. After trimming, 97.7-98.8% of the read pairs of GSE107011 (H3) and 87.2-99.99% of the reads or read '
          'pairs of the mouse datasets were kept; the lowest (87-90%) are the two low-input SMARTer datasets, GSE307667 '
          '(M2 B cells) and GSE254202 (M2 monocytes). H1, H2 and the fibroblasts were not trimmed, by us or, as far as '
          'we can tell, by the depositors: all their reads have one length (50, 100 and 125 nucleotides). Corrected '
          'the sentence.',
    1114: 'Done: each table has only its title in this list; the details are in the header of each Excel file.',
    1129: 'Figures S9 and S10 (former S12 and S13) are now in the supplementary figure file, and the Figure S7 (former '
          'S8) legend is in Supplementary Note 2. With the new H3 dataset (GSE107011), RPL22L1, PTPRC and CD47 are no '
          'longer differentially spliced (not comparable or inconclusive), so former Figures S6, S10 and S11 were '
          'removed and the others renumbered (S7-S9 to S6-S8, S12-S13 to S9-S10). All legends are updated.',
}


def cell(text, w, bold=False):
    rpr = '<w:rPr>' + ('<w:b/>' if bold else '') + '<w:sz w:val="20"/><w:szCs w:val="20"/></w:rPr>'
    return (f'<w:tc><w:tcPr><w:tcW w:w="{w}" w:type="dxa"/></w:tcPr><w:p><w:pPr><w:spacing w:before="0" w:after="0" '
            f'w:line="240" w:lineRule="auto"/><w:rPr><w:ins w:id="{H.nid()}" w:author="{H.AUTHOR}" w:date="{H.DATE}"/>'
            f'</w:rPr></w:pPr>{H.run_xml(str(text), rpr, "ins")}</w:p></w:tc>')


def table_s12():
    """Table S12 from Table_S12.xlsx (the published short table), as a tracked inserted Word table."""
    ws = openpyxl.load_workbook(S12, read_only=True).active
    rows = [r for r in ws.iter_rows(values_only=True)][2:]
    header, body = list(rows[0]), [list(r) for r in rows[1:] if any(v is not None for v in r)]
    keep = ['Dataset', 'Species', 'Group 1', 'Group 2', 'Cell type', 'Replicates, group 1', 'Replicates, group 2',
            'Comparable events', 'DS in the control (%)', 'Median max(|ΔPSI|), control',
            'Median max(|ΔPSI|), human-mouse pairs', 'Pearson r, control', 'Pearson r, human-mouse pairs']
    idx = [header.index(k) for k in keep]
    labels = ['Dataset', 'Species', 'Group 1', 'Group 2', 'Cell type', 'Rep. 1', 'Rep. 2', 'Comparable events',
              'DS (%)', 'Median max(|ΔPSI|), control', 'Median max(|ΔPSI|), human-mouse', 'Pearson r, control',
              'Pearson r, human-mouse']
    widths = [1150, 750, 1050, 1050, 900, 520, 520, 820, 560, 800, 800, 700, 700]

    def fmt(v):
        if isinstance(v, float):
            return f'{v:g}'
        return f'{v:,}' if isinstance(v, int) and v >= 1000 else str(v)
    trpr = f'<w:trPr><w:ins w:id="{H.nid()}" w:author="{H.AUTHOR}" w:date="{H.DATE}"/></w:trPr>'
    xml = ('<w:tbl><w:tblPr><w:tblStyle w:val="TableGrid"/><w:tblW w:w="0" w:type="auto"/>'
           '<w:tblBorders><w:top w:val="single" w:sz="4" w:space="0" w:color="auto"/><w:left w:val="single" w:sz="4" '
           'w:space="0" w:color="auto"/><w:bottom w:val="single" w:sz="4" w:space="0" w:color="auto"/><w:right '
           'w:val="single" w:sz="4" w:space="0" w:color="auto"/><w:insideH w:val="single" w:sz="4" w:space="0" '
           'w:color="auto"/><w:insideV w:val="single" w:sz="4" w:space="0" w:color="auto"/></w:tblBorders>'
           '<w:tblLayout w:type="fixed"/></w:tblPr><w:tblGrid>' + ''.join(f'<w:gridCol w:w="{w}"/>' for w in widths) + '</w:tblGrid>')
    xml += '<w:tr>' + trpr + ''.join(cell(l, w, True) for l, w in zip(labels, widths)) + '</w:tr>'
    for r in body:
        trpr = f'<w:trPr><w:ins w:id="{H.nid()}" w:author="{H.AUTHOR}" w:date="{H.DATE}"/></w:trPr>'
        xml += '<w:tr>' + trpr + ''.join(cell(fmt(r[i]), w) for i, w in zip(idx, widths)) + '</w:tr>'
    return xml + '</w:tbl>'


def main():
    work = tempfile.mkdtemp()
    with zipfile.ZipFile(SRC) as z:
        z.extractall(work)
    path = os.path.join(work, 'word', 'document.xml')
    xml = open(path, encoding='utf-8').read()
    xml = re.sub(r'<w:tbl>.*?</w:tbl>', '', xml, flags=re.S)   # the PI's table: every cell a tracked deletion
    xml = accept_document(xml)
    paras = list(re.finditer(r'<w:p\b(?:(?!<w:p\b).)*?</w:p>', xml, re.S))
    texts = [H.text_of(m.group(0)) for m in paras]
    assert texts[18].startswith('Supplementary Note 1') and texts[2].startswith('Supplementary Note 2'), texts[2]
    assert texts[10].startswith('Insert edited Supp Table 12') and texts[57].startswith('Figure S6 '), texts[57]
    out, last = [], 0
    for i, m in enumerate(paras):
        out.append(xml[last:m.start()])
        last = m.end()
        p = m.group(0)
        if i == 2:   # Note 1 moved before Note 2
            for k, text in NOTE1:
                out.append(H.inserted(paras[k].group(0), text))
        if i in DELETE:
            out.append(H.deleted(p))
            if i == 10:   # the PI's table, rebuilt as Table S12 (published short table, her columns)
                out.append(H.inserted(paras[9].group(0), 'Table S12 - Sex, age and tissue control comparisons.'))
                out.append(table_s12())
            continue
        if i in EDIT:
            out.append(H.redline(p, EDIT[i]))
        else:
            out.append(p)
    out.append(xml[last:])
    xml = ''.join(out)
    open(path, 'w', encoding='utf-8').write(xml)
    # single line spacing (document default)
    sp = os.path.join(work, 'word', 'styles.xml')
    st = open(sp, encoding='utf-8').read()
    st = st.replace('<w:spacing w:after="200" w:line="276" w:lineRule="auto"/>',
                    '<w:spacing w:after="200" w:line="240" w:lineRule="auto"/>')
    open(sp, 'w', encoding='utf-8').write(st)
    for pid, text in REPLIES.items():
        cid, _, _ = H.add_comment(work, text, author=H.AUTHOR, initials=H.INITIALS, parent_id=pid)
        xml = open(path, encoding='utf-8').read()
        s, e = f'<w:commentRangeStart w:id="{pid}"/>', f'<w:commentRangeEnd w:id="{pid}"/>'
        assert xml.count(s) == 1 and xml.count(e) == 1, pid
        xml = xml.replace(s, s + f'<w:commentRangeStart w:id="{cid}"/>').replace(e, e + f'<w:commentRangeEnd w:id="{cid}"/>')
        ref = re.search(r'<w:r(?: [^>]*)?>(?:(?!</w:r>).)*?<w:commentReference w:id="%d"/></w:r>' % pid, xml, re.S)
        rr = f'<w:r><w:rPr><w:rStyle w:val="CommentReference"/></w:rPr><w:commentReference w:id="{cid}"/></w:r>'
        xml = xml[:ref.end()] + rr + xml[ref.end():]
        open(path, 'w', encoding='utf-8').write(xml)
    if os.path.exists(OUT):
        os.remove(OUT)
    subprocess.run(['zip', '-XrDqy', OUT, '.'], cwd=work, check=True)
    shutil.rmtree(work)
    print('wrote', OUT)


if __name__ == '__main__':
    main()
