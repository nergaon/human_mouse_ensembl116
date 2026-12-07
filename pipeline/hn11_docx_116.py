#!/usr/bin/env python3
"""
HN11 manuscript (user, 2026-12-07): the numbers updated after the human-side boundary correction, and the table and
figure numbers set to the order of first citation, as tracked changes (author Hadas Ner-gaon, as in the document) in
the PI-revised Human_Mouse_Splicing_revised_clean_HN11.docx. Existing tracked changes and comments are kept.
Numbers: HN11/numbers_old_new.tsv (hn11_numbers_116.py). Table numbers: table_numbers_116.OLD2NEW; figures:
hn11_figures_116.SOURCES.
Output: revision_6ds/HN11/Human_Mouse_Splicing_revised_HN11_tracked.docx
Run with a python that has lxml (Anaconda3-2025.06).
"""
import re

import tracked_docx_116 as T

D = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN11/'
IN = D + 'Human_Mouse_Splicing_revised_clean_HN11.docx'
OUT = D + 'Human_Mouse_Splicing_revised_HN11_tracked.docx'

HUMAN_SIDE = (' The human side was checked in the same way: in the 43,892 ambiguous pairs whose human boundary had another '
              'annotated human splice site of the same type within 30 nucleotides, each of these human sites was '
              'projected onto the mouse genome. The paired human boundary was the one projected within two nucleotides '
              'of the mouse partner in 41,221 pairs, another human site was in 974 pairs, and none was in 1,697 pairs. '
              'The human boundary was replaced if the other human site is a splice site of the Ensembl canonical '
              'transcript, the paired one is not, and the other site was not already the partner of another mouse '
              'boundary (n=410; Table S1, sheet human_side_liftover).')

# (old, new[, span]) in the visible text; each old must occur exactly once
TEXT = [
    # Abstract
    ('Of the 2,435-2,820 orthologous alternative splicing events that were comparable in each immune cell type, 118-157 were',
     'Of the 2,446-2,839 orthologous alternative splicing events that were comparable in each immune cell type, 117-155 were'),
    # Introduction
    ('There are 6,344 orthologous alternative splicing events in which', 'There are 6,368 orthologous alternative splicing events in which'),
    ('Out of the 2,435-2,820 events that could be tested in each cell type, the use ratio differed between species in 118-157,',
     'Out of the 2,446-2,839 events that were comparable in each cell type, the use ratio differed between species in 117-155,'),
    # Methods 2.1 / 2.2
    ('connects two orthologous exons (see 2.3)', 'connects two orthologous exons (see 2.5)'),
    ('In the remaining 591 pairs, the partner was kept.', 'In the remaining 591 pairs, the partner was kept.' + HUMAN_SIDE, True),
    ('unsupported boundary pair were excluded (see 2.4)', 'unsupported boundary pair were excluded (see 2.5)'),
    # Methods 2.3: references of the control datasets (user, 2026-12-07)
    ('Samples for sex, age and tissue effect size estimation have also been searched [refs].ref',
     'Samples for sex, age and tissue effect size estimation have also been searched; the control comparisons use '
     'GSE107011 (46), GSE143213 (65), GSE133383 (55), ENCODE (56), GSE184496 (66), GSE233347 (67), GSE116177 (45) and '
     'PRJNA797236 (68).', True),
    # Methods 2.4
    ('more than 83% of the reads were aligned (Tables S2, S4)', 'more than 83% of the reads were aligned (Tables S3, S4)'),
    # Methods 2.5
    ('with a flagged junction (n = 19) or with an unsupported boundary pair (see 2.1; n = 37) were excluded from the analyses (54 of 6,398 events',
     'with a flagged junction (n = 14) or with an unsupported boundary pair (see 2.2; n = 37) were excluded from the analyses (49 of 6,417 events'),
    # Methods 2.7
    ('with a background of the 2,436 genes', 'with a background of the 2,447 genes'),
    # Results 3.1
    ('of the 19,405 boundaries in exons', 'of the 19,492 boundaries in exons'),
    ('(Figure 1BC, Tables S4, S2)', '(Figure 1BC, Tables S4, S3)'),
    ('There are 291,487 orthologous junctions', 'There are 291,644 orthologous junctions'),
    ('From those junctions, 107,885 (37%)', 'From those junctions, 108,065 (37%)'),
    ('However, 18,547 junctions (17%) form 6,344 alternative splicing events for which more than one transcript is expressed in human and mouse immune cells (Table S7). Those 6,344 alternative splicing events are mapped to 3,952 genes and include 3,187 skipped exons, 1,184 alternative 3\' splice sites, 606 alternative 5\' splice sites, 249 alternative first exons, 106 alternative last exons, and 1,012 complex events that do not fall into one of the above categories (Table S7). In 4,233 of the 4,977 skipped',
     'However, 18,629 junctions (17%) form 6,368 alternative splicing events for which more than one transcript is expressed in human and mouse immune cells (Table S6). Those 6,368 alternative splicing events are mapped to 3,966 genes and include 3,204 skipped exons, 1,187 alternative 3\' splice sites, 607 alternative 5\' splice sites, 248 alternative first exons, 106 alternative last exons, and 1,016 complex events that do not fall into one of the above categories (Table S6). In 4,259 of the 4,998 skipped'),
    ('There are 3,844 alternative splicing events, in 2,436 genes, that are comparable',
     'There are 3,865 alternative splicing events, in 2,447 genes, that are comparable'),
    ('of the events in each cell type, Figure S3).', 'of the events in each cell type, Figure S2).'),
    # Results 3.2
    ('Out of the 2,435-2,820 events that were comparable in each cell type, 118-157 were differentially spliced in each cell type (Figure 2A, Figure S2, Table 1, Tables S9, S10)',
     'Out of the 2,446-2,839 events that were comparable in each cell type, 117-155 were differentially spliced in each cell type (Figure 2A, Figure S3, Table 1, Tables S7, S8)'),
    ('at most 15 events per cell type were differentially spliced', 'at most 16 events per cell type were differentially spliced'),
    ('58-94 of the 1,608-1,858 comparable events in each cell type were differentially spliced, suggesting that differential splicing is not due to errors in splice site correspondence (Table S6)',
     '58-93 of the 1,616-1,871 comparable events in each cell type were differentially spliced, suggesting that differential splicing is not due to errors in splice site correspondence (Table S9)'),
    ('Most (81%) of the differentially spliced events', 'Most (80%) of the differentially spliced events'),
    ('(mean 0.25-0.29 vs 0.08-0.10, Figure S4, Table S10)', '(mean 0.25-0.29 vs 0.08-0.10, Figure S4, Table S8)'),
    ('171 (45%) are differentially spliced in more than one immune cell type, and 14 in all five (Figure 2C, Table S10)',
     '170 (45%) are differentially spliced in more than one immune cell type, and 14 in all five (Figure 2C, Table S8)'),
    ('The 209 events that are differentially spliced in only one cell type', 'The 210 events that are differentially spliced in only one cell type'),
    ('and only two were splicing conserved in another cell type (Table S6)',
     'and only one (in ARHGAP45) was splicing conserved in another cell type (Table S9)'),
    ('alternative 3\' splice site of SRRT exon 10 (Figures 2E, F)', 'alternative 3\' splice site of SRRT exon 10 (Figures 2F, G)'),
    ('are not enriched for any gene set (Table S11)', 'are not enriched for any gene set (Table S10)'),
    # Results 3.3
    ('There are 220-267 alternative splicing events whose splicing ratio was conserved between human and mouse in each cell type (Figure 3A, Figure S2, Table 1, Tables S9, S10), representing 435 unique events in 388 genes. Notably, 93% of',
     'There are 220-267 alternative splicing events whose splicing ratio was conserved between human and mouse in each cell type (Figure 3A, Figure S3, Table 1, Tables S7, S8), representing 436 unique events in 388 genes. Notably, 92% of'),
    ('equivalence bound (Figure S4, Table S10)', 'equivalence bound (Figure S4, Table S8)'),
    ('Out of the 435 alternative splicing events that are splicing conserved between human and mouse in at least one cell type (Table S10)',
     'Out of the 436 alternative splicing events that are splicing conserved between human and mouse in at least one cell type (Table S8)'),
    ('rRNA processing, RNA metabolism and energy metabolism (41 Reactome terms', 'rRNA processing, RNA metabolism, energy metabolism and proteasome-mediated protein degradation (67 Reactome terms', True),
    ('oxidative phosphorylation and MYC targets; FDR ≤ 0.1; Table S11)', 'oxidative phosphorylation and MYC targets; FDR ≤ 0.1; Table S10)'),
    ('splicing conserved in another (Figure S6)', 'splicing conserved in another (Figure S5)'),
    # Results 3.4
    ('sequenced in the same study (Methods 2.2) (47). Out of the 6,344 orthologous alternative splicing events, 5,248 (83%) were comparable between human and mouse fibroblasts; 1,219 (23%) of them were differentially spliced, 1,446 (28%) were splicing conserved and 2,583 (49%)',
     'sequenced in the same study (Methods 2.3) (47). Out of the 6,368 orthologous alternative splicing events, 5,268 (83%) were comparable between human and mouse fibroblasts; 1,221 (23%) of them were differentially spliced, 1,457 (28%) were splicing conserved and 2,590 (49%)'),
    ('Out of the 99-138 events that were differentially spliced in each immune cell type and comparable in fibroblasts, 58-71% are differentially spliced also in fibroblasts, 5-10% are splicing conserved, and 22-32% are inconclusive',
     'Out of the 100-137 events that were differentially spliced in each immune cell type and comparable in fibroblasts, 57-70% are differentially spliced also in fibroblasts, 5-10% are splicing conserved, and 22-33% are inconclusive'),
    ('Out of the 206-246 events that were splicing conserved in each immune cell type and comparable in fibroblasts, 29-32%',
     'Out of the 207-247 events that were splicing conserved in each immune cell type and comparable in fibroblasts, 30-32%'),
    ('out of the 319-412 events differentially spliced in fibroblasts', 'out of the 318-411 events differentially spliced in fibroblasts'),
    ('out of the 606-695 splicing conserved events in fibroblasts', 'out of the 612-703 splicing conserved events in fibroblasts'),
    ('(32 of the 34 events differentially spliced in four or five immune cell types', '(31 of the 33 events differentially spliced in four or five immune cell types'),
    ('not differentially spliced in any immune cell type; Table S10)', 'not differentially spliced in any immune cell type; Table S8)'),
    # Discussion
    ('not only between their immune systems, as previously shown for tissues [ref].',
     'not only between their immune systems, as previously shown for tissues (69, 70).'),
    ('We identified 6,344 orthologous alternative splicing events that are expressed in immune cells. In each cell type, 118-157 events',
     'We identified 6,368 orthologous alternative splicing events that are expressed in immune cells. In each cell type, 117-155 events'),
    ('Accordingly, 22-45% and 5-39% of the comparable events', 'Accordingly, 22-45% and 5-40% of the comparable events'),
    ('at most 6-15 differentially spliced events per cell type, compared with 118-157 for the human-mouse split, an estimated false discovery rate of less than 10% (Table S6)',
     'at most 6-16 differentially spliced events per cell type, compared with 117-155 for the human-mouse split, an estimated false discovery rate of less than 10% (Table S9)'),
    ('(55 of 429 vs 24 of 1,270 comparable classifications', '(55 of 434 vs 26 of 1,275 comparable classifications'),
    ('(9 of 155 vs 31 of 540, P = 1.0)', '(9 of 155 vs 31 of 536, P = 1.0)'),
    # NAGNAG = tandem acceptors 3 nt apart; 6-nt shifts are not NAGNAG (5 of 51 events have a middle AG) (user, 2026-12-07)
    ("AG dinucleotides that are separated by one or four nucleotide, like in SRRT, may serve as alternative 3' splice "
     "sites that are 3 or 6 nucleotides apart, respectively. Those cases are termed NAGNAG events",
     "AG dinucleotides that are separated by one nucleotide, like in SRRT, may serve as alternative 3' splice "
     "sites that are three nucleotides apart. Those cases are termed NAGNAG acceptors"),
    ('selection between NAGNAG acceptors differs between human and mouse..',
     'selection between NAGNAG acceptors differs between human and mouse.'),
    ('Splicing conservation between human and mouse could be demonstrated for 435 events in 388 genes.',
     'Splicing conservation between human and mouse could be demonstrated for 436 events in 388 genes.'),
    ('exon 5 skipping in PUF60 (Figure S5)', 'exon 5 skipping in PUF60 (Figure S6)'),
    ('only 6,344 alternative splicing events were covered', 'only 6,368 alternative splicing events were covered'),
    # SRSF7 example replaced by ADGRE5, a domain change (user, 2026-12-07; DOMAS + Pfam/UniProt; exon PSI by dataset)
    ("For example, SRSF7 carries four orthologous alternative splicing events – a skipped exon, an alternative 3' splice "
     "site and two complex events; one complex event is differentially spliced in all five immune cell types and in "
     "fibroblasts.",
     "For example, ADGRE5 (CD97), an adhesion receptor of leukocytes that binds CD55 (71), carries two comparable "
     "orthologous skipped exons. One is inconclusive in all five immune cell types, whereas the other, which encodes an "
     "entire EGF-like domain (EGF-like domain 4 in human and 3 in mouse), is differentially spliced in four immune cell "
     "types: it is included in 6-22% of the ADGRE5 transcripts in the human datasets and in 24-74% in the mouse "
     "datasets. The EGF-like domains determine the ligand binding of CD97: isoforms with fewer EGF-like domains bind "
     "CD55 with higher affinity (72), and only the largest human isoform, which includes EGF-like domain 4, binds "
     "chondroitin sulfate (73). The species difference in the use of this exon may therefore affect the ligand binding "
     "of CD97 on immune cells.", True),
    ('Of the 2,436 genes that contain one of the 3,844 comparable alternative splicing events, 926 genes carry',
     'Of the 2,447 genes that contain one of the 3,865 comparable alternative splicing events, 931 genes carry'),
    # Limitations
    ('or not given) (Table S2)', 'or not given) (Table S3)'),
    # Figure legends
    ('differs in every human-mouse dataset pair in which it could be tested (LeafCutter P ≤ 0.05)',
     'differs in every human-mouse dataset pair in which it is comparable (LeafCutter P ≤ 0.05)'),
    ('covering 365 of the 380 events. D. Heatmap of the 92 events', 'covering 366 of the 380 events. D. Heatmap of the 90 events'),
    ('(Fb, right column). E. The orthologous alternative 3\' splice site event of SRRT',
     '(Fb, right column). E. |ΔPSI| of the events in D (|mean human − mean mouse dataset PSI| of the junction with the largest '
     'human-mouse difference) in each immune cell type and in fibroblasts. F. The orthologous alternative 3\' splice site event of SRRT', True),
    ('F. Junction spanning reads (JSR) of the two junctions in each sample (top) and the same counts normalized to PSI (bottom), grouped by cell type and, within each cell type, by dataset (dashed lines). Colors are as in E.',
     'G. Junction spanning reads (JSR) of the two junctions in each sample (top) and the same counts normalized to PSI (bottom), grouped by cell type and, within each cell type, by dataset (dashed lines). Colors are as in F.'),
    ('covering 424 of the 435 events', 'covering 425 of the 436 events'),
    ('it differs between bars because each class and cell type contains a different number of events.',
     'it differs between bars because each class and cell type contains a different number of events. E. Status in '
     'fibroblasts of the events by the number of immune cell types in which they are differentially spliced (0: comparable '
     'in at least one immune cell type and not differentially spliced in any).', True),
]

# Table 1 cells: (row label, old values in column order CD4T, CD8T, B, NK, Mono, Unique, Fibroblasts)
TABLE1 = {
    'Human-Mouse': [
        (['2,435', '2,757', '2,598', '2,820', '2,671', '3,844', '5,248'], ['2,446', '2,770', '2,611', '2,839', '2,689', '3,865', '5,268']),
        (['119', '157', '151', '118', '151', '380', '1,219'], ['117', '155', '150', '118', '151', '380', '1,221']),
        (['220', '257', '228', '221', '267', '435', '1,446'], ['222', '257', '229', '220', '267', '436', '1,457']),
        (['2,096', '2,343', '2,219', '2,481', '2,253', '-', '2,583'], ['2,107', '2,358', '2,232', '2,501', '2,271', '-', '2,590']),
    ],
    'Human-Human': [
        (['3,473', '3,316', '3,320', '3,489', '3,204', '4,424'], ['3,490', '3,331', '3,334', '3,507', '3,224', '4,445']),
        (['1,067', '1,074', '1,091', '1,138', '958', '2,110'], ['1,075', '1,079', '1,098', '1,146', '966', '2,125']),
        (['812', '730', '732', '762', '747', '1,939'], ['816', '732', '733', '765', '750', '1,945']),
        (['1,594', '1,512', '1,497', '1,588', '1,499'], ['1,599', '1,520', '1,503', '1,597', '1,509']),
    ],
    'Mouse-Mouse': [
        (['4,373', '5,489', '5,128', '5,240', '5,301', '6,178'], ['4,391', '5,510', '5,151', '5,260', '5,323', '6,202']),
        (['912', '1,224', '1,044', '1,950', '901', '3,389'], ['917', '1,235', '1,052', '1,963', '909', '3,411']),
        (['1,171', '1,536', '1,660', '981', '1,798', '4,036'], ['1,174', '1,542', '1,666', '983', '1,800', '4,047']),
        (['2,290', '2,728', '2,424', '2,310', '2,602'], ['2,299', '2,733', '2,433', '2,315', '2,614']),
    ],
}


def table1(doc):
    tbl = next(t for t in doc.root.iter(T.q('tbl')) if 'Comparison category' in ''.join(
        doc.text(p) for p in t.iter(T.q('p'))))
    rows = list(tbl.iter(T.q('tr')))
    block, k = None, 0
    for tr in rows:
        cells = [' '.join(doc.text(p) for p in tc.iter(T.q('p'))).strip() for tc in tr.iter(T.q('tc'))]
        head = cells[0] if cells else ''
        for b in TABLE1:
            if head.startswith(b):
                block, k = b, 0
        if block is None or not head.endswith('events') or head.startswith(block):
            continue
        old, new = TABLE1[block][k]
        k += 1
        tcs = list(tr.iter(T.q('tc')))[1:]
        vals = [c for c in tcs if ' '.join(doc.text(p) for p in c.iter(T.q('p'))).strip()]
        assert [' '.join(doc.text(p) for p in c.iter(T.q('p'))).strip() for c in vals] == old, (block, head, old)
        for c, o, n in zip(vals, old, new):
            if o != n:
                p = next(p for p in c.iter(T.q('p')) if doc.text(p).strip() == o)
                doc.replace_at(p, doc.text(p).index(o), o, n)
                doc.log.append((o, n, f'Table 1 {block} {head}'))
    assert all(k == 4 for k in [k]), k


# new references (control datasets); they get their final numbers when the list is renumbered
NEW_REFS = [
    '(65) Kared H, Tan SW, Lau MC, Chevrier M, Tan C, How W, et al. Immunological history governs human stem cell memory '
    'CD4 heterogeneity via the Wnt signaling pathway. Nat Commun (2020) 11:821. doi: 10.1038/s41467-020-14442-6.',
    '(66) Mkhikian H, Hayama KL, Khachikyan K, Li C, Zhou RW, Pawling J, et al. Age-associated impairment of T cell '
    'immunity is linked to sex-dimorphic elevation of N-glycan branching. Nat Aging (2022) 2:231–242. '
    'doi: 10.1038/s43587-022-00187-y.',
    '(67) Mujal AM, Owyong M, Santosa EK, Sauter JC, Grassmann S, Pedde AM, et al. Splenic TNF-α signaling potentiates '
    'the innate-to-adaptive transition of antiviral NK cells. Immunity (2025) 58:585–600.e6. '
    'doi: 10.1016/j.immuni.2025.02.012.',
    '(68) Liu Z, Wang H, Li Z, Dress RJ, Zhu Y, Zhang S, et al. Dendritic cell type 3 arises from Ly6C+ monocyte-dendritic '
    'cell progenitors. Immunity (2023) 56:1761–1777.e6. doi: 10.1016/j.immuni.2023.07.001.',
    '(69) Barbosa-Morais NL, Irimia M, Pan Q, Xiong HY, Gueroussov S, Lee LJ, et al. The evolutionary landscape of '
    'alternative splicing in vertebrate species. Science (2012) 338:1587–1593. doi: 10.1126/science.1230612.',
    '(70) Merkin J, Russell C, Chen P, Burge CB. Evolutionary dynamics of gene and isoform regulation in mammalian '
    'tissues. Science (2012) 338:1593–1599. doi: 10.1126/science.1228186.',
    '(71) Hamann J, Vogel B, van Schijndel GM, van Lier RA. The seven-span transmembrane receptor CD97 has a cellular '
    'ligand (CD55, DAF). J Exp Med (1996) 184:1185–1189. doi: 10.1084/jem.184.3.1185.',
    '(72) Hamann J, Stortelers C, Kiss-Toth E, Vogel B, Eichler W, van Lier RA. Characterization of the CD55 (DAF)-binding '
    'site on the seven-span transmembrane receptor CD97. Eur J Immunol (1998) 28:1701–1707. '
    'doi: 10.1002/(SICI)1521-4141(199805)28:05<1701::AID-IMMU1701>3.0.CO;2-2.',
    '(73) Kwakkenbos MJ, Pouwels W, Matmati M, Stacey M, Lin HH, Gordon S, et al. Expression of the largest CD97 and EMR2 '
    'isoforms on leukocytes facilitates a specific interaction with chondroitin sulfate on B cells. J Leukoc Biol (2005) '
    '77:112–119. doi: 10.1189/jlb.0704402.',
]

# ---------------------------------------------------------------- references renumbered by first citation (user, 2026-12-07)
CITE = re.compile(r'\((\d+(?:\s*[-–,]\s*\d+)*)\)')
NOT_CITES = 'following criteria were included in the analysis'   # its (1) and (2) are list items
REF = re.compile(r'^\((\d+)\) ')


def _nums(inner):
    out = []
    for part in re.split(r'\s*,\s*', inner):
        a = [int(x) for x in re.split(r'\s*[-–]\s*', part)]
        out += list(range(a[0], a[-1] + 1))
    return out


def _fmt(nums):
    nums, groups = sorted(set(nums)), []
    for n in nums:
        if groups and n == groups[-1][-1] + 1:
            groups[-1].append(n)
        else:
            groups.append([n])
    parts = []
    for g in groups:
        parts += [f'{g[0]}-{g[-1]}'] if len(g) >= 3 else [str(x) for x in g]
    return '(' + ', '.join(parts) + ')'


def _body_and_refs(doc):
    ps = doc.paragraphs()
    i = next(i for i, p in enumerate(ps) if doc.text(p).strip() == 'References')
    refs = {}
    for p in ps[i + 1:]:
        m = REF.match(doc.text(p))
        if m:
            refs[int(m.group(1))] = p
    return [p for p in ps[:i] if NOT_CITES not in doc.text(p)], refs


def citation_map(doc):
    """old reference number -> new number, by order of first citation in the text (after the TEXT edits)"""
    body, refs = _body_and_refs(doc)
    n_refs = max(refs) + len(NEW_REFS)
    order = []
    for p in body:
        for m in CITE.finditer(doc.text(p)):
            nums = _nums(m.group(1))
            if max(nums) > n_refs:
                continue
            order += [n for n in nums if n not in order]
    missing = [n for n in range(1, n_refs + 1) if n not in order]
    assert not missing, f'references never cited: {missing}'
    return {n: k + 1 for k, n in enumerate(order)}


def remap(text, cmap):
    return CITE.sub(lambda m: _fmt(cmap[n] for n in _nums(m.group(1))), text)


def _mine(doc, r):
    a = r.getparent()
    return a.tag == T.q('ins') and a.get(T.q('author')) == doc.author and a.get(T.q('date')) == doc.date


def renumber_citations(doc, cmap):
    """the citations of the original text; those written by the TEXT edits already carry the new numbers"""
    body, _ = _body_and_refs(doc)
    for p in body:
        pieces, pos = [], 0
        for r, t in doc._pieces(p):
            pieces.append((pos, pos + len(t), _mine(doc, r)))
            pos += len(t)
        text = doc.text(p)
        for m in reversed(list(CITE.finditer(text))):
            if any(mine and a < m.end() and b > m.start() for a, b, mine in pieces):
                continue
            new = _fmt(cmap[n] for n in _nums(m.group(1)))
            if new != m.group():
                doc.replace_at(p, m.start(), m.group(), new)
                doc.log.append((m.group(), new, 'citation'))


def renumber_references(doc, cmap):
    """a reference whose number changes is deleted at its old place and inserted at its new place (tracked)"""
    _, refs = _body_and_refs(doc)
    text = {n: REF.sub('', doc.text(p)) for n, p in refs.items()}
    text.update({int(REF.match(r).group(1)): REF.sub('', r) for r in NEW_REFS})
    inv = {k: n for n, k in cmap.items()}
    kept = {n for n in refs if cmap[n] == n}
    template = refs[max(kept)]
    for n, p in refs.items():
        if n not in kept:
            T.delete_paragraph(doc, p)
    anchor = next(p for p in doc.paragraphs() if doc.text(p).strip() == 'References')
    for k in sorted(inv):
        n = inv[k]
        if n in kept:
            anchor = refs[n]
        else:
            anchor = T.insert_paragraph_after(doc, anchor, template, f'({k}) {text[n]}')
            doc.log.append((f'({n})', f'({k})', 'reference'))


def main():
    scratch = T.Doc(IN, 'Hadas Ner-gaon')
    for e in TEXT:
        scratch.replace(e[0], e[1], span=len(e) > 2 and e[2])
    cmap = citation_map(scratch)
    doc = T.Doc(IN, 'Hadas Ner-gaon')
    for e in TEXT:
        doc.replace(e[0], remap(e[1], cmap), span=len(e) > 2 and e[2])
    table1(doc)
    renumber_citations(doc, cmap)
    renumber_references(doc, cmap)
    doc.save(OUT)
    print('references renumbered:', {o: n for o, n in cmap.items() if o != n})
    print(len(doc.log), 'edits; wrote', OUT)


if __name__ == '__main__':
    main()
