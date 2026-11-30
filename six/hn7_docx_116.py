#!/usr/bin/env python3
"""
HN7: the PI's edited manuscript (Human_Mouse_Splicing_revised_clean_TS6.docx, 38 comments, edits without tracked
changes) with the requested changes as tracked changes (author Hadas Ner-Gaon) and a reply to every comment.
The figure numbers follow the HN2 figure set (figures_hn2_116.py): Figure 2 differentially spliced events + USP16,
Figure 3 splicing conserved events + minor product usage + SRSF7 skipped exon, Figure 4 fibroblasts, Figure 5 MED17; the
amplitude figure and the single dataset pairs are Figures S13 and S12 (Supplementary Note 2).
Numbers: classification as in Table S10; checks of the comments in the replies (2026-11-29).
Usage: python3 hn7_docx_116.py   (system python3: needs defusedxml for the docx skill's comment.py)
Output: ensembl116/revision_6ds/HN7/manuscript/Human_Mouse_Splicing_revised_clean_HN7.docx
"""
import datetime
import html
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from difflib import SequenceMatcher

SKILL = '/gpfs0/tals/users/nergaon/home/.claude/remote/plugins/18053b8d/384119e092bfe8a5/skills/docx/scripts'
sys.path.insert(0, SKILL)
from comment import add_comment  # noqa: E402

SRC = '/gpfs0/tals/users/nergaon/home/.claude/uploads/local_8a84ed4e-ab88-45b4-b7d9-0727a9d85737/' \
      'Human_Mouse_Splicing_revised_clean_TS6.docx'
OUT = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN7/manuscript/' \
      'Human_Mouse_Splicing_revised_clean_HN7.docx'
AUTHOR, INITIALS = 'Hadas Ner-Gaon', 'HN'
DATE = datetime.datetime.now().strftime('%Y-%m-%dT%H:%M:%SZ')
_id = [9000]


def nid():
    _id[0] += 1
    return _id[0]


def esc(t):
    return html.escape(t, quote=False)


# ------------------------------------------------------------------ paragraph parsing with comment markers
ELEM = re.compile(r'<w:r[ >].*?</w:r>|<w:r/>|<w:(?:commentRangeStart|commentRangeEnd|bookmarkStart|bookmarkEnd|'
                  r'proofErr|permStart|permEnd)\b[^>]*/>', re.S)


def parse(p, strict=True):
    """chars: [(char, rPr)], markers: [(offset, xml)] (comment ranges, comment references, bookmarks)."""
    assert not strict or '<w:hyperlink' not in p and '<w:sdt' not in p and '<w:ins ' not in p and '<w:del ' not in p, p[:300]
    body = re.sub(r'^<w:p[^>]*>(<w:pPr>.*?</w:pPr>)?', '', p, flags=re.S)
    chars, markers = [], []
    for m in ELEM.finditer(body):
        x = m.group(0)
        if not x.startswith('<w:r'):
            if 'proofErr' not in x:
                markers.append((len(chars), x))
            continue
        if '<w:commentReference' in x or ('<w:t' not in x and '<w:tab/>' not in x):
            if '<w:lastRenderedPageBreak/>' in x and '<w:commentReference' not in x:
                continue
            markers.append((len(chars), x))
            continue
        rpr = re.search(r'<w:rPr>.*?</w:rPr>', x, re.S)
        rpr = rpr.group(0) if rpr else ''
        for item in re.finditer(r'<w:t(?: [^>]*)?>([^<]*)</w:t>|<w:tab/>', x):
            if item.group(0) == '<w:tab/>':
                chars.append(('\t', rpr))
            else:
                chars.extend((c, rpr) for c in html.unescape(item.group(1)))
    return chars, markers


def text_of(p):
    return ''.join(c for c, _ in parse(p, strict=False)[0])


def run_xml(text, rpr, kind='normal'):
    out = []
    for part in re.split(r'(\t)', text):
        if not part:
            continue
        if part == '\t':
            out.append('<w:tab/>')
        elif kind == 'del':
            out.append(f'<w:delText xml:space="preserve">{esc(part)}</w:delText>')
        else:
            out.append(f'<w:t xml:space="preserve">{esc(part)}</w:t>')
    if kind == 'ins':   # new text: without the PI's to-do highlight or strikethrough of the run it follows
        rpr = re.sub(r'<w:(?:highlight|strike)\b[^>]*/>', '', rpr)
    body = f'<w:r>{rpr}{"".join(out)}</w:r>'
    if kind == 'del':
        return f'<w:del w:id="{nid()}" w:author="{AUTHOR}" w:date="{DATE}">{body}</w:del>'
    if kind == 'ins':
        return f'<w:ins w:id="{nid()}" w:author="{AUTHOR}" w:date="{DATE}">{body}</w:ins>'
    return body


TOKEN = re.compile(r'\s+|\w+|[^\w\s]', re.U)


def redline(p, new_text):
    chars, markers = parse(p)
    old = ''.join(c for c, _ in chars)
    if old == new_text:
        return p
    at = {}
    for off, x in markers:
        at.setdefault(off, []).append(x)
    done = set()

    def emit(i0, i1, kind):
        out, buf, cur = [], '', None
        for k in range(i0, i1):
            if k in at and k not in done:
                if buf:
                    out.append(run_xml(buf, cur, kind)); buf = ''
                out.extend(at[k]); done.add(k)
            c, r = chars[k]
            if r != cur and buf:
                out.append(struck(buf, cur, kind)); buf = ''
            cur = r
            buf += c
        if buf:
            out.append(struck(buf, cur, kind))
        return ''.join(out)

    def struck(text, rpr, kind):   # the PI's strikethrough = deletion: kept words become deleted + inserted
        if kind == 'normal' and '<w:strike' in rpr and '<w:strike w:val="0"' not in rpr:
            return run_xml(text, rpr, 'del') + run_xml(text, rpr, 'ins')
        return run_xml(text, rpr, kind)

    a = [m.group(0) for m in TOKEN.finditer(old)]
    b = [m.group(0) for m in TOKEN.finditer(new_text)]
    pos = [0]
    for t in a:
        pos.append(pos[-1] + len(t))
    body = []
    default = chars[0][1] if chars else ''
    for op, i1, i2, j1, j2 in SequenceMatcher(None, a, b, autojunk=False).get_opcodes():
        if op == 'equal':
            body.append(emit(pos[i1], pos[i2], 'normal'))
            continue
        if op in ('delete', 'replace'):
            body.append(emit(pos[i1], pos[i2], 'del'))
        if op in ('insert', 'replace'):
            rpr = chars[pos[i1] - 1][1] if pos[i1] > 0 else default
            body.append(run_xml(''.join(b[j1:j2]), rpr, 'ins'))
    for k in sorted(at):
        if k not in done:
            body.extend(at[k])
    ppr = re.search(r'<w:pPr>.*?</w:pPr>', p, re.S)
    head = re.match(r'<w:p[^>]*>', p).group(0)
    return head + (ppr.group(0) if ppr else '') + ''.join(body) + '</w:p>'


def mark_ppr(p, kind):
    ppr = re.search(r'<w:pPr>.*?</w:pPr>', p, re.S)
    ppr = ppr.group(0) if ppr else '<w:pPr></w:pPr>'
    mark = f'<w:{kind} w:id="{nid()}" w:author="{AUTHOR}" w:date="{DATE}"/>'
    if '<w:rPr>' in ppr:
        return ppr.replace('<w:rPr>', '<w:rPr>' + mark, 1)
    return ppr.replace('</w:pPr>', f'<w:rPr>{mark}</w:rPr></w:pPr>')


def deleted(p):
    chars, markers = parse(p)
    at = {}
    for off, x in markers:
        at.setdefault(off, []).append(x)
    out, buf, cur = [], '', None
    for k, (c, r) in enumerate(chars):
        if k in at:
            if buf:
                out.append(run_xml(buf, cur, 'del')); buf = ''
            out.extend(at[k])
        if r != cur and buf:
            out.append(run_xml(buf, cur, 'del')); buf = ''
        cur = r
        buf += c
    if buf:
        out.append(run_xml(buf, cur, 'del'))
    out.extend(at.get(len(chars), []))
    head = re.match(r'<w:p[^>]*>', p).group(0)
    return head + mark_ppr(p, 'del') + ''.join(out) + '</w:p>'


def inserted(template, text):
    chars, _ = parse(template)
    rpr = chars[0][1] if chars else ''
    return f'<w:p>{mark_ppr(template, "ins")}{run_xml(text, rpr, "ins") if text else ""}</w:p>'


# ------------------------------------------------------------------ citations
# New references, each inserted before the TS6 reference number given (numbering by first citation): BioProject
# (Methods 2.2), the equivalence test (Methods 2.6, 2026-11-30) and the control datasets of Supplementary Note 2
# (Results 3.5; the PI asked that the supplementary references be cited in the main text too). Text placeholders
# (BIOPROJECT), (TOST) and (DOGRA, ENCODE) get the final numbers; every TS6 number >= a threshold shifts.
CIT = re.compile(r'\((\d+(?:\s*[,\-–]\s*\d+)*)\)')
NEW_REFS = [   # (TS6 number it precedes, placeholder, reference text without the number)
    (39, 'BIOPROJECT', 'Barrett T, Clark K, Gevorgyan R, Gorelenkov V, Gribov E, Karsch-Mizrachi I, et al. BioProject '
                       'and BioSample databases at NCBI: facilitating capture and organization of metadata. Nucleic '
                       'Acids Res (2012) 40:D57–D62. doi: 10.1093/nar/gkr1163.'),
    (48, 'REF_TOST', 'Schuirmann DJ. A comparison of the two one-sided tests procedure and the power approach for '
                 'assessing the equivalence of average bioavailability. J Pharmacokinet Biopharm (1987) 15:657–680. '
                 'doi: 10.1007/BF01068419.'),
    (53, 'REF_DOGRA', 'Dogra P, Rancan C, Ma W, Toth M, Senda T, Carpenter DJ, et al. Tissue determinants of human NK cell '
                  'development, function, and residence. Cell (2020) 180:749–763. doi: 10.1016/j.cell.2020.01.022.'),
    (53, 'REF_ENCODE', 'ENCODE Project Consortium, Moore JE, Purcaro MJ, Pratt HE, Epstein CB, Shoresh N, et al. Expanded '
                   'encyclopaedias of DNA elements in the human and mouse genomes. Nature (2020) 583:699–710. doi: '
                   '10.1038/s41586-020-2493-4.'),
]
NEW_NUM = {}
for _k, (_t, _ph, _) in enumerate(NEW_REFS):
    NEW_NUM[_ph] = _t + _k - sum(1 for _r in (53, 61, 62) if _r < _t)   # earlier insertions and removals (hn7_final_116)
NEW_NUM['MONACO'] = None   # set below: Monaco replaces Calderon (TS6 reference 45) at the same position


def new_number(n):
    """TS6 reference n -> final number (inserted references before it, removed references before it)."""
    import hn7_final_116 as HF
    return n + sum(1 for t, _, _ in NEW_REFS if n >= t) - sum(1 for r in HF.REMOVED_REFS if r < n)


NEW_NUM['MONACO'] = new_number(45)


def shift_citations(t):
    def sub(m):
        out = []
        for part in re.split(r'(\s*[,\-–]\s*)', m.group(1)):
            out.append(str(new_number(int(part))) if part.isdigit() else part)
        return '(' + ''.join(out) + ')'
    t = CIT.sub(sub, t)
    for ph, n in NEW_NUM.items():
        t = t.replace(ph, str(n))
    return t


MONACO_REF = ('Monaco G, Lee B, Xu W, Mustafah S, Hwang YY, Carré C, et al. RNA-Seq signatures normalized by mRNA '
              'abundance allow absolute deconvolution of human immune cell types. Cell Rep (2019) 26:1627–1640. doi: '
              '10.1016/j.celrep.2019.01.041.')
BIOPROJECT_REF = f'({NEW_NUM["BIOPROJECT"]}) ' + NEW_REFS[0][2]

# ------------------------------------------------------------------ the edits
USP16_A = ("The event at the 3' end of intron 5 in human (top) and mouse (bottom). Exons are shown with their "
           "nucleotide sequence and the encoded amino acids of the canonical and the alternative transcripts; arcs are "
           "the two junctions, with their coordinates on the right. The canonical (dark blue) junction includes the "
           "three nucleotides marked in yellow (CAG), which code for an additional alanine (position 150 of the human "
           "canonical protein) compared with the alternative (light blue) junction.")
USP16_B = ("Junction spanning reads (JSR) of the two junctions in each sample (top) and the same counts normalized to "
           "PSI (bottom), grouped by cell type and, within each cell type, by dataset (dashed lines). Colors are as in F.")
EIF4B_A = ("The event in human (top) and mouse (bottom): the two acceptors of exon 7 are two nucleotides apart in both "
           "species; the hatched part is the two nucleotides included only by the dark blue junction, which is drawn "
           "below the exons; exon labels, rank in the canonical transcript and coding length; introns are not to scale.")
EIF4B_B = ("Stacked bars display the number of junction spanning reads that cover the alternative splicing junctions in "
           "each sample (top) and the same numbers normalized to the total to display PSI values (bottom). Colors are as "
           "in G.")
SRSF7_A = ("The event in human (top) and mouse (bottom): exon 7 (36 nt) is included by the blue and orange junctions "
           "and skipped by the green junction; exon labels, rank in the canonical transcript and coding length; introns "
           "are not to scale; junction coordinates on the right.")
SRSF7_B = ("Junction spanning reads (JSR) of the three junctions in each sample (top) and the same counts normalized to "
           "PSI (bottom), grouped by cell type and, within each cell type, by dataset (dashed lines). Colors are as in H.")
ABBR = ("M3, M2, M1 – mouse datasets; H1, H2, H3 – human datasets; M, H – mouse and human fibroblasts; T4, T8 – CD4 "
        "and CD8 T cells; B – B cells; NK – NK cells; Mo – monocytes.")

LIFTOVER = (
    "Percent identity does not always distinguish between annotated overlapping exons whose boundaries are only a few "
    "nucleotides apart, for example exons with two alternative 3' splice sites that are three nucleotides away. Such "
    "boundary pairs were therefore checked with the whole-genome alignment of the two genomes, which does not depend "
    "on exon identity, in three steps (Table S1, sheet liftover_check). (1) Ambiguous pairs: an orthologous boundary "
    "pair was considered ambiguous if the human boundary or its mouse partner had another annotated splice site of the "
    "same type (donor or acceptor; all Ensembl 116 transcripts) within 30 nucleotides (65,919 of the 390,686 pairs). "
    "(2) Projection: the human boundary of each ambiguous pair was projected onto the mouse genome with the UCSC "
    "hg38ToMm39 chain file (liftOver) (37), and the projected position was compared with the mouse partner and with the "
    "other annotated mouse splice sites of the same type within 30 nucleotides of the partner. The projected position "
    "was nearest to the partner in 63,080 pairs (95.7%) and nearest to another annotated mouse site in 1,169 pairs "
    "(within two nucleotides of that site in 1,050 of them); it was more than 30 nucleotides away from all of these "
    "sites in 855 pairs, and 815 human boundaries could not be projected. (3) Replacement: of the 1,050 pairs whose "
    "projection was within two nucleotides of another mouse site, the partner was replaced by that site in 459 pairs, "
    "in which that site is a splice site of the Ensembl canonical transcript, the original partner is not a splice "
    "site of the canonical transcript, and that site was not already the partner of another human boundary; in the "
    "other 591 pairs the partner was kept. The projection alone was not used to replace partners, because whole-genome "
    "alignments place gaps ambiguously near splice sites; the projection and the canonical transcript, both independent "
    "of the RNA-seq data, had to agree. Finally, a boundary pair was considered unsupported if all the exon pairs that "
    "define it were aligned over fewer than 20 nucleotides (for example the coding part of an exon that is mostly "
    "untranslated, where 50% identity can arise by chance) and the projection of the human boundary was not within two "
    "nucleotides of its mouse partner; alternative splicing events that use an unsupported boundary pair were excluded "
    "(see 2.4). The pairs whose partner was chosen arbitrarily among tied candidates (see above) were projected in the "
    "same way, and the result is given in Table S10 for each alternative splicing event that uses such a pair.")

QC = (
    "An apparent human-mouse difference can also arise from the boundary pairing itself. When an event uses, for "
    "example, a human acceptor that is paired with a mouse position that is annotated but hardly used, while mouse uses "
    "a nearby acceptor a few nucleotides away, the orthologous junction has many reads in human and few in mouse only "
    "because the mouse reads are on a junction that is not part of the event. To exclude such events, every junction "
    "of every event was compared with all the junctions observed in the immune cell RNA-seq reads of each species. A "
    "junction was flagged if, in one species, it shares one splice site with another observed junction that is not "
    "part of the event, its other splice site is within 30 nucleotides of that of the other junction, and it has fewer "
    "than 5% of the junction spanning reads of the other junction, which has at least 100 junction spanning reads, "
    "while in the other species it accounts for at least 10% of the reads of the event. Alternative splicing events "
    "with a flagged junction (n = 19) or with an unsupported boundary pair (see 2.1; n = 37) were excluded from the "
    "analyses (54 of 6,398 events, 0.8%; two events had both; Table S1).")

COMPARABLE = (
    "The fraction of JSRs of a junction out of the JSRs of all junctions in its LeafCutter cluster in each sample is "
    "termed the percent spliced in (PSI). An event was considered comparable between human and mouse in an immune cell "
    "type if it had at least 20 JSRs (the LeafCutter min_coverage) in at least two samples of each of the six datasets "
    "and was tested by the LeafCutter ANOVA (2.6), and comparable in a comparison of two datasets or of two groups of "
    "samples if it had at least 20 JSRs in at least the minimal number of samples (the LeafCutter -g value, 2.6) of "
    "each group. The PSI of a dataset or of a group is the mean PSI over its samples with at least this minimal "
    "coverage. Differential splicing is measured in terms of the change in PSI between conditions, ΔPSI, and "
    "max(|ΔPSI|) is the maximal |ΔPSI| over the junctions of the event.")   # minor product usage removed (2026-11-30)

ANOVA = (
    "First, splicing differences between the six datasets were tested for each immune cell type with the LeafCutter "
    "(33) Dirichlet-multinomial model on all the junctions of the event together, as in (47), with the six datasets as "
    "six independent groups. This analysis of variance (ANOVA) is a likelihood-ratio test of a model with a separate "
    "use ratio for each dataset against a model with a single use ratio for all six datasets. Junctions with reads in "
    "fewer than two samples were removed, clusters of up to 1,000 junctions were tested, and only the samples with at "
    "least 20 JSRs in the event were used. To avoid local optima, each model was fitted from LeafCutter's default and "
    "from 30 random starting points, and the highest likelihood of each model was used.")

DS_DEF = (
    "An alternative splicing event was defined as differentially spliced between human and mouse if the ANOVA was "
    "significant after Benjamini-Hochberg correction over the comparable events of the cell type (adjusted P ≤ 0.05), "
    "the event was significantly different (LeafCutter P ≤ 0.05) in every human-mouse dataset pair in which it could "
    "be tested (single dataset pairs, see below; pairs in which LeafCutter did not test the event were not considered), "
    "and in at least one junction of the event (i) the difference between the mean PSI of the three human datasets and "
    "the mean PSI of the three mouse datasets was at least 0.1, and (ii) the smallest absolute difference between a "
    "human and a mouse dataset PSI (over the nine human-mouse dataset pairs) was more than 1.5 times the larger of the "
    "two within-species ranges of the dataset PSIs (the range of the three human and the range of the three mouse "
    "dataset PSIs, which are the largest absolute differences between two datasets of the same species). The last "
    "criterion requires that every human dataset differs from every mouse dataset more than 1.5 times as much as any "
    "two datasets of the same species differ from each other. To test whether the classification separates between "
    "species more than a random separation, the same classification was applied to each of the nine other splits of "
    "the six datasets into two groups of three, which mix the species, with the two groups in place of the two species, "
    "and the dataset pairs across the two groups in place of the human-mouse pairs (Supplementary Note 2).")

PAIRWISE = (
    "For the comparisons of two datasets (Table 1, Supplementary Note 1) and of two groups of samples (Supplementary "
    "Note 2), differential splicing analysis was performed according to the workflow of LeafCutter (33) "
    "(https://davidaknowles.github.io/leafcutter/articles/Usage.html), separately for each cell type and each pair of "
    "datasets: the nine human-mouse pairs, the three human-human pairs and the three mouse-mouse pairs (Figure S1A), "
    "and human-mouse fibroblasts. Default parameters were used, except for -g (min_samples_per_group, the minimal "
    "number of samples in each group that are covered by at least min_coverage reads) and -i (min_samples_per_intron, "
    "the minimal number of samples in which an intron must have at least one supporting read), which were set to 60% "
    "of the number of samples in the smallest group of the comparison, and at least two (2-3, Tables S4, S5). Each "
    "comparable event was classified in each such comparison as differentially spliced (LeafCutter Benjamini-Hochberg "
    "adjusted P ≤ 0.05 and max(|ΔPSI|) ≥ 0.1), splicing conserved (LeafCutter P > 0.1 and max(|ΔPSI|) ≤ 0.05) or "
    "inconclusive (Figure S1C). The LeafCutter P values of the nine human-mouse pairs are also used for the human-mouse "
    "classification (above).")

# (unique start of the paragraph in TS6, [(old, new), ...] or a full new text)
EDITS = [
    ('Mapping of orthologous exons and splicing junctions', [('Mapping', '2.1\tMapping')]),
    ('A human exon and a mouse exon are defined as orthologous exons', [
        ('entire exon if it is used without a coding sequence (see above). ',
         'entire exon if it is used without a coding sequence (see above). Because short aligned sequences can reach '
         '50% identity by chance, boundary pairs defined only by alignments shorter than 20 nucleotides were also '
         'checked with liftOver (see below). ')]),
    ('The start and end coordinates of orthologous exons', [
        ('This arbitrary choice assigned partner for 4,794 of the 390,686 human boundaries (1.2%).',
         'This arbitrary choice assigned the partner of 4,794 of the 390,686 human boundaries (1.2%); these pairs were '
         'checked with liftOver (see below), and the alternative splicing events that use them are marked in Table S10.'),
        ('(Results 3.1 and 3.3, Table S1)', '(Supplementary Note 2, Table S1)')]),
    ('Percent identity does not always distinguish', LIFTOVER),
    ('The minimal number of samples was set to six', [
        ('The minimal number of samples was set to six, with at least three control replicates in a study that also '
         'includes a second group.',
         'The minimal number of samples was set to six, because a study with at least three control replicates '
         'usually also includes at least three samples of another group (for example, knockout or treated mice).'),
        ('Because only two mouse monocyte datasets in GEO met the criteria below, another search',
         'Because only two mouse monocyte datasets in GEO met the criteria below, another search for mouse monocyte '
         'datasets'),
        ('BioProject [ref]', 'BioProject (BIOPROJECT)')]),
    ('This query returned 2,129 datasets.', [
        ('datasets with very short reads were excluded', 'datasets without reads longer than 49 '
         'nucleotides were excluded')]),
    ('Raw sequencing reads of the datasets used', [('SRA [ref]', 'SRA (39)')]),
    ('A dataset was used if it contained bulk RNA-seq', [
        ('Among the datasets that met these criteria, naive or resting cells, more replicates,',
         'Among the datasets that met these criteria, naive cells (rather than total populations that include memory '
         'cells), more replicates,'),
        ('from Bcl6 flox control mice of GSE231772', 'from Bcl6 flox-only control mice (without Cre) of GSE231772'),
        ('of Mettl3 flox control mice from GSE180053', 'of Mettl3 flox-only control mice (without Cre) from '
         'GSE180053')]),
    ('2.3\tDefining human-mouse orthologous', [('2.3', '2.4')]),
    ('To ensure robust detection and cross-dataset comparability', [
        ('at least 10 reads in at least two samples in at least two datasets (four samples total)',
         'at least 10 reads in each of at least two samples of each of at least two datasets of either species (at '
         'least four samples)'),
        ('skipped exon (two inclusion junctions and a skipping junction)',
         'skipped exon (exactly three junctions: two inclusion junctions and a skipping junction)'),
        ("alternative 3' splice site (two junctions that share their start", "alternative 3' splice site (exactly two "
         "junctions that share their start"),
        ("alternative 5' splice site (two junctions that share their end", "alternative 5' splice site (exactly two "
         "junctions that share their end"),
        ('in both cases with the two alternative splice sites as the boundaries of two overlapping exons,',
         'in both cases with the two alternative splice sites as the two alternative ends of the same exon (both '
         'sites lie within one annotated exon),'),
        ('or complex (does not fall into any of the previous categories)',
         'or complex (does not fall into any of the previous categories, for example events with more than three '
         'junctions)'),
        ('and for a sensitivity analysis:', 'and for a sensitivity analysis (Supplementary Note 2):')]),
    ('An apparent difference between species can also arise', QC),
    ('Definition f comparable events', '2.5\tDefinition of comparable events'),
    ('2.4\tDifferential splicing analysis', [('2.4', '2.6')]),
    ('As splicing analysis is notoriously subject to noise', [('(Supp note)', '(Supplementary Note 2)')]),
    ('First, splicing differences between the six datasets', ANOVA),
    ('The alternative splicing events that passed the ANOVA', DS_DEF),
    ('Events for which the ANOVA P value was above 0.1', [
        ('Events for which the ANOVA P value was above 0.1, and in every junction of the event the mean PSIs of the '
         'six datasets lay within a range of at most 0.05. were considered as displaying conserved human-mouse '
         'splicing ratio.',
         'Events for which the ANOVA P value was above 0.1 and, in every junction of the event, the mean PSIs of the '
         'six datasets lay within a range of at most 0.05, were considered splicing conserved, that is, displaying a '
         'conserved human-mouse splicing ratio.')]),
    ('2.6\tFunctional Enrichment Analysis', [('2.6', '2.7')]),
    ('The human-mouse alternative splicing events orthology map', [('The human', '3.1\tThe human')]),
    ('There are 14,769 high confidence', [
        ('and 97% had a constant rank offset within the gene, for example mouse exon n+1 for human exon n',
         'and 97% had the same rank or a rank that differed by the same number throughout the gene, for example when '
         'the canonical transcript of one species has an additional first exon, so that human exon n corresponds to '
         'mouse exon n+1')]),
    ('There were 4,055 comparable alternative splicing events', [
        ('There were 4,055 comparable alternative splicing events in 2,578 genes between species in at least one cell '
         'type.',
         'There are 4,055 alternative splicing events, in 2,578 genes, that are comparable between species in at least '
         'one immune cell type (Methods 2.5).'),
        ('Figure x', 'Figure S3')]),
    ('Human mouse differentially spliced events are shared', [('Human mouse', '3.2\tHuman-mouse')]),
    ('Differential splicing analysis is very noisy.', [('(Figure 1BC)', '(Figure 1C)')]),
    ('Out of the 2,480-2,955 events that were comparable in each cell type', [
        ('(Figures 2A, S2, Table 1, Tables S9, S10), representing 541 unique events in X genes',
         '(Figure 2A, Figure S2, Table 1, Tables S9, S10), representing 541 unique events in 481 genes'),
        ('are defined as differentially spliced (Table S6); The definition', 'are defined as differentially spliced '
         '(Table S6). The definition'),
        ('less than 15 events per cell type were differentially spliced (Supplementary note X)',
         'at most 13 events per cell type were differentially spliced (Supplementary Note 2)')]),
    ('Most (84%) of the differentially spliced events were with three', [
        ('Most (84%) of the differentially spliced events were with three or more junctions (Figure 2C).',
         'Most (84%) of the differentially spliced classifications were of events with three or more junctions '
         '(Figure 2B).'),
        ('For the differentially spliced events, the largest difference between datasets of the same species was much '
         'smaller than the smallest human-mouse difference (mean 0.09-0.10 vs 0.25-0.28, Figure S4, Table S10).',
         'For the differentially spliced events, the smallest human-mouse difference was on average 2.6-2.9 times the '
         'largest difference between datasets of the same species (mean 0.25-0.28 vs 0.09-0.10, Figure S4, Table '
         'S10), well above the 1.5 times required by the definition.')]),
    ('Of the 541 events that are differentially spliced in at least one immune cell type', [
        ("and 10 in all five (Figure 2F, Table S10): five complex events (xxx), four skipped exons events (XXX) and "
         "one alternative 5' splice site in XXX.  HBP1, IFRD1, PJA2, PSMD4, PTS, RPS24, RSRC2, TRAF3IP3, TXNIP and "
         "ZFAND6.",
         "and 10 in all five (Figure 2C, Table S10): five complex events (in HBP1, PTS, RPS24, RSRC2 and TRAF3IP3), "
         "four skipped exons (in IFRD1, PJA2, TXNIP and ZFAND6) and one alternative 5' splice site (in PSMD4)."),
        ('USP16 (Figure 4)', 'USP16 (Figures 2F, G)'),
        ('The genes containing only differentially spliced events (pooled over the five immune cell types) are '
         'enriched only for one hallmark gene set, genes down-regulated by UV response (Table S11).',
         'The 440 genes containing only differentially spliced events (pooled over the five immune cell types) are '
         'enriched only for one hallmark gene set, genes down-regulated by UV response (FDR = 0.084, Table S11).')]),
    ('Alternative splicing events with conserved splicing ratio are found mostly', [('Alternative', '3.3\tAlternative')]),
    ('There are 74-137 (2.8-4.9%) alternative splicing events', [
        ('(Figures 3X, S2, Table 1, Tables S9, S10), 267 unique events in  209 unique genes',
         '(Figure 3A, Figure S2, Table 1, Tables S9, S10), representing 267 unique events in 250 genes'),
        ('96% of the splicing conserved events were composed of two junctions, in contrast to the differentially '
         'spliced events (Figure 3E)',
         '96% of the splicing conserved classifications were of events with two junctions, in contrast to the '
         'differentially spliced events (Figure 3B)'),
        ('An example is XXX.', 'An example is the skipped exon 7 of SRSF7 (Figures 3H, I; see below).')]),
    ('Out of the 267 alternative splicing events that are splicing conserved', [
        ('The genes that are contain splicing conserved  events are enriched for XXX, and include the ribosomal protein '
         'genes (RPS3A and RPS5), genes of the translation machinery (EEF1A1, EIF4B, EIF6) and of RNA processing (RALY, '
         'SRSF11) (Figures 2G, H).',
         'Of the 250 genes that contain splicing conserved events, 41 also contain a differentially spliced event. The '
         'other 209 genes, which contain only splicing conserved events (pooled over the five immune cell types), are '
         'enriched for translation (eukaryotic translation elongation and initiation, cytoplasmic translation), '
         'ribosome biogenesis, RNA metabolism and energy metabolism (23 Reactome terms, five GO biological processes '
         'and three hallmark gene sets: fatty acid metabolism, oxidative phosphorylation and MYC targets; FDR ≤ 0.1; '
         'Table S11), and include the ribosomal protein genes RPS3A and RPS5 and genes of the translation machinery '
         '(EEF1A1, EIF4B, EIF6) and of RNA processing (RALY, SRSF11) (Figures 3C, D).'),
        ('Splicing conserved events are dominated by one product – among skipped exons and two-junction events, the '
         'minor product accounted for less than 5% of the reads in 98% of the 455 splicing conserved classifications '
         '(each event counted in each cell type in which it was splicing conserved), which are 4% of the 10,203 '
         'comparable classifications of these events. Conversely, out of the events and cell types in which the minor '
         'product accounted for >= 5% of the JSR, only 0.2% were splicing conserved, and 10.5% were differentially '
         'spliced, compared with 2.7% and X% of the classifications in which the minor product accounted for less than '
         '5% (Figure 3C, Table S6).',
         'Splicing conserved events are dominated by one product. Of the 10,203 comparable classifications of skipped '
         'exons and two-junction events (each event counted in each immune cell type in which it was comparable; '
         'complex events excluded), 455 (4%) were splicing conserved, and in 98% of these the minor product accounted '
         'for less than 5% of the reads. Conversely, of the 3,645 classifications in which the minor product accounted '
         'for at least 5% of the reads, only 0.2% were splicing conserved and 10.5% were differentially spliced, '
         'compared with 6.8% and 2.7%, respectively, of the 6,558 classifications in which the minor product accounted '
         'for less than 5% (Figures 3F, G, Table S6).'),
        ("The alternative 3' splice site of exon 7 of EIF4B, encoding the translation initiation factor eIF4B (Figure "
         "5), is a typical splicing conserved event: the downstream acceptor, two nucleotides from the major one, is "
         "used in at most 4% of the JSRs of the event in every dataset of both species (less than 1% in most), and the "
         "event is splicing conserved in four immune cell types (inconclusive in B cells) and in fibroblasts.",
         "The skipped exon 7 of SRSF7 (36 nt), encoding the splicing factor SRSF7, is one of the few splicing conserved "
         "events in which all the junctions are clearly used (Figures 3H, I): in every dataset of both species, each "
         "of the two inclusion junctions has a PSI of 0.42-0.53 and the skipping junction a PSI of 0.03-0.10. The "
         "event is splicing conserved in NK cells (ANOVA P = 0.50, range of the dataset PSIs 0.04) and in "
         "fibroblasts, and inconclusive in the other four immune cell types, in which the range of the dataset PSIs "
         "is slightly above 0.05 (0.06-0.07).")]),
    ('The list of genes containing splicing conserved events and no differentially', None),
    ('(complex events excluded)', None),
    ('Comparison of human-mouse splicing differences in immune cells and fibroblasts', [('Comparison', '3.4\tComparison')]),
    ('Human-mouse differential splicing events can be due to a difference in splicing code', [
        ('(Figure 6A)', '(Figure 4A)'), ('(Figure 6B)', '(Figure 4B)'), ('(Figure 6C)', '(Figure 4C)'),
        ('(Figure 6D)', '(Figure 4D)'), ('(Figure 7)', '(Figure 5)')]),
    ('The splicing differences between human and mouse datasets were larger', [
        ('(on average 25-31% and 18-38% differentially spliced within human and mouse)',
         '(on average 25-31% and 18-38% differentially spliced within human and mouse; Supplementary Note 2)'),
        ('found only 1.8-4.1% as many differentially spliced events as for the species split.',
         'found only 1.8-4.1% as many differentially spliced events as for the species split (Supplementary Note 2).'),
        ('(Table S6) argues', '(Supplementary Note 2, Table S6) argues')]),
    ('Of the 541 events that are differentially spliced between human and mouse in at least one immune cell type, 10',
     [('and of USP16 (Figure 4)', 'and of USP16 (Figures 2F, G)')]),
    ('Splicing conservation between human and mouse could be demonstrated', [
        ("An example is the alternative 3' splice site of exon 7 of the translation initiation factor EIF4B (Figure 5), "
         "in which the minor acceptor is used in at most 4% of the reads in every dataset of both species.",
         "One of the few splicing conserved events in which the minor product is clearly detected is the skipped "
         "exon 7 of the splicing factor SRSF7 (Figures 3H, I), whose skipping junction accounts for 3-10% of the reads "
         "in every dataset of both species.")]),
    ('To test if indeed the human-mouse conserved splicing ratio', [
        ('(Figure 6B)', '(Figure 4B)'), ('(Figure 6A)', '(Figure 4A)'), ('USP16 (Figure 4)', 'USP16 (Figures 2F, G)')]),
    ('Human cells were sorted from peripheral blood, and mouse cells were sorted from XXX.', [
        ('mouse cells were sorted from XXX.', 'mouse cells were sorted from spleen, lymph nodes, bone marrow or blood '
         '(Table S2).'),
        ('between murine blood and tissue monocytes,', 'between murine blood and tissue monocytes (Supplementary Note '
         '1),'),
        ('as this is those are the tissues', 'as these are the tissues')]),
    ('Each read in a short read RNA-seq datasets', [('a short read RNA-seq datasets', 'a short-read RNA-seq dataset'),
                                                    ('the number in reads', 'the number of reads')]),
    ('² Immune cells: ANOVA over the six datasets', [('Methods 2.5', 'Methods 2.6')]),
    ('Figure 1 - Outline of the human-mouse splicing ratio', (
        'Figure 1 - Outline of the human-mouse splicing ratio comparative analysis. A. Definition of orthology for '
        'exons, junctions and alternative splicing events for all human-mouse orthologous genes was performed. Shown is '
        'an orthologous skipped exon event in human and mouse. Exons are marked by black boxes, and orthologous exons '
        'are connected by dashed lines. Splicing junctions are represented as arcs between exons, and orthologous '
        'splicing junctions are in the same color. B. Datasets used in the analysis: three human (H1-H3) and three '
        'mouse (M1-M3, one study per cell type) datasets of each immune cell type, and human and mouse fibroblasts. C. '
        'Identification of human-mouse orthologous alternative splicing events that are differentially spliced or '
        'whose splicing ratio is conserved in each immune cell type, based on the PSI in the six datasets, illustrated '
        'by a differentially spliced event (left) and a splicing conserved event (right); each bar is one sample, '
        'colored by the PSI of the three junctions of A (a:b and b:c come from the exon-inclusion isoform and have the '
        'same PSI; a:c comes from the skipping isoform). The middle plot shows the separation criterion for the a:c '
        'junction of the differentially spliced event: each dot is the mean PSI of one dataset, the brackets mark the '
        'largest |ΔPSI| between two datasets of the same species, and the arrow marks the gap, the smallest |ΔPSI| '
        'between a human and a mouse dataset. An event is comparable if it has at least 20 JSRs in at least '
        'two samples of each dataset; differentially spliced if the LeafCutter ANOVA over the six datasets is '
        'significant (adjusted P ≤ 0.05), the event differs in every human-mouse dataset pair in which it could be '
        'tested (LeafCutter P ≤ 0.05) and, in at least one junction, the mean human and mean mouse PSI differ by at '
        'least 0.1 and the smallest |ΔPSI| between a human and a mouse dataset is more than 1.5 times the largest '
        '|ΔPSI| between two datasets of the same species; splicing conserved if the ANOVA is not significant (P > 0.1) '
        'and the dataset PSIs vary by at most 0.05 in every junction; and inconclusive otherwise.')),
    ('Add a third dataset for each species', None),
    ('Figure 2 - Human-mouse orthologous alternative splicing events with different usage ratio', (
        'Figure 2 - Human-mouse orthologous alternative splicing events with different usage ratio in the immune '
        'system. A. Number of orthologous alternative splicing events that are differentially spliced between human '
        'and mouse in each immune cell type and between human and mouse fibroblasts (Fb, a single dataset pair, Table '
        '1; the bar is cut, its number above it). B. Distribution of the differentially spliced '
        'alternative splicing events by their number of junctions; each bar is 100% of the differentially spliced '
        'events of the immune cell type (their number above the bar). C. UpSet plot of the differentially spliced '
        'events shared between cell types. Only the 25 most frequent combinations of cell types are shown, covering 456 '
        'of the 471 events. D. Heatmap of the 87 events that are differentially spliced in at least three immune cell '
        'types. Each row is one event, labeled by its gene, colored by its class in each cell type and in fibroblasts '
        '(Fb, right column). E. ΔPSI between human and mouse (mean PSI of the three human datasets minus mean PSI of '
        'the three mouse datasets) of the events of D, in the same order, in each immune cell type in which the event '
        'is comparable and in fibroblasts (Fb). For each event, the ΔPSI is of one junction, the junction that '
        'separates human from mouse in most of the cell types in which the event is differentially spliced; blue, '
        'higher PSI in human; orange, higher PSI in mouse; grey, not comparable. F, G. The orthologous alternative 3\' '
        'splice site event in USP16 is differentially spliced between human and mouse B cells. F. ' + USP16_A + ' G. ' + USP16_B + ' ' + ABBR)),
    ("Figure 3 - The orthologous alternative 3' splice site event in USP16", None),
    ('Figure 4 - Human-mouse orthologous alternative splicing events that display conserved usage ratio', (
        'Figure 3 - Human-mouse orthologous alternative splicing events that display conserved usage ratio. A. '
        'Number of orthologous alternative splicing events that are splicing conserved between human and mouse in each '
        'immune cell type and between human and mouse fibroblasts (Fb, a single dataset pair, Table 1; the bar is cut, '
        'its number above it). B. Distribution of the splicing conserved alternative splicing events by '
        'their number of junctions, as in Figure 2B. C. UpSet plot of the splicing conserved events shared between cell '
        'types. Only the 25 most frequent combinations are shown, covering 257 of the 267 events. D. Heatmap of the 61 '
        'events that are splicing conserved in at least three immune cell types, as in Figure 2D. E. ΔPSI of the events of D, as in Figure 2E. F. Percentage of the '
        'comparable classifications (each event in each immune cell type) that are differentially spliced or splicing '
        'conserved between human and mouse, by the usage of the minor product in human, in bins of 5%. Usage is the PSI '
        'of the less used junction of a two-junction event or, for skipped exons, the smaller of the PSI of the '
        'skipping junction and one minus it, averaged over the three human datasets; complex events are not included. '
        'G. The numbers of differentially spliced and splicing conserved classifications in each bin of F; n, the number '
        'of comparable classifications in the bin. H, I. The orthologous skipped exon 7 of SRSF7 is splicing conserved '
        'between human and mouse NK cells and fibroblasts. H. ' + SRSF7_A + ' I. ' + SRSF7_B + ' ' + ABBR)),
    ("Figure 5 - The orthologous alternative 3' splice site event of EIF4B", None),
    ('Figure 3 - The amplitude of human-mouse splicing differences', None),
    ('Figure 6 – Comparison of human-mouse splicing ratio differences', [('Figure 6', 'Figure 4')]),
    ('Figure 7 - The skipping of MED17 exon 8', [('Figure 7', 'Figure 5')]),
]
# DS with the pairwise requirement (user, 2026-11-29): old -> new numbers in the final text (hn7_numbers_116.py);
# each old string must occur at least once
NUMBERS = [
    ('Events were considered differentially spliced if the splicing was significantly different between datasets,',
     'Events were considered differentially spliced if the splicing was significantly different between the six '
     'datasets and between each human and each mouse dataset,'),
    ('5.3-7.7% were differentially spliced', '4.2-6.8% were differentially spliced'),
    ('in 5-8% the use ratio differed', 'in 4-7% the use ratio differed'),
    ('(n = 440)', '(n = 385)'), ('(n = 209)', '(n = 211)'),
    ('135-229 (5.3-7.7%)', '107-200 (4.2-6.8%)'),
    ('541 unique events in 481 genes', '471 unique events in 424 genes'),
    ('at most 13 events per cell type', 'at most 7 events per cell type'),
    ('4.6-6.5% of the comparable events', '3.6-5.9% of the comparable events'),
    ('(mean 0.25-0.28 vs 0.09-0.10,', '(mean 0.26-0.29 vs 0.09-0.11,'),
    ('Of the 541 events that are differentially spliced in at least one immune cell type, 219 (40%)',
     'Of the 471 events that are differentially spliced in at least one immune cell type, 186 (39%)'),
    ('and 10 in all five (Figure 2C, Table S10): five complex events (in HBP1, PTS, RPS24, RSRC2 and TRAF3IP3),',
     'and seven in all five (Figure 2C, Table S10): two complex events (in PTS and RPS24),'),
    ('The 322 events', 'The 285 events'),
    ('not comparable in all datasets (46%) or inconclusive (54%)', 'not comparable in all datasets (45%) or inconclusive (55%)'),
    ('The 440 genes', 'The 385 genes'), ('FDR = 0.084', 'FDR = 0.028'),
    ('Of the 250 genes that contain splicing conserved events, 41 also contain a differentially spliced event. The '
     'other 209 genes', 'Of the 250 genes that contain splicing conserved events, 39 also contain a differentially '
     'spliced event. The other 211 genes'),
    ('and 10.5% were differentially spliced', 'and 8.9% were differentially spliced'),
    ('compared with 6.8% and 2.7%, respectively', 'compared with 6.8% and 2.5%, respectively'),
    ('Out of the 117-206 events', 'Out of the 93-177 events'),
    ('48-58% are differentially spliced also in fibroblasts, 8-15% are splicing conserved, and 34-39% are inconclusive',
     '52-62% are differentially spliced also in fibroblasts, 7-15% are splicing conserved, and 30-37% are inconclusive'),
    ('19-28% are differentially spliced in the immune cell type', '17-24% are differentially spliced in the immune cell type'),
    ('2-4% are differentially spliced and 4-6% splicing conserved', '1-4% are differentially spliced and 4-6% splicing conserved'),
    ('(32 of the 41 events', '(25 of the 31 events'),
    ('compared with 35% of the events differentially spliced in one immune cell type and 13% of the events',
     'compared with 37% of the events differentially spliced in one immune cell type and 14% of the events'),
    ('(78% of the events differentially spliced in four or five', '(81% of the events differentially spliced in four or five'),
    ('48-58% were differentially spliced also in fibroblasts', '52-62% were differentially spliced also in fibroblasts'),
    ('the remaining 88-92% were inconclusive', 'the remaining 89-93% were inconclusive'),
    ('135-229 per cell type (541 events in total)', '107-200 per cell type (471 events in total)'),
    ('on events in which the ANOVA over the six datasets was significant,',
     'on events in which the ANOVA over the six datasets was significant, every human-mouse dataset pair differed '
     'significantly,'),
    ('only 1.8-4.1% as many', 'only 0.8-2.7% as many'),
    ('(62% of the classifications)', '(64% of the classifications)'),
    ('88-92% of the comparable events', '89-93% of the comparable events'),
    ('(5-8%)', '(4-7%)'), ('1.3-2.8 times', '1.2-2.4 times'),
    ('(10.5% vs 0.2% splicing conserved)', '(8.9% vs 0.2% splicing conserved)'),
    ('Of the 541 events that are differentially spliced between human and mouse in at least one immune cell type, 10 '
     'are shared between all five cell types: five complex events, four skipped exons and an alternative 5\' splice '
     'site, for example in PSMD4, RPS24, TXNIP and TRAF3IP3.',
     'Of the 471 events that are differentially spliced between human and mouse in at least one immune cell type, '
     'seven are shared between all five cell types: two complex events, four skipped exons and an alternative 5\' '
     'splice site, for example in PSMD4, RPS24 and TXNIP.'),
    ("5.8% vs 4.1%, Fisher's exact test, P = 0.13; alternative 5' splice sites: 6.8% vs 6.7%, P = 1.0",
     "5.3% vs 3.5%, Fisher's exact test, P = 0.09; alternative 5' splice sites: 6.8% vs 5.7%, P = 0.56"),
    ('to differ significantly between the datasets (ANOVA),', 'to differ significantly between the datasets (ANOVA) '
     'and in every human-mouse dataset pair,'),
    ('with every human-mouse |ΔPSI| more than 1.5 times every within-species |ΔPSI| (dataset PSIs; Methods 2.6).',
     'with every human-mouse |ΔPSI| more than 1.5 times every within-species |ΔPSI| (dataset PSIs), and LeafCutter '
     'P ≤ 0.05 in every human-mouse dataset pair that tested the event (Methods 2.6).'),
]
VARIANT_NUMBERS = [('504, 406 and 547 events', '439, 353 and 476 events'),
                   ('5.2-7.8%, 5.0-7.7% and 5.3-7.9%', '4.2-6.9%, 4.1-6.9% and 4.2-6.9%')]
# Table 1 cells after a row label (label, row number) -> new values of the following non-empty cells, in order
TABLE = [('Differentially spliced events²', 1, ['125', '200', '176', '107', '175', '471']),
         ('Inconclusive events', 1, ['2,252', '2,672', '2,357', '2,387', '2,501'])]

INSERT_AFTER = {   # unique paragraph start -> new paragraphs after it (template = that paragraph)
    'Definition f comparable events': [('As splicing analysis is notoriously', COMPARABLE)],
    'Events for which the ANOVA P value was above 0.1': [('same', PAIRWISE)],
    '(38) Clough E': [('same', BIOPROJECT_REF)],
    '(47) Ner-Gaon H': [('same', f'({NEW_NUM["REF_TOST"]}) ' + NEW_REFS[1][2])],
    '(52) Kanehisa M': [('same', f'({NEW_NUM["REF_DOGRA"]}) ' + NEW_REFS[2][2]),
                        ('same', f'({NEW_NUM["REF_ENCODE"]}) ' + NEW_REFS[3][2])],
}
MOVE = ('A dataset was used if it contained bulk RNA-seq', 'Raw sequencing reads of the datasets used')
NEW_HEADING = '2.3\tRNA-seq read processing and alignment'

REPLIES = {
    0: 'LiftOver is used for these pairs: a boundary pair defined only by exon alignments shorter than 20 nt is kept '
       'only if the liftOver projection of the human boundary lands within 2 nt of the mouse partner; otherwise the pair '
       'is unsupported and its events are excluded (36 events; last paragraph of 2.1). I added a pointer to that check '
       'here.',
    1: 'The tied boundaries are now checked with liftOver and marked. 136 alternative splicing events use a boundary '
       'whose partner was chosen arbitrarily (139 boundaries). LiftOver confirms the chosen partner for 107 of the 139 '
       'boundaries. 32 events use a boundary that is not confirmed: 6 of them are differentially spliced (8 '
       'classifications) and 2 splicing conserved (3 classifications). Table S10 marks every such boundary with the '
       'liftOver result. Excluding the 32 events requires rerunning the classification; tell me if you prefer that.',
    2: 'Done: the citation now points to Supplementary Note 2, which describes the results with 70%, 80% and '
       'reciprocal best matches.',
    3: 'Is not a splice site of the canonical transcript. The paragraph is rewritten.',
    4: 'Assigned: the partner was replaced in 459 of the 1,050 pairs in which the projection was within 2 nt of another '
       'annotated mouse site; the other 591 kept their partner. Total: 65,919 ambiguous pairs; the projection agrees '
       'with the partner in 63,080, points to another site in 1,169 (within 2 nt in 1,050), is far from all candidates '
       'in 855 and could not be projected in 815. All pairs and decisions are now in Table S1, sheet liftover_check.',
    5: 'Rewritten as three numbered steps with all the numbers; the result for each pair is in Table S1 (sheet '
       'liftover_check), so the mapping can be recreated.',
    6: 'The six is a filter of the GEO query, which counts all the samples of a series. A study with three control '
       'replicates almost always also has at least three samples of another group, so a series with fewer than six '
       'samples rarely has three controls. Rephrased. The BioProject search was added because only two mouse monocyte '
       'datasets in GEO met the criteria; I made it explicit that this search was for monocytes.',
    7: 'Added: datasets without reads longer than 49 nucleotides were excluded (the excluded datasets had 2x25 or 2x38 nt reads; the shortest reads used '
       'are 2x50 nt, H1).',
    8: 'Done: this paragraph is moved before the trimming paragraph, which now has its own heading (2.3 RNA-seq read '
       'processing and alignment); the later Methods sections are renumbered (2.4-2.7) and the cross-references '
       'updated.',
    9: 'Unstimulated (resting) cells are the requirement; among those, naive cells were preferred over total '
       'populations that include memory cells (for example naive CD4 T cells). Reworded.',
    10: 'M3 NK cells are the control group of a Mettl3 conditional knockout study: mice that carry the floxed Mettl3 '
        'allele but no Cre, so Mettl3 is intact. Changed to "flox-only control mice (without Cre)", as in the definition '
        'at the beginning of the paragraph (and the same for Bcl6).',
    11: 'Correct: at least 10 reads in each of at least two samples, in each of at least two datasets of either '
        'species, so at least four samples. Clarified.',
    12: 'See the reply on the arbitrary ties: the events are now marked in Table S10 with the liftOver check, rather '
        'than excluded. 32 events use a tied boundary that liftOver does not confirm (6 DS and 2 SC). They can be '
        'excluded and the analysis rerun if you prefer.',
    13: 'Exactly two; events with more junctions are complex. Clarified ("exactly two"; and "exactly three" for '
        'skipped exons).',
    14: 'Exactly two; clarified.',
    15: 'Rephrased: the two alternative sites are the two alternative ends of the same exon (both within one annotated '
        'exon). This separates them from alternative first and last exons, where the sites are on different exons.',
    16: 'It is used in Supplementary Note 2 and in Results 3.2 (4.6-6.5% differentially spliced among the events with '
        'well-supported correspondence; Table S6). Added the pointer.',
    17: 'Rewritten with an example. The check does not change the number of junctions without an orthologous boundary. '
        'It removes events in which a junction is paired with a mouse position that mouse barely uses, while the mouse '
        'reads go to a nearby junction that is not part of the event; 21 events were removed this way.',
    18: 'Rephrased as text.',
    19: 'Added, in the version that requires significance only in the pairs in which the event could be tested: '
        'LeafCutter P ≤ 0.05 (not adjusted) in every human-mouse dataset pair that tested the event. DS goes from 908 to '
        '783 classifications (541 to 471 events; 107-200 per cell type, 4.2-6.8% of the comparable events). Requiring '
        'adjusted P ≤ 0.05 in all nine pairs would keep only 733. Most of the lost classifications fail one H3 pair '
        '(H3 has few replicates and noisy samples); all of them became inconclusive. The same requirement is applied '
        'to the splits that mix the species (now 0-7 DS events per split) and to the orthology variants. All the '
        'numbers, figures and tables are updated.',
    20: 'Correct, and this is what was done: the largest within-species |ΔPSI| is the range of the three dataset PSIs '
        'of the species, so the rule is: smallest human-mouse |ΔPSI| > 1.5 x the larger of the human and the mouse '
        'range, that is, 1.5 x every within-species difference < every human-mouse difference. Same results; the text '
        'is clarified.',
    21: 'The dataset PSI (the mean over the samples of a dataset). Clarified.',
    22: 'Moved to Supplementary Note 2.',
    23: 'Example: if the canonical transcript of mouse has an additional first exon (for example an alternative 5\' UTR '
        'exon), every mouse exon rank is one higher than the rank of the orthologous human exon (human exon 5 = mouse '
        'exon 6). 86% have the same rank, and 97% the same rank or a constant shift like this. Rephrased.',
    24: 'No. Among the comparable classifications of skipped exons and alternative 3\'/5\' splice sites, the events '
        'with well-supported correspondence are 4.0% splicing conserved and 4.8% DS; the other events, 6.1% and 5.2%. '
        'Added to Supplementary Note 2.',
    25: 'Done: Figure 2B (DS) and Figure 3B (splicing conserved) show, for each cell type, the % of the events with 2, '
        '3, 4, 5, 6 and 7 or more junctions.',
    26: 'Kept and rephrased: the smallest human-mouse difference is on average 2.6-2.9 times the largest within-species '
        'difference (ratio of the means; median per-event ratio 2.3-2.7), above the 1.5 required.',
    27: 'Done.',
    28: 'Rewritten: 455 of the 10,203 comparable classifications (4%) are splicing conserved, and 98% of them have '
        'minor product usage below 5%. The X% is 6.8% (splicing conserved among the classifications with minor product '
        'usage below 5%).',
    29: 'The 267 splicing conserved events are in 250 genes (not 209). 41 of these genes also contain a DS event, so '
        '209 genes contain only splicing conserved events, and the enrichment is of these 209. Moved the enrichment '
        'into the previous paragraph and corrected the numbers.',
    30: 'Fixed: 250 genes contain splicing conserved events; 209 contain only splicing conserved events.',
    31: 'Done: USP16 is now Figure 2F, G.',
    32: 'Done, with a different example: Figure 3H, I now shows the skipped exon 7 of SRSF7, in which the three '
        'junctions are clearly seen (two inclusion junctions with PSI 0.42-0.53 each, skipping junction 0.03-0.10). '
        'In EIF4B the minor acceptor is used in at most 4% of the reads, so only one junction was visible.',
    33: 'Moved to the supplement: panels A, B and D are Figure S13 (described in Supplementary Note 2), and panel C '
        '(minor product usage) is now Figure 3F, G.',
    34: 'The axis was cut at 0.6 because most events are below 0.5. It is now 0-1 (Figure S13A).',
    35: 'Done: equal 5% bins (0-5, 5-10, ..., 45-50%), and Figure 3G shows the numbers of DS and splicing conserved '
        'classifications in each bin and the total number in the bin.',
    36: 'Done: color bar added (Figure S13C).',
    37: 'Done: a legend is in the figure (Figure S13). C is now in Figure 3, where green and blue are DS and splicing '
        'conserved throughout, so it no longer shares colors with the dataset pairs.',
}
import hn7_final_116 as _HF   # noqa: E402  replies changed by the rerun with H3 = GSE107011 (2026-11-30)
REPLIES.update(_HF.REPLIES_NEW)


def main():
    work = tempfile.mkdtemp()
    with zipfile.ZipFile(SRC) as z:
        z.extractall(work)
    path = os.path.join(work, 'word', 'document.xml')
    xml = open(path, encoding='utf-8').read()
    paras = [m for m in re.finditer(r'<w:p[ >].*?</w:p>', xml, re.S)]
    texts = [text_of(m.group(0)) for m in paras]

    def find(prefix):
        hits = [i for i, t in enumerate(texts) if t.startswith(prefix)]
        assert len(hits) == 1, (prefix, len(hits))
        return hits[0]

    ref_start = find('(1) Desjardins')
    new_xml = {}
    edited = set()
    for prefix, edit in EDITS:
        i = find(prefix)
        edited.add(i)
        p = paras[i].group(0)
        if edit is None:
            new_xml[i] = deleted(p)
            continue
        t = texts[i]
        if isinstance(edit, str):
            t = edit
        else:
            for a, b in edit:
                assert t.count(a) == 1, (prefix, a)
                t = t.replace(a, b)
        new_xml[i] = ('T', t)
    # the new numbers (pairwise requirement) in every body paragraph
    used = set()
    for i, t in enumerate(texts):
        if i >= ref_start or (i in new_xml and not isinstance(new_xml[i], tuple)):
            continue
        cur = new_xml[i][1] if i in new_xml else t
        nxt = cur
        for k, (o, n) in enumerate(NUMBERS + VARIANT_NUMBERS):
            if o in nxt:
                nxt = nxt.replace(o, n)
                used.add(k)
        if nxt != cur:
            new_xml[i] = ('T', nxt)
    missing = [o for k, (o, n) in enumerate(NUMBERS + VARIANT_NUMBERS) if k not in used]
    assert not missing, missing
    for label, nth, values in TABLE:
        hits = [i for i, t in enumerate(texts) if t.strip() == label]
        i = hits[nth - 1]
        cells = [j for j in range(i + 1, i + 12) if texts[j].strip()][:len(values)]
        for j, v in zip(cells, values):
            new_xml[j] = ('T', texts[j].replace(texts[j].strip(), v))
    # HN7 rerun (H3 = GSE107011, splicing conserved = equivalence test; 2026-11-30): hn7_final_116
    import hn7_final_116 as HF
    for i, t in enumerate(texts):
        if i >= ref_start or (i in new_xml and not isinstance(new_xml[i], tuple)):
            continue
        cur = new_xml[i][1] if i in new_xml else t
        nxt = HF.remap(cur)
        if nxt != cur:
            new_xml[i] = ('T', nxt)
    used_r = set()
    for i, t in enumerate(texts):
        if i >= ref_start or (i in new_xml and not isinstance(new_xml[i], tuple)):
            continue
        cur = new_xml[i][1] if i in new_xml else t
        nxt = cur
        for k, (o, n) in enumerate(HF.REPLACE + HF.TABLE_NOTE):
            if o in nxt:
                nxt = nxt.replace(o, n)
                used_r.add(k)
        if nxt != cur:
            new_xml[i] = ('T', nxt)
    missing = [o[:60] for k, (o, n) in enumerate(HF.REPLACE + HF.TABLE_NOTE) if k not in used_r]
    assert not missing, missing
    for prefix, text in HF.FINAL:
        hits = [i for i, t in enumerate(texts) if i < ref_start and not (i in new_xml and not isinstance(new_xml[i], tuple))
                and (new_xml[i][1] if i in new_xml else t).startswith(prefix)]
        assert len(hits) == 1, (prefix, len(hits))
        new_xml[hits[0]] = ('T', text)
    for prefix in HF.DELETE:
        hits = [i for i, t in enumerate(texts) if i < ref_start and (new_xml[i][1] if i in new_xml and isinstance(new_xml[i], tuple) else t).startswith(prefix)]
        assert len(hits) == 1, prefix
        new_xml[hits[0]] = deleted(paras[hits[0]].group(0))
    for label, nth, values in HF.TABLE:
        hits = [i for i, t in enumerate(texts) if t.strip() == label]
        i = hits[nth - 1]
        cells = [j for j in range(i + 1, i + 12) if texts[j].strip()][:len(values)]
        for j, v in zip(cells, values):
            new_xml[j] = ('T', texts[j].replace(texts[j].strip(), v))
    left = [t[:80] for i, t in enumerate(texts) if i < ref_start and isinstance(new_xml.get(i), tuple)
            and re.search(r'Figures? S1[1-9]\b|USP16|RPL22L1|PTPRC|GSE118165|Calderon', new_xml[i][1])]
    assert not left, left
    # citations: new references inserted (NEW_REFS) and removed (hn7_final_116.REMOVED_REFS); numbers renumbered
    for i, t in enumerate(texts):
        if i >= ref_start or (i in new_xml and not isinstance(new_xml[i], tuple)):
            continue
        cur = new_xml[i][1] if i in new_xml else t
        s = shift_citations(cur)
        if s != cur or i in new_xml:
            if s != cur:
                print('citations:', [m.group(0) for m in CIT.finditer(cur) if m.group(0) not in s][:6], '|', cur[:50])
            new_xml[i] = ('T', s)
    for i in range(ref_start, len(texts)):
        m = re.match(r'\((\d+)\) ', texts[i])
        if m:
            n = int(m.group(1))
            if n in HF.REMOVED_REFS:   # no longer cited (2026-11-30)
                new_xml[i] = deleted(paras[i].group(0))
                continue
            body = MONACO_REF if n == 45 else texts[i][m.end():]   # H3 = GSE107011 (2026-11-30)
            if new_number(n) != n or n == 45:
                new_xml[i] = ('T', f'({new_number(n)}) ' + body)
    # rebuild
    out, last = [], 0
    move_from, move_to = find(MOVE[0]), find(MOVE[1])
    for i, m in enumerate(paras):
        out.append(xml[last:m.start()])
        last = m.end()
        p = m.group(0)
        if i == move_to:   # the dataset criteria paragraph moved here, then the new heading
            moved = new_xml[move_from][1] if isinstance(new_xml.get(move_from), tuple) else texts[move_from]
            out.append(inserted(paras[move_from].group(0), moved))
            head = paras[find('2.2\tRNA-sequencing datasets')].group(0)
            out.append(inserted(head, NEW_HEADING))
        if i == move_from:
            out.append(deleted(p))
            continue
        v = new_xml.get(i)
        out.append(redline(p, v[1]) if isinstance(v, tuple) else (v if v else p))
        for key, items in INSERT_AFTER.items():
            if texts[i].startswith(key):
                for kind, text in items:
                    tmpl = p if kind == 'same' else paras[find(kind)].group(0)
                    out.append(inserted(tmpl, text))
    out.append(xml[last:])
    xml = ''.join(out)
    # data availability (hyperlink paragraphs, edited in the XML): H3 = GSE107011 replaces GSE118165, and GSE107011 is
    # no longer listed among the control datasets (2026-11-30)
    old_url, new_url = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118165', 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107011'
    m = re.search(r'(<w:hyperlink r:id="(rId\d+)"[^>]*>)(<w:r\b[^>]*>(<w:rPr>(?:(?!</w:rPr>).)*</w:rPr>))<w:t>' +
                  re.escape(old_url) + r'</w:t></w:r>(</w:hyperlink>)', xml, re.S)
    assert m, 'GSE118165 hyperlink'
    rpr = m.group(4)
    xml = xml[:m.start()] + m.group(1) + run_xml(old_url, rpr, 'del') + run_xml(new_url, rpr, 'ins') + m.group(5) + \
        xml[m.end():]
    rels_path = os.path.join(work, 'word', '_rels', 'document.xml.rels')
    rels = open(rels_path, encoding='utf-8').read()
    assert rels.count(old_url) == 1
    open(rels_path, 'w', encoding='utf-8').write(rels.replace(old_url, new_url))
    m = re.search(r'<w:r><w:rPr>(<w:rStyle w:val="Hyperlink"/><w:b/><w:bCs/>)</w:rPr><w:t>' + re.escape(new_url) +
                  r'</w:t></w:r><w:r><w:t xml:space="preserve">, </w:t></w:r>', xml)
    assert m, 'GSE107011 control link'
    xml = xml[:m.start()] + run_xml(new_url, '<w:rPr>' + m.group(1) + '</w:rPr>', 'del') + run_xml(', ', '', 'del') + \
        xml[m.end():]
    open(path, 'w', encoding='utf-8').write(xml)
    # replies to the comments
    for pid, text in REPLIES.items():
        cid, _, _ = add_comment(work, text, author=AUTHOR, initials=INITIALS, parent_id=pid)
        xml = open(path, encoding='utf-8').read()
        s = f'<w:commentRangeStart w:id="{pid}"/>'
        e = f'<w:commentRangeEnd w:id="{pid}"/>'
        assert xml.count(s) == 1 and xml.count(e) == 1, (pid, xml.count(s), xml.count(e))
        xml = xml.replace(s, s + f'<w:commentRangeStart w:id="{cid}"/>')
        xml = xml.replace(e, e + f'<w:commentRangeEnd w:id="{cid}"/>')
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
