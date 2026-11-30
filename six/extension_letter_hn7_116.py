#!/usr/bin/env python3
"""Letter to the editor requesting an extension of the revision deadline (manuscript 1982351).
HN7 version (H3 = GSE107011, splicing conserved = equivalence test, 3 x 3 datasets; 2026-11-30).
Output: ensembl116/revision_6ds/HN7/Letter_to_editor_extension_HN7.docx and .md"""
from docx import Document

from docx_style_116 import apply_style, finalize
from docx.shared import Pt

OUT = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN7/Letter_to_editor_extension_HN7'

PARAGRAPHS = [
    ('h', 'Request for an extension of the revision deadline – manuscript 1982351'),
    ('p', 'Dear Editor,'),
    ('p', 'Thank you for the opportunity to revise our manuscript "Alternative splicing use ratio is not conserved '
          'between human and mouse immune cells" (manuscript ID 1982351), and the reviewers for their thorough and '
          'constructive comments. We are addressing all of the points raised by the reviewers. Several of them '
          'required new data and new analyses, which we have completed, and we are writing to ask for an extension '
          'of the revision deadline to complete the revision of the manuscript and the response to the reviewers.'),
    ('p', 'The reviewers\' main concerns were that the species difference may be confounded with dataset, tissue, '
          'age, sex and other biological factors, with only one dataset per species in the main comparison, and that '
          'the absence of a significant difference was interpreted as conservation. To address these concerns, we '
          'have completed the following:'),
    ('b', 'Added independent datasets, so that each of the five immune cell types is compared between three human '
          'datasets (GSE60424, GSE115736 and GSE107011) and three mouse datasets, each with at least three replicates '
          'of the cell type. As no mouse dataset profiles all five cell types with at least three replicates, the mouse '
          'datasets were assembled per cell type from studies of sorted or purified cells of unmanipulated or control '
          'mice (13 GEO series and one BioProject), found by a systematic search of GEO and BioProject. The mouse '
          'datasets with two replicates per cell type or with very short reads are no longer used in the main '
          'comparison.'),
    ('b', 'Classified each event in each cell type from all six datasets: differentially spliced between species '
          'only if the datasets differ significantly (LeafCutter test with the six datasets as groups), every human-'
          'mouse dataset pair differs significantly, and every human dataset differs from every mouse dataset by more '
          'than 1.5 times every difference between datasets of the same species; splicing conserved only if a formal '
          'equivalence test (90% confidence interval of the human-mouse difference within ±0.05, equivalent to two '
          'one-sided tests) shows a similar use ratio in the two species; and inconclusive otherwise. The same '
          'classification applied to the splits of the six datasets that mix the species finds very few '
          'differentially spliced events, which verifies that it separates species from dataset differences.'),
    ('b', 'Added effect-size analyses independent of significance thresholds: distributions of |ΔPSI| and '
          'correlations of PSI for human-mouse, human-human and mouse-mouse comparisons on the same events, and '
          'sensitivity analyses of the ΔPSI thresholds.'),
    ('b', 'Updated the exon orthology map to Ensembl release 116, checked ambiguous exon boundary pairs with the '
          'whole-genome alignment of the two genomes, and repeated all analyses with stricter exon identity thresholds '
          '(70% and 80%), with reciprocal best matches, and for events with identical human-mouse splice-site '
          'geometry.'),
    ('b', 'Compiled a sample-level metadata table, and compared the classification of the same events in immune cells '
          'and in human and mouse fibroblasts of a single study.'),
    ('p', 'Differences in age, sex and tissue between the human and mouse samples could explain the human-mouse '
          'differences. We therefore tested for differences in splicing between groups of samples of the same dataset '
          'that differ in a single factor: male vs female donors of sorted naive B, CD4 and CD8 T cells, NK cells and '
          'monocytes (GSE107011, 2 vs 2 donors in each of these five cell types) and young (23-35 years) vs old '
          '(65-78 years) donors of naive CD4 T cells (GSE143213) in human, and sex (ENCODE spleen B cells, 8 male vs 8 '
          'female mice) and age (naive CD4 T cells of 7-11-week vs 83-86-week-old mice, GSE184496, 6 vs 6 mice) in '
          'mouse. The tissue aspect is more challenging, as most human datasets are from blood, and most mouse data are '
          'from tissues such as spleen, lymph nodes and bone marrow. As controls for tissue of origin within each '
          'species, we compared NK cells from blood and spleen of the same human donors (GSE133383), NK cells from '
          'spleen and liver of the same mice (GSE233347), and mouse monocytes from bone marrow and blood (GSE116177) '
          'and from blood and spleen (PRJNA797236). All of these factors caused far smaller splicing differences than '
          'species; these comparisons are included as supplementary data.'),
    ('p', 'We therefore kindly request an extension of the revision deadline by four weeks, until [DATE]. We believe '
          'that these additional analyses substantially strengthen the manuscript and address the reviewers\' '
          'concerns.'),
    ('p', 'Thank you for your consideration.'),
    ('p', 'Sincerely,'),
    ('p', 'Hadas Ner-Gaon, Naama Nudelman and Tal Shay'),
    ('p', 'Department of Life Sciences, Ben-Gurion University of the Negev, Beer-Sheva, Israel'),
]


def main():
    doc = Document()
    apply_style(doc)
    md = []
    for kind, text in PARAGRAPHS:
        if kind == 'h':
            doc.add_heading(text, level=1)
            md += [f'# {text}', '']
        elif kind == 'b':
            doc.add_paragraph(text, style='List Bullet')
            md += [f'- {text}']
        else:
            if md and md[-1].startswith('- '):
                md.append('')
            doc.add_paragraph(text)
            md += [text, '']
    finalize(doc)
    doc.save(OUT + '.docx')
    open(OUT + '.md', 'w').write('\n'.join(md) + '\n')
    print('wrote', OUT + '.docx')


if __name__ == '__main__':
    main()
