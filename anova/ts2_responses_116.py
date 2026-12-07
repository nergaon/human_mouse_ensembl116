#!/usr/bin/env python3
"""Answers to Tal Shay's comments in Human_Mouse_Splicing_revised_tracked_TS2.docx (ANOVA version).
Output: ensembl116/revision_anova/manuscript/TS2_comment_responses.docx"""
from docx import Document
from docx_style_116 import apply_style, finalize

R = [
 ('Abstract: "How many of those that are testable in fibroblasts?"', 'Now stated: of the 858 events differentially spliced in at least one immune cell type and testable in fibroblasts, 35% are differentially spliced in fibroblasts.'),
 ('Introduction: "Did we lose a ref here?"', 'No; the submitted version had no reference on that sentence (refs 11-13 were on the next one). Added (11-13) to it.'),
 ('2.1: reasons for not using ExOrthist', 'Added: ExOrthist is restricted to protein-coding exons, whereas many alternative splicing events involve untranslated exons (e.g., alternative first/last exons).'),
 ('2.1: "Specify which" (arbitrary choice)', 'Specified the full tie-break order (canonical transcripts, then higher average identity, then coordinate order); coordinate order decided 4,428 of the 390,686 human boundaries (1.1%).'),
 ('2.1: "Are those results reported later?" (70/80%/RBH)', 'Yes: Results 3.1 (boundaries) and 3.3 (classification), Tables S1 and S6; pointer added.'),
 ('2.2: "All of these?" (adapters)', 'Yes, one cutadapt command removes all three (Nextera, TruSeq, Smart-seq2 ISPCR) from every sample of H3 and M2; rephrased.'),
 ('2.2: unrelated sentence after the moved controls paragraph', 'Removed; the controls are in Supplementary Note 1 (your text, with PRJNA797236 added).'),
 ('2.3: event types – supplementary figure? Do we use this classification?', 'The types are used for the counts in Results 3.1 and for two sensitivity analyses (splice-site correspondence; splice sites up to 6 nt apart); the text now says so. A schematic supplementary figure of the event types was not made yet.'),
 ('2.4: "label the clusters – with what?"', 'With gene names; added.'),
 ('2.4: Tables S4/S5 "Move to Excel"', 'Done: Table_S4.xlsx and Table_S5.xlsx; all supplementary tables are now Excel files.'),
 ('2.4: "±δ – what is that?" / "equivalent to anything that would not pass t-test?"', 'δ is the equivalence margin (0.1). Equivalence is the opposite of "not significant": the whole 90% CI of the ΔPSI must lie within ±0.1 (two one-sided tests), i.e. positive evidence of similarity; a non-significant event with a wide CI is inconclusive. Rewritten in Methods 2.4. It is now used only for single dataset pairs and fibroblasts; the human-mouse classification uses the ANOVA (unchanged).'),
 ('2.5: "unclear" (equivalent definition)', 'Rephrased: for every junction, the 90% CI lies entirely within ±0.1.'),
 ('2.5: Table S6 "not clear, let\'s discuss"', 'Kept; explanation of each sheet sent separately, to discuss.'),
 ('2.5: "How many events this removes? ... at least two junctions"', 'The PSI is computed from all reads of the event, so a sample has a PSI for all junctions or none; there is no case of one junction missing. Testability is now per event: a PSI in at least two samples of each dataset (1,799-2,043 testable events per cell type).'),
 ('2.5: "Reconsider after LeafCutter all and Wilcoxon"', 'Done. Pooled LeafCutter and Wilcoxon alone also call many events in splits that mix the species (dataset effect). The classification is now: one junction per event (the junction with the largest range of dataset PSIs, chosen without the species labels); ANOVA over the five datasets (unchanged: adjusted P > 0.05 and range ≤ 0.1); then Wilcoxon of all human vs all mouse samples (adjusted P ≤ 0.05) with mean human-mouse |ΔPSI| ≥ 0.1 and > 2× the mean within-species |ΔPSI| (differentially spliced). No splits, no confidence levels.'),
 ('2.6: "What? Why did you add this?" (coverage regression)', 'Reviewers asked whether expression/coverage biases the results; the regression answers it (Table S7). Explained in the text.'),
 ('3.1: "unique – correct?"', 'Yes (exons are unique by coordinates across transcripts).'),
 ('3.1: reciprocal best gives more boundaries – strange', 'Explained in the text: removing non-reciprocal exon pairs removes competitors in the mutual-best pairing, so 1,478 boundaries that lost to a non-reciprocal rival become paired (390,630 shared).'),
 ('3.1: "Not shown" (97% constant offset)', 'It is in Table S1, sheet rank_consistency; pointer added.'),
 ('3.1: "This does not belong in this paragraph"', 'The testable-events sentence moved to 3.2.'),
 ('3.2: Figure 3A "not showing that. Maybe replace by a scatter of max ΔPSI?"', 'Not changed yet; Figure 3A still shows the cumulative distributions per pair. A scatter can be added if you prefer.'),
 ('3.2: "mean – correct?" / "replace the word confidence" / "max-min < 0.1?" / "By definition no?"', 'Method rewritten (ANOVA/Wilcoxon), no confidence levels; range = max - min ≤ 0.1 stated; "as required by their definition" added.'),
 ('3.2/3.3: robustness "In what cell type? Robust in what way?"', 'Numbers per cell type and of unique events for 70%, 80% and reciprocal-best maps given.'),
 ('3.3: coverage effect "explain to me"', 'Explained separately; text simplified.'),
 ('3.3: SRSF7 "remove if no figure; specify in how many cell types"', 'Number of cell types given for each example (RPL22L1 3, UCKL1 4, ZNF207 5, SRSF7 A5SS 5).'),
 ('3.3: "Correct?" (single cell type) / "Both high and low?" (enrichment)', 'Rewritten with the new numbers (49% not testable, 48% inconclusive, 3% unchanged). Only the pooled DS-only gene list was tested for enrichment (no confidence levels now); the added sentence about shared/each cell type lists was removed because those were not tested.'),
 ('3.4: gene examples "Which are what?" / different number / complicated / fraction of all testable / "Where was this shown?" / "Correct?"', 'Functional groups given; one consistent count (1,113 unchanged classifications, 12% of 9,528 testable); text simplified; Figure 3C/Table S6 cited for the minor-isoform result; "JSRs of the event" confirmed. A better visualization than Figure 3C is still open.'),
 ('3.4: "How was the adjustment done?" / "Pooling is per type?"', 'Logistic regression (Methods 2.6), pointer added. Pooling is per gene over all events and cell types; 162 genes with both classes are in neither list.'),
 ('3.5: move dataset details to methods; "Correct?"', 'Details are in Methods 2.2; removed from Results. Yes, in immune cells.'),
 ('Discussion: "How?" (orthology does not guarantee...)', 'Sentence rewritten to explain.'),
 ('Discussion: NAGNAG paragraph "weird now; characterize the list"', 'The 45 events shared by all five cell types are characterized by type and gene function; NAGNAG kept for USP16/RPL22L1 with the test on all A3SS/A5SS.'),
 ('Discussion: "Requires ref"', 'Added Lek et al. 2016 (sequence constraint) and Brawand et al. 2011 (expression evolution).'),
 ('Discussion: "Of what?" / "Where is this shown?"', '"An example of an event that differs between species in immune cells but not in fibroblasts"; numbers from Table S11.'),
 ('Table 1: header one sentence, footnotes; adjusted p; n and % confusing', 'Caption is one sentence; definitions are numbered footnotes in the table; all classes are % with testable n rows in every section; "adjusted P".'),
 ('Figure 1: move splits to Note 2; may not pass reviewers; 5-junction event; bottom illustration', 'Splits removed; Figure 1B redrawn as the ANOVA → Wilcoxon → 2× flow; testability explained; bottom illustration removed. Panel A still labels exons a/b (text now uses A/B).'),
 ('Figure 2: why not 100%, which pairs; unclear; "?"; remove gene symbols', 'Legend explains medians per category (per-pair values in Table S9); unclear sentence removed; "(Methods 2.5, Figure 1B)"; gene symbols removed from 2G.'),
 ('Figure 3: x-axis every 5-10%; colorbar; supp figure of all comparisons', 'Not done yet.'),
 ('Figure 6: numbers very different; testable %?', 'Legend now explains that the number above each bar is the denominator (events testable in fibroblasts and the cell type).'),
 ('"Supplementary figure legends???"', 'They are in Supplementary_Material.docx.'),
]


def main():
    doc = Document()
    apply_style(doc)
    doc.add_heading('Responses to the comments in Human_Mouse_Splicing_revised_tracked_TS2', level=1)
    t = doc.add_table(rows=1, cols=2)
    t.style = 'Table Grid'
    t.rows[0].cells[0].text, t.rows[0].cells[1].text = 'Comment', 'Response'
    for c, r in R:
        cells = t.add_row().cells
        cells[0].text, cells[1].text = c, r
    finalize(doc)
    out = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_anova/manuscript/TS2_comment_responses.docx'
    doc.save(out)
    print('wrote', out)


if __name__ == '__main__':
    main()
