#!/usr/bin/env python3
"""
Letter to the editor and point-by-point response to the reviewers (Frontiers in Immunology, 1982351), for the HN7
manuscript: H3 = GSE107011, differentially spliced = LeafCutter ANOVA over the six datasets + LeafCutter P <= 0.05 in
every human-mouse pair + gap >= 0.1 and > 1.5 x every within-species difference, splicing conserved = equivalence test
(90% CI of the human-mouse dPSI within +-0.05). Figure, table, section and note numbers as in HN7 and
Supplementary_Material_HN7. The reviewers' comments are taken verbatim from the earlier letter (Response_to_reviewers.md).
Rules: numbers only for the six-dataset classification (no % DS / % SC of the comparable events, no DS/SC ratio).
Output: ensembl116/revision_6ds/HN7/Response_to_reviewers_HN7.docx and .md
"""
import re

from docx import Document
from docx.shared import RGBColor

from docx_style_116 import apply_style, finalize

OLD = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/Response_to_reviewers.md'
OUT = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN7/Response_to_reviewers_HN7'

DS_RULE = ('it is differentially spliced if the ANOVA over the six datasets is significant (Benjamini-Hochberg '
           'adjusted P ≤ 0.05), the event differs significantly (LeafCutter P ≤ 0.05) in every human-mouse dataset '
           'pair in which it could be tested, and, in at least one junction, the mean human and the mean mouse dataset '
           'PSI differ by at least 0.1 and every one of the nine human-mouse dataset differences is more than 1.5 times '
           'every one of the six differences between datasets of the same species')
SC_RULE = ('it is splicing conserved if an equivalence test shows that the mean human and the mean mouse PSI differ by '
           'less than 0.05 in every junction: the 90% confidence interval of the difference between the mean of the '
           'three human and the mean of the three mouse dataset PSIs (Welch t-test, with the datasets as replicates) '
           'lies within ±0.05, which is equivalent to two one-sided tests (TOST) at α = 0.05')
CONTROLS = ('male vs female (human: five cell types, GSE107011; mouse: B cells, ENCODE), young vs old (human and mouse '
            'naive CD4 T cells, GSE143213 and GSE184496) and two tissues (human NK cells from blood and spleen of the '
            'same donors, GSE133383; mouse NK cells from spleen and liver, GSE233347; mouse monocytes from bone marrow '
            'and blood, GSE116177, and from blood and spleen, PRJNA797236)')
CONTROL_RESULT = ('On the events comparable in the control and in all nine human-mouse pairs, only 0-0.2%, 0-1.1% and '
                  '0-5.4% of the events were differentially spliced by sex, age and tissue, respectively; the effect '
                  'sizes were much smaller than between human and mouse (median max(|ΔPSI|) 0.015-0.044 vs '
                  '0.085-0.107, and 0.051-0.095 between datasets of the same species) and the PSI correlations higher '
                  '(0.98-0.995 vs 0.86-0.91; Supplementary Note 2, Figure S7, Table S12)')

LETTER = [
    'Dear Editor,',
    'We thank you and the reviewers for the careful evaluation of our manuscript "Alternative splicing use ratio is '
    'not conserved between human and mouse immune cells" (manuscript ID 1982351). The reviewers raised two central '
    'concerns: that species differences are confounded with dataset, tissue and other biological factors, with only '
    'one dataset per species in the main comparison and few replicates, and that "splicing unchanged" (no significant '
    'difference) was interpreted as conservation. We agree with both concerns, and we have substantially revised the '
    'study to address them. The main changes are:',
    '1. Three independent datasets per species, each with at least three replicates. Each immune cell type is now '
    'compared between three human datasets (GSE60424, GSE115736 and GSE107011) and three mouse datasets, each with '
    'three to six replicates of the cell type. As no mouse dataset profiles all five cell types with at least three '
    'replicates, the mouse datasets were assembled per cell type from studies of sorted or purified cells of '
    'unmanipulated or control mice (13 GEO series and one BioProject), found by a systematic search of GEO and '
    'BioProject (Methods 2.2, Tables S2, S3). The mouse dataset of the submitted version (GSE116177, two replicates per '
    'cell type) is now used only as a tissue control, and the short-read GSE180020 (2x38 nucleotides) is no longer '
    'used.',
    '2. A classification that separates species from dataset differences. Each event is classified in each cell type '
    'from all six datasets. Differences between the datasets are tested with the LeafCutter Dirichlet-multinomial '
    'model on all junctions of the event, with the six datasets as six groups (an ANOVA-type likelihood-ratio test, as '
    f'in our previous study, Ner-Gaon et al. 2023), without using the species labels; {DS_RULE}. To verify that this '
    'classification separates species from dataset differences, we applied it to the nine other ways of splitting the '
    'six datasets into two groups of three, which mix the species: it found 0-15 differentially spliced events per cell '
    'type and split, compared with 118-157 for the human-mouse split (Table S6).',
    f'3. An equivalence test instead of "splicing unchanged". Between species, {SC_RULE} (Methods 2.6). All other '
    'comparable events are inconclusive. In each comparison of two groups of samples (within species, fibroblasts and '
    'the control comparisons), "splicing unchanged" was replaced by a three-way classification: differentially spliced '
    '(LeafCutter adjusted P ≤ 0.05 and max|ΔPSI| ≥ 0.1), splicing conserved (LeafCutter P > 0.1 and max|ΔPSI| ≤ 0.05) '
    'and inconclusive.',
    '4. Effect sizes independent of significance thresholds. We added distributions of |ΔPSI| and correlations of PSI '
    'for the human-mouse, human-human and mouse-mouse dataset pairs on the same events (Figure S10), the |ΔPSI| of the '
    'classified events in every comparison (Figure S4), and analyses with alternative ΔPSI thresholds (Table S6).',
    '5. Robustness of the orthology map. The analysis was updated to Ensembl release 116, an error in the exon sequence '
    'extraction was corrected, ambiguous boundary pairs were checked with the whole-genome alignment (liftOver), and all '
    'analyses were repeated with 70% and 80% exon identity, with reciprocal best matches only, and for events with '
    'identical human-mouse splice-site geometry (Methods 2.1, Supplementary Note 1, Tables S1, S6).',
    '6. Cell populations. We provide a sample-level metadata table (Table S2), and an event is classified as '
    'differentially spliced only if every human dataset differs from every mouse dataset by more than 1.5 times the '
    'differences between the datasets of the same species, which differ in their cell populations.',
    '7. Sex, age and tissue. We added comparisons within each species that differ only in sex, age or tissue of origin '
    '(human and mouse). These caused far fewer and smaller splicing differences (0-5.4% of the events differentially '
    'spliced) than the differences between datasets of the same species, and much smaller effect sizes than species '
    '(Supplementary Note 2, Figure S7, Table S12).',
    '8. Fibroblasts. As the immune and fibroblast datasets come from different studies, the interpretation is now '
    'limited to differences relative to the fibroblast samples examined and to supportive evidence, and we report that '
    'robust species differences are often shared with fibroblasts (Results 3.4, Figure 4).',
    '9. Moderated conclusions. The title was changed to "Limited conservation of alternative splicing use ratio '
    'between human and mouse immune cells", the abstract was shortened and the denominators clarified, conclusions are '
    'restricted to sufficiently expressed and comparable events, speculative evolutionary and functional statements '
    'were removed or marked as hypotheses, and the novelty of the approach is positioned relative to previous work.',
    'With these changes, the results are stated more cautiously. Of the 2,435-2,820 events comparable in each cell '
    'type, 220-267 are splicing conserved; 118-157 (380 events in at least one cell type) differ between species by at '
    'least 0.1 and more than every difference between datasets of the same species; and for the other 2,096-2,481, the '
    'differences between datasets of the same species are too large to conclude. A point-by-point response follows. '
    'Changes are marked in the tracked-changes version of the manuscript.',
    'Sincerely,',
    'Hadas Ner-Gaon, Naama Nudelman and Tal Shay',
]

R1 = [
    'We thank the reviewer for this important point. We agree that a comparison of public human and mouse datasets '
    'cannot completely isolate a species effect, as tissue source, age and other factors are aligned with species in '
    'such data; this limitation is now stated explicitly in the Discussion. To reduce confounding as much as possible '
    'with public data, we made the following changes. (a) Each cell type is now compared between three human and three '
    'mouse datasets that differ in laboratory, protocol, tissue source and mouse strain (Methods 2.2, Figure 1B, Table '
    'S2), and an event is classified as differentially spliced between species only if every human dataset differs '
    'from every mouse dataset by more than 1.5 times every difference between datasets of the same species, with a '
    'difference of at least 0.1 between the mean human and mouse PSI and a significant difference in every human-mouse '
    'dataset pair (Methods 2.6, Table 1), so that a difference is not attributable to a single pair of datasets. (b) We '
    'provide a sample-level metadata table (Table S2) with the tissue source, sorting markers, cell state, treatment, '
    'age, sex and strain of every sample. (c) The mouse datasets themselves come from spleen, lymph nodes, bone marrow '
    'and blood, so the within-mouse differences include tissue differences; the human-mouse differences are larger '
    'than the differences between datasets of the same species (Figure S10). We agree that factors that are aligned '
    'with species in all datasets, such as housing conditions or age, cannot be excluded, and we discuss them as '
    'limitations. (d) Most importantly, we directly tested whether sex, age or tissue of origin can cause splicing '
    'differences of the observed magnitude, using comparisons within each species that differ only in one of these '
    f'factors, with the same cell type, laboratory and protocol: {CONTROLS}. {CONTROL_RESULT}. These factors therefore '
    'cannot account for the human-mouse differences.',

    'We agree. (a) Each cell type is now compared between three human and three mouse datasets, and every dataset has '
    'at least three replicates of the cell type (four or five in the human datasets and three to six in the mouse '
    'datasets; Table S4). As no mouse dataset profiles all five cell types with at least three replicates, the three '
    'mouse datasets were assembled per cell type from independent studies (Methods 2.2). The mouse dataset of the '
    'submitted version (GSE116177) has only two replicates per cell type and is no longer used for the human-mouse '
    'comparison, and GSE180020 was removed, as its short reads (2x38 nucleotides) left many junctions uncovered. (b) '
    'Human-mouse differences are no longer derived from a single pair of datasets. Each event is classified from all '
    f'six datasets: {DS_RULE}. Applying the same classification to the nine splits of the six datasets that mix the '
    'species gave 0-15 differentially spliced events per cell type and split, compared with 118-157 for the human-mouse '
    'split (Table S6). (c) We no longer classify nonsignificant events as "unchanged": between species, an event is '
    f'splicing conserved only if {SC_RULE.replace("it is splicing conserved if ", "")}, and in single comparisons only if '
    'the LeafCutter P value is above 0.1 and max|ΔPSI| is at most 0.05, so that groups with few replicates, or with a '
    'large but not significant difference, are classified as inconclusive (Methods 2.5-2.6). (d) With these criteria, '
    'of the 2,435-2,820 events comparable in each cell type, 118-157 are differentially spliced and 220-267 splicing '
    'conserved, and the other 2,096-2,481 are inconclusive (Table 1). The 62-67% rate of the submitted version came '
    'from a single pair of datasets and is no longer reported as the species difference; the single human-mouse pairs '
    '(35-59% of the comparable events differentially spliced) are compared with the within-species pairs (human '
    '22-45%, mouse 5-39%) only as a step before the classification (Supplementary Note 1, Figure S9, Table S8).',

    'We revised the statistical framework as described above (LeafCutter ANOVA between the six datasets with '
    'Benjamini-Hochberg correction, significance in every human-mouse dataset pair, a minimal human-mouse difference '
    'and the requirement relative to the within-species differences, verified on the splits that mix the species; an '
    'equivalence test for splicing conservation; effect-size analyses) and expanded the Methods. All analysis scripts, '
    'including the exact versions of the annotation (Ensembl release 116, pinned to the release-116 files) and of the '
    'software, are available in the GitHub repository (https://github.com/nergaon/human_mouse_ensembl116), and all '
    'intermediate results are provided in the Supplementary Tables.',
]

R2 = [
    'We thank the reviewer for this suggestion, which we implemented. In Figure S10, we compare the distributions of '
    'max(|ΔPSI|) between human-mouse, human-human and mouse-mouse comparisons on the same events (the 2,272-2,721 '
    'events per cell type that are comparable in all 15 dataset pairs). In every cell type, human-mouse differences are '
    'larger than within-species differences (mean max(|ΔPSI|) 0.120-0.146 vs 0.083-0.110, averaged over the dataset '
    'pairs of each kind; Figure S10A, in which each of the 15 comparisons is shown separately), and the PSI correlations '
    'are lower between species (r = 0.80-0.93 vs 0.89-0.99; Figure S10B). Dataset variability is now estimated from '
    'three human-human and three mouse-mouse pairs per cell type (Figure S1A), and the classification of each event '
    'uses it directly: an event is differentially spliced only if every human-mouse dataset difference is more than 1.5 '
    'times every within-species dataset difference (with a difference of at least 0.1 between the mean human and mouse '
    'PSI). We also added control comparisons within each species that differ only in sex, age or tissue of origin, '
    'which showed far smaller differences than species (0-5.4% of the events differentially spliced, and much smaller '
    'effect sizes; Supplementary Note 2, Figure S7, Table S12), and we discuss the remaining confounders (sequencing '
    'depth, library preparation, tissue source, age, sex, genetic background of the donors) in the Discussion.',

    'We agree that this needed clarification. In the revised manuscript, the primary evidence for species divergence is '
    'the classification of each event from all six datasets of each cell type (Methods 2.6, Figure 1C): '
    f'{DS_RULE}. Of the 2,435-2,820 events comparable in each cell type, 118-157 are differentially spliced (380 '
    'events in at least one cell type; Results 3.2, Table 1, Tables S9, S10). For these events, the largest difference '
    'between datasets of the same species is much smaller than the smallest human-mouse difference (mean 0.08-0.10 vs '
    '0.25-0.29). To verify that the classification separates species from dataset differences, we applied it to the '
    'nine splits of the six datasets into two groups of three that mix the species: it found 0-15 differentially '
    'spliced events per cell type and split, compared with 118-157 for the human-mouse split (Table S6). We state in '
    'the Discussion that this requirement is a threshold rather than a statistical test of the dataset effect. The '
    'single dataset pairs (Figure S9) and the threshold-free effect sizes (Figures S4, S10) are presented as supporting '
    'evidence. The title was moderated ("Limited conservation of alternative splicing use ratio between human and '
    'mouse immune cells"), and the abstract reports only the classification across all six datasets, including the '
    'inconclusive events.',

    'We fully agree, and we adopted the equivalence-based framework suggested by the reviewer. Between species, '
    f'{SC_RULE}; events that are neither differentially spliced nor splicing conserved are reported as inconclusive '
    '(Methods 2.6, Figure 1C). Of the 2,435-2,820 events comparable in each cell type, 220-267 are splicing conserved '
    '(435 events in at least one cell type) and 2,096-2,481 are inconclusive (Table 1). In single comparisons of two '
    'groups of samples, an event is splicing conserved only if the difference is both small and not significant at a '
    'lenient threshold (max|ΔPSI| ≤ 0.05, half the threshold for differential splicing, and LeafCutter P > 0.1); '
    'within species, splicing conservation could be demonstrated for only 16-29% (human) and 14-45% (mouse) of the '
    'comparable events of a dataset pair (Supplementary Note 1). We revised Results 3.3 and the Discussion '
    'accordingly.',

    'We repeated the entire analysis, from the orthology map to the classification, with orthologous exons defined by '
    'at least 70% or 80% identity, and by reciprocal best matches only (Tables S1, S6). The principal conclusions are '
    'unchanged: 332, 278 and 386 events are differentially spliced in at least one cell type, compared with 380 at 50% '
    'identity, and 102-139, 83-119 and 120-158 events per cell type, compared with 118-157 (Supplementary Note 1). '
    'Synteny is incorporated through the use of high confidence one-to-one orthologous genes only (Ensembl orthology '
    'confidence, which includes gene order conservation and whole genome alignment), and ambiguous boundary pairs '
    '(another annotated splice site of the same type within 30 nucleotides) were checked with the whole-genome '
    'alignment of the two genomes (liftOver; Methods 2.1, Table S1). Junctions are defined only between orthologous '
    'exon boundaries, and we added a test of splice-site correspondence: in 4,233 events the distance between the '
    'alternative splice sites, or the length of the skipped exon, is identical in human and mouse, and among them '
    '58-94 of the 1,608-1,858 events comparable in each cell type are differentially spliced (Table S6). Exon order is '
    'also supported by the data: a junction is analyzed only if both of its exons are orthologous and the junction '
    'connecting them is observed in both species. Although exon rank is not used to define orthology, 86% of the '
    'orthologous exon boundaries used by the events have the same exon rank in human and mouse, and 97% have a '
    'constant rank offset within the gene (Table S1). While updating the pipeline to Ensembl 116 we also found and '
    'corrected an error in the extraction of exon sequences (line breaks of the sequence files were included in some '
    'aligned sequences, and exons with untranslated regions on both sides were trimmed on one side only).',

    'We agree and revised this section (Results 3.4, Discussion). Of the 6,344 events, 5,248 (83%) are comparable in '
    'fibroblasts. The fibroblasts are compared with the differentially spliced and splicing conserved events of each '
    'immune cell type, which are defined across all six datasets: 58-71% of the differentially spliced events are '
    'differentially spliced also in fibroblasts, whereas only 0-1% of the splicing conserved events are differentially '
    'spliced in fibroblasts (29-32% are splicing conserved and most others inconclusive in the single fibroblast '
    'comparison; Figure 4A, B). Overall, 176 of the 322 events differentially spliced in at least one immune cell type '
    'and comparable in fibroblasts are differentially spliced also in fibroblasts, and 32 of the 34 events '
    'differentially spliced in four or five immune cell types. We therefore no longer claim that most differences are '
    'immune-specific; instead we conclude that robust differences are often shared between cell types, while others '
    'may reflect immune-specific regulation, and we describe the fibroblast results as supportive rather than '
    'definitive evidence, noting the single dataset per species, the different studies and protocols, and the cultured '
    'state of the fibroblasts. The section title was changed to "Comparison of human-mouse splicing differences in '
    'immune cells and fibroblasts".',

    'Thank you; these analyses are now in Figure S10: cumulative distributions of max(|ΔPSI|) for every dataset pair '
    '(Figure S10A), PSI correlations for every dataset pair and cell type (Figure S10B; human-mouse r = 0.80-0.93 vs '
    '0.89-0.99 within species on the same events) and PSI density plots (Figure S10C). Figure S4 shows the max(|ΔPSI|) '
    'of the differentially spliced and splicing conserved events in every comparison. The values for all comparisons '
    'are in Tables S6 and S8.',

    'We agree and revised the abstract and Discussion to refer explicitly to sufficiently expressed and comparable '
    'orthologous alternative splicing events (6,344 events, 3,844 of them comparable in all three human and all three '
    'mouse datasets in at least one cell type).',

    'The abstract was rewritten and shortened, and each number is reported once.',

    'We defined the terms in the Methods (2.4-2.5) and used them consistently in the revised sections: an alternative '
    'splicing event is a LeafCutter cluster of junctions; PSI is the fraction of the junction reads of an event that '
    'support a junction; and the use ratio of an event is described by the PSI of its junctions.',

    'The rationale is now given in Methods 2.6: a ΔPSI of 0.1 is commonly used for splicing differences. Between '
    'species, the minimal difference of 0.1 between the mean human and mouse PSI is combined with a threshold relative '
    'to the dataset differences (every human-mouse dataset difference more than 1.5 times every within-species '
    'difference), and the equivalence margin for splicing conserved events is 0.05. In single comparisons, a splicing '
    'conserved event must differ by at most half of the differential splicing threshold (0.05), so that an event '
    'cannot be both. Within species, we repeated the analysis with ΔPSI thresholds of 0.05 and 0.2 (Table S6).',

    'Only 47 genes contain both a differentially spliced and a splicing conserved event, so pooling events per gene has '
    'little effect on the gene lists; this is now stated in Results 3.3, and the classification of every event is '
    'provided in Table S10.',

    'We agree that expression level affects which events can be classified: an event is comparable only if its '
    'junctions are covered by enough reads, and we now restrict the conclusions to sufficiently expressed and '
    'comparable events (Abstract, Discussion). To account for this in the enrichment analysis, the background of the '
    'enrichment is the 2,436 genes with at least one comparable event rather than all genes, so that the genes with '
    'only splicing conserved events are compared with genes that were equally testable (Methods 2.7). The enrichment '
    'of translation-related genes among them is therefore not explained by testability alone.',

    'We corrected the typographical errors and formatting artifacts that we identified (for example '
    '"PairwieseAligner", "than" for "then", "differntially" in the figure legends, and the split percentages in Table '
    '1), and rewrote the figure legends.',
]

R4 = [
    'We agree and implemented this distinction. Between species, each event in each immune cell type is classified '
    'from all three human and three mouse datasets with an equivalence criterion: '
    f'{SC_RULE}; {DS_RULE}; and it is inconclusive otherwise (Methods 2.6, Figure 1C). In single comparisons of two '
    'groups of samples (within species, fibroblasts and controls), events are differentially spliced (evidence of '
    'differential usage: LeafCutter adjusted P ≤ 0.05 and max|ΔPSI| ≥ 0.1), splicing conserved (evidence of similar '
    'usage: LeafCutter P > 0.1 and max|ΔPSI| ≤ 0.05) or inconclusive (Figure S1C). All downstream analyses were '
    'repeated with the revised classification: the class counts (Figures 2, 3, Table 1, Table S9), the cell type '
    'sharing (Figures 2C-E, 3C-E), the enrichment (Table S11) and the fibroblast comparison (Figure 4).',

    'Thank you. Table S2 now lists every sample with its accessions, biological source, sorting markers, cell state, '
    'treatment condition, donor or mouse identity, sex, age, strain, library type, read length and mapping statistics. '
    'As noted by the reviewer, not all populations are naive. In the revised design the mouse datasets were chosen per '
    'cell type from sorted or purified cells of unmanipulated or control mice, mostly naive T cells, follicular B '
    'cells, spleen NK cells and Ly6C-high monocytes, and the mouse groups of the submitted version that included memory '
    'and effector T cells and inflammatory monocytes are no longer used for the human-mouse comparison. The datasets of '
    'each species still differ in their cell populations (for example total CD4 and CD8 T cells in H1 and H2 and naive '
    'T cells in H3; bone marrow, spleen and blood monocytes in M1, M2 and M3), and an event is classified as '
    'differentially spliced between species only if every human dataset differs from every mouse dataset by more than '
    '1.5 times the differences between the datasets of the same species. Thus, a difference in cell population within '
    'one species cannot by itself make an event differentially spliced between species. In addition, comparisons '
    'within each species that differ only in sex, age or tissue of origin (for example NK cells from blood and spleen '
    'of the same human donors) showed far fewer and smaller differences than species (Supplementary Note 2, Figure S7, '
    'Table S12).',

    'We clarified the definition (at least 50% of each of the two exons aligned to identical nucleotides) and its '
    'relation to ExOrthist: our nucleotide criterion is less strict than ExOrthist, which aligns exons at the protein '
    'level and requires conserved intron positions and neighboring exons; in our framework, the exon context is instead '
    'required through the RNA-seq data, as a junction is analyzed only if its two orthologous exons are sequential in '
    'at least one expressed transcript of both species (Methods 2.1). Consistent with this, 86% of the orthologous exon '
    'boundaries used by the events have the same exon rank in human and mouse, and 97% a constant rank offset within '
    'the gene (Table S1). A human and a mouse exon boundary are paired only if each is the best-scoring candidate of the '
    'other, and the ambiguous pairs (another annotated splice site of the same type within 30 nucleotides) were '
    'benchmarked against the whole-genome alignment of the two genomes (liftOver), which does not depend on exon '
    'identity: every such pair, the liftOver result and the decision are reported in Table S1, and events with boundary '
    'pairs that are not supported were excluded (Methods 2.1). We also repeated all analyses with 70% and 80% identity '
    'and with reciprocal best matches only, which removes ambiguous many-to-one assignments (Table S1); the results are '
    'stable (332, 278 and 386 differentially spliced events vs 380; Table S6). We also evaluated the principal findings '
    'in the 4,233 events with well-supported splice-site correspondence, in which the distance between the alternative '
    'splice sites or the skipped exon length is identical in human and mouse: 58-94 of the 1,608-1,858 events of this '
    'subset comparable in each cell type are differentially spliced between species (Table S6). The orthologous mouse '
    'coordinates of every junction are provided in Table S7.',

    'We agree, and we considered both analyses, but the design does not permit them: the immune and fibroblast datasets '
    'were generated in different studies, with different library preparations and from sorted vs cultured cells, so '
    'that a difference between the human-mouse effect sizes in immune cells and in fibroblasts, or a species-by-cell-'
    'type interaction, cannot be attributed to the cell type. We therefore report, for the same events, the status in '
    'fibroblasts of the events classified in each immune cell type and vice versa (Results 3.4, Figure 4). Events that '
    'are differentially spliced in immune cells are often differentially spliced also in fibroblasts (176 of the 322 '
    'events differentially spliced in at least one immune cell type and comparable in fibroblasts). We therefore '
    'restricted the interpretation to differences relative to the fibroblast samples examined, and removed the claim '
    'that most differences are immune-specific.',

    'We removed the discussion of cancer-related evolutionary selection, and the statements on selection for an isoform '
    'ratio and on effects on protein function are now presented as hypotheses that remain to be tested (Discussion). '
    'We also no longer state that cell type dependence excludes cis-regulatory differences; instead, we discuss that '
    'robust differences shared with fibroblasts may reflect cis-regulatory or splicing code changes. Regarding '
    'validation, the requirement that every human dataset differ from every mouse dataset by more than 1.5 times the '
    'differences between datasets of the same species, with a significant difference in every human-mouse dataset pair, '
    'in datasets generated by different laboratories and protocols, provides independent replication of each '
    'differentially spliced event in the RNA-seq data, and the same requirement was met by very few events when the '
    'datasets were split into groups that mix the species (Table S6); experimental validation of individual events is '
    'beyond the scope of this computational study, and we state this limitation.',

    'We revised the last paragraph of the Introduction: exon-level orthology, annotation-free local splicing '
    'quantification and cross-species splicing comparisons have precedents, and our contribution is their integration '
    'into an exon-boundary orthology map that converts mouse junctions to human coordinates, so that the same event is '
    'tested directly in both species, together with its application to sorted immune cell populations profiled in '
    'three independent datasets per species, which we provide as a resource (Tables S7, S10).',

    'The abstract was rewritten with explicit denominators: per cell type, the number of events comparable in all six '
    'datasets and the numbers of them that are differentially spliced and splicing conserved (Table 1). The submission '
    'abstract was replaced by the revised manuscript abstract, without duplicated text.',

    'Thank you. The fibroblast results (now Figure 4) are reported with the correct conditional denominators: for each '
    'panel, the number of events comparable in both the immune cell type and fibroblasts is stated in the text and '
    'above each bar.',

    'We corrected the figure references and panel labels; the gene figures now have a single panel with the read '
    'counts and PSI, described accordingly in the legends. Table 1 now has separate blocks for the human-mouse '
    'classification across all six datasets and for the human-human and mouse-mouse dataset pairs, and the footnotes '
    'state that the thresholds refer to Benjamini-Hochberg adjusted P values where adjusted values are used.',
]


def comments():
    t = open(OLD).read()
    out = {}
    for sec in re.split(r'\n## ', t)[1:]:
        name = sec.split('\n')[0]
        out[name] = re.findall(r'^\*Comment: (.*)\*$', sec, re.M)
    return out


def main():
    cm = comments()
    responses = [('Reviewer 1', R1), ('Reviewer 2', R2), ('Reviewer 4', R4)]
    for name, rs in responses:
        assert len(cm[name]) == len(rs), (name, len(cm[name]), len(rs))
    doc = Document()
    apply_style(doc)
    doc.add_heading('Response to the reviewers – manuscript 1982351', level=1)
    md = ['# Response to the reviewers – manuscript 1982351', '']
    doc.add_heading('Letter to the editor', level=2)
    md += ['## Letter to the editor', '']
    for p in LETTER:
        doc.add_paragraph(p)
        md += [p, '']
    for name, rs in responses:
        doc.add_heading(name, level=2)
        md += [f'## {name}', '']
        for comment, response in zip(cm[name], rs):
            p = doc.add_paragraph()
            r = p.add_run('Comment: ' + comment)
            r.italic = True
            r.font.color.rgb = RGBColor(0x44, 0x44, 0x44)
            p = doc.add_paragraph()
            p.add_run('Response: ').bold = True
            p.add_run(response)
            md += [f'*Comment: {comment}*', '', f'**Response:** {response}', '']
    finalize(doc)
    doc.save(OUT + '.docx')
    open(OUT + '.md', 'w').write('\n'.join(md))
    print('wrote', OUT + '.docx')


if __name__ == '__main__':
    main()
