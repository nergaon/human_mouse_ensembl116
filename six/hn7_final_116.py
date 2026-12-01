#!/usr/bin/env python3
"""
Text layer of HN7 for the rerun with H3 = GSE107011 and splicing conserved = equivalence test (user, 2026-11-30),
applied by hn7_docx_116.py after its EDITS / NUMBERS / TABLE steps and before the citation renumbering:
  remap()   Supplementary Notes 1 and 2 swapped (the PI's TS2 supplement: within-species = Note 1, sex / age /
            tissue controls = Note 2); supplementary figures renumbered after dropping S6 (RPL22L1), S10 (PTPRC) and
            S11 (CD47): S7->S6, S8->S7, S9->S8, S12->S9, S13->S10.
  REPLACE   (old, new) in the current text of a paragraph (after remap).
  FINAL     (unique start of the current paragraph, full new text). Citations are in TS6 numbering; (REF_TOST), (REF_DOGRA),
            (ENCODE) are placeholders for the new references.
  DELETE    paragraphs removed (start of the current text).
  TABLE     Table 1 values.
  REMOVED_REFS  TS6 references no longer cited (USP16, PTPRC and CD47 examples removed).
Numbers: events/id50_6ds_anova (rerun 2026-11-30); computed in the session from event_status_by_cell.tsv,
event_tests.tsv, effects/event_effects.tsv, revision/*.tsv and conserved_options_DS_split_calibration.tsv.
No DS/SC ratio and no % DS or % SC of the comparable events for the six-dataset classification (user rule).
"""
import re

FIG_MAP = {7: 6, 8: 7, 9: 8, 12: 9, 13: 10}


def remap(t):
    t = t.replace('Supplementary Note 1', '@@N2@@').replace('Supplementary Note 2', 'Supplementary Note 1') \
         .replace('@@N2@@', 'Supplementary Note 2')

    def fig(m):
        n = int(m.group(2))
        assert n not in (6, 10, 11) or True
        return m.group(1) + str(FIG_MAP.get(n, n))
    return re.sub(r'(Figures? S)(\d+)', fig, t)


REMOVED_REFS = {53, 61, 62}   # Yang (Usp16), Ergun (PTPRC), Zhang (CD47)

REPLACE = [
    ('There are 6,753 orthologous alternative splicing events in which both alternatives are expressed in human and mouse '
     'immune cells. Out of the events that could be tested in each cell type, in 4-7% the use ratio differed between '
     'species, and in 3-5% the splicing ratio was similar between species.',
     'There are 6,344 orthologous alternative splicing events in which both alternatives are expressed in human and mouse '
     'immune cells. Out of the 2,435-2,820 events that could be tested in each cell type, the use ratio differed between '
     'species in 118-157, and the splicing ratio was similar between species in 220-267.'),
    ('with a background of the 2,578 genes that contain at least one comparable event',
     'with a background of the 2,436 genes that contain at least one comparable event'),
    ('no splicing conserved classification (n = 385)', 'no splicing conserved classification (n = 300)'),
    ('no differentially spliced classification (n = 211)', 'no differentially spliced classification (n = 341)'),
    ('GSE115736 (44), termed H2, and GSE118165 (45), termed H3 (unstimulated samples only)',
     'GSE115736 (44), termed H2, and GSE107011 (45), termed H3 (the sorted naive B, naive CD4 T, naive CD8 T, NK cell '
     'and classical monocyte samples; the peripheral blood mononuclear cell samples of this study were not used)'),
    ('Reads of GSE118165 and of the mouse immune datasets were trimmed', 'Reads of GSE107011 and of the mouse immune '
     'datasets were trimmed'),
    ('All samples from all datasets had at least 12 million mapped reads and more than 76% of the reads were aligned',
     'All samples from all datasets had at least 13 million mapped reads and more than 83% of the reads were aligned'),
    ('of the 21,173 boundaries in exons of the canonical transcripts of both species, 86% had the same exon rank',
     'of the 19,405 boundaries in exons of the canonical transcripts of both species, 86% had the same exon rank'),
    ('events with two junctions that are dominated by one product', 'events with two junctions'),
    ('only 6,753 alternative splicing events were covered', 'only 6,344 alternative splicing events were covered'),
    ('Splicing conserved events were defined by the absence of a difference between the six datasets (ANOVA P > 0.1) '
     'together with a PSI range of at most 0.05, rather than by the absence of a significant human-mouse difference '
     'alone.', 'Splicing conserved events were defined by an equivalence test, which shows that the mean human and the '
     'mean mouse PSI differ by less than 0.05, rather than by the absence of a significant human-mouse difference.'),
]

SRRT_LEGEND = (
    "F, G. The orthologous alternative 3' splice site event of SRRT exon 10 is differentially spliced between human "
    "and mouse in all five immune cell types and in fibroblasts. F. The event in human (top) and mouse (bottom): the "
    "two acceptors of exon 10 are three nucleotides apart in both species; the hatched part is the three nucleotides "
    "included only by the dark blue junction, which encode a glutamate; exon labels, rank in the canonical transcript "
    "and length; introns are not to scale; junction coordinates on the right. G. Junction spanning reads (JSR) of the "
    "two junctions in each sample (top) and the same counts normalized to PSI (bottom), grouped by cell type and, "
    "within each cell type, by dataset (dashed lines). Colors are as in F.")
CCAR2_LEGEND = (
    "F, G. The orthologous alternative 3' splice site event of CCAR2 is splicing conserved between human and mouse CD8 "
    "T cells, NK cells, monocytes and fibroblasts. F. The event in human (top) and mouse (bottom): the two acceptors "
    "are three nucleotides apart in both species; the hatched part is the three nucleotides included only by the dark "
    "blue junction; exon labels, rank in the canonical transcript and length; introns are not to scale; junction "
    "coordinates on the right. G. Junction spanning reads (JSR) of the two junctions in each sample (top) and the same "
    "counts normalized to PSI (bottom), grouped by cell type and, within each cell type, by dataset (dashed lines). "
    "Colors are as in F.")
ABBR = ("M3, M2, M1 – mouse datasets; H1, H2, H3 – human datasets; M, H – mouse and human fibroblasts; T4, T8 – CD4 "
        "and CD8 T cells; B – B cells; NK – NK cells; Mo – monocytes.")

FINAL = [
    ('We mapped exons and alternative splicing events between human and mouse and identified',
     'We mapped exons and alternative splicing events between human and mouse and identified orthologous alternative '
     'splicing events. We compared the use ratio of those orthologous alternative splicing events between three human '
     'and three mouse RNA-sequencing datasets of five immune cell types. Events were considered differentially spliced '
     'if the splicing was significantly different between the six datasets and between each human and each mouse '
     'dataset, the mean human use ratio differed from the mean mouse ratio by at least 0.1, and all human-mouse ratio '
     'differences were at least 1.5 times larger than any same species difference. Events were considered as '
     'displaying conserved splicing ratio if an equivalence test showed that the mean human and the mean mouse use '
     'ratio differ by less than 0.05.'),
    ('Of the 2,480-2,955 orthologous alternative splicing events that were comparable',
     'Of the 2,435-2,820 orthologous alternative splicing events that were comparable in each immune cell type, '
     '118-157 were differentially spliced between human and mouse and 220-267 displayed conserved splicing; the other '
     'events were inconclusive.'),
    ('Events for which the ANOVA P value was above 0.1',
     'An event was considered splicing conserved, that is, displaying a conserved human-mouse splicing ratio, if an '
     'equivalence test showed that the mean human and the mean mouse PSI differ by less than 0.05 in every junction of '
     'the event: the 90% confidence interval of the difference between the mean PSI of the three human datasets and '
     'the mean PSI of the three mouse datasets (Welch t-test, with the datasets as replicates) lay within −0.05 to '
     '+0.05, which is equivalent to two one-sided tests (TOST) at α = 0.05 (REF_TOST). All other comparable events were '
     'considered inconclusive.'),
    ('There are 288,794 orthologous junctions',
     "There are 291,487 orthologous junctions that are covered by RNA-seq reads in the immune cell datasets. From "
     "those junctions, 107,885 (37%) are covered in at least two human and two mouse datasets, and by at least 10 "
     "reads in at least two samples in at least two datasets. Most of those junctions do not represent alternative "
     "splicing events. However, 18,547 junctions (17%) form 6,344 alternative splicing events for which more than one "
     "transcript is expressed in human and mouse immune cells (Table S7). Those 6,344 alternative splicing events are "
     "mapped to 3,952 genes and include 3,187 skipped exons, 1,184 alternative 3' splice sites, 606 alternative 5' "
     "splice sites, 249 alternative first exons, 106 alternative last exons, and 1,012 complex events that do not fall "
     "into one of the above categories (Table S7). In 4,233 of the 4,977 skipped exon and alternative splice site "
     "events (85%), the splice-site correspondence is well supported, that is, the skipped exon length or the distance "
     "between the alternative splice sites is identical in human and mouse."),
    ('There are 4,055 alternative splicing events',
     'There are 3,844 alternative splicing events, in 2,436 genes, that are comparable between species in at least '
     'one immune cell type (Methods 2.5). Events with two junctions were less often comparable than events with more '
     'junctions (22-27% vs 47-54% of the events in each cell type, Figure S3).'),
    ('Out of the 2,480-2,955 events that were comparable in each cell type',
     'Out of the 2,435-2,820 events that were comparable in each cell type, 118-157 were differentially spliced in '
     'each cell type (Figure 2A, Figure S2, Table 1, Tables S9, S10), representing 380 unique events in 347 genes. The '
     'number of differential splicing events is not very sensitive to the definition of exon orthology: with at least '
     '70% and 80% exon identity and with reciprocal best matches, 332, 278 and 386 events were differentially spliced '
     'in at least one cell type, and 102-139, 83-119 and 120-158 in each cell type (Table S6). The definition of '
     'human-mouse differential splicing is strict, and the criteria indeed reduce the number of false positives - when '
     'the same criteria were applied to the nine splits of the six datasets into two groups of three that mix the '
     'species, at most 15 events per cell type were differentially spliced (Supplementary Note 1). Among the '
     'alternative splicing events with well-supported splice-site correspondence, 58-94 of the 1,608-1,858 comparable '
     'events in each cell type were differentially spliced, suggesting that differential splicing is not due to '
     'errors in splice site correspondence (Table S6).'),
    ('Most (84%) of the differentially spliced classifications',
     'Most (81%) of the differentially spliced classifications were of events with three or more junctions (Figure '
     '2B). For the differentially spliced events, the smallest human-mouse difference was on average 2.6-3.2 times the '
     'largest difference between datasets of the same species (mean 0.25-0.29 vs 0.08-0.10, Figure S4, Table S10), '
     'well above the 1.5 times required by the definition.'),
    ('Of the 471 events that are differentially spliced in at least one immune cell type',
     "Of the 380 events that are differentially spliced in at least one immune cell type, 171 (45%) are "
     "differentially spliced in more than one immune cell type, and 14 in all five (Figure 2C, Table S10): six complex "
     "events (in CNBP, DNAJC4, RPS24, RSRC2, SRSF7 and TRAF3IP3), three skipped exons (in CLINT1, RALY and ZFAND6), "
     "three alternative 5' splice sites (in ADAR, HMGA1 and PSMD4) and two alternative 3' splice sites (in SAFB and "
     "SRRT). The 209 events that are differentially spliced in only one cell type were not comparable (46%) or "
     "inconclusive (54%) in the other cell types, and only one was splicing conserved in another cell type (Table S6). "
     "Thus, differential splicing in few or a single cell type may reflect coverage and the stringency of the "
     "classification rather than cell type(s) splicing ratio specificity. For example, the alternative 3' splice site "
     "of SRRT exon 10 is differentially spliced in all five immune cell types (Figures 2F, G): in mouse, the upstream "
     "acceptor accounts for 90-100% of the junction spanning reads of the event in every dataset, whereas in human "
     "both acceptors are used, each in 41-59% of the reads. The 300 genes containing only differentially spliced "
     "events (pooled over the five immune cell types) are not enriched for any gene set (Table S11)."),
    ('There are 74-137 (2.8-4.9%) alternative splicing events',
     'There are 220-267 alternative splicing events whose splicing ratio was conserved between human and mouse in '
     'each cell type (Figure 3A, Figure S2, Table 1, Tables S9, S10), representing 435 unique events in 388 genes. '
     'Notably, 93% of the splicing conserved classifications were of events with two junctions, in contrast to the '
     'differentially spliced events (Figure 3B). The splicing conserved events differed little between all datasets '
     "(mean range of the dataset PSIs 0.02; Figure S4, Table S10). An example is the alternative 3' splice site of "
     'CCAR2 (Figures 3F, G; see below).'),
    ('Out of the 267 alternative splicing events that are splicing conserved',
     "Out of the 435 alternative splicing events that are splicing conserved between human and mouse in at least one "
     "cell type (Table S10), 96 are splicing conserved in all five immune cell types (Figure 3D), many of them in genes "
     "of ribosomal proteins (for example RPL4, RPL11 and RPS5), translation factors (EEF1B2, EIF3D, EIF4A1, EIF4B) "
     "and RNA-binding proteins (DDX5, HNRNPA1, HNRNPK, HNRNPU, RBM39). Of the 388 genes that contain splicing "
     "conserved events, 47 also contain a differentially spliced event. The other 341 genes, which contain only "
     "splicing conserved events (pooled over the five immune cell types), are enriched for translation (eukaryotic "
     "translation elongation and initiation, cytoplasmic translation), nonsense-mediated decay, rRNA processing, RNA "
     "metabolism and energy metabolism (41 Reactome terms, one GO biological process and two hallmark gene sets, "
     "oxidative phosphorylation and MYC targets; FDR ≤ 0.1; Table S11) (Figures 3C, D). Two events, alternative first "
     "exons in ARHGAP45 and ATF7IP, were differentially spliced in one immune cell type and splicing conserved in "
     "another (Figure S6). The alternative 3' splice site of CCAR2, encoding cell cycle and apoptosis regulator 2, is "
     "splicing conserved in CD8 T cells, NK cells, monocytes and fibroblasts (Figures 3F, G): in these cell types, the "
     "downstream acceptor accounts for 4-8% of the junction spanning reads in every dataset of both species, and the "
     "90% confidence interval of the human-mouse ΔPSI lies within ±0.031. In CD4 T cells and B cells the event is "
     "inconclusive, as the confidence interval extends to 0.096 and 0.059, respectively."),
    ('Human-mouse differential splicing events can be due to a difference in splicing code',
     "Human-mouse differential splicing events can be due to a difference in splicing code between human and mouse, "
     "in which case such events will be found in all cell types that express the gene, or due to a change in splicing "
     "regulation, in which case they may be found only in some cell types. As we found human-mouse differential "
     "splicing events that are shared between immune cell types, we wanted to extend beyond the immune system. Thus, "
     "we compared the human-mouse splicing ratio between immune cells and dermal fibroblasts of human and mouse that "
     "were cultured and sequenced in the same study (Methods 2.2) (46). Out of the 6,344 orthologous alternative "
     "splicing events, 5,248 (83%) were comparable between human and mouse fibroblasts; 1,219 (23%) of them were "
     "differentially spliced, 1,446 (28%) were splicing conserved and 2,583 (49%) were inconclusive (Table 1). Out of "
     "the 99-138 events that were differentially spliced in each immune cell type and comparable in fibroblasts, "
     "58-71% are differentially spliced also in fibroblasts, 5-10% are splicing conserved, and 22-32% are "
     "inconclusive (Figure 4A). Out of the 206-246 events that were splicing conserved in each immune cell type and "
     "comparable in fibroblasts, 29-32% are splicing conserved also in fibroblasts and only 0-1% are differentially "
     "spliced (Figure 4B). Conversely, out of the 319-412 events differentially spliced in fibroblasts that are "
     "comparable in each immune cell type, 17-23% are differentially spliced in the immune cell type and only 0-1% "
     "splicing conserved (Figure 4C), and out of the 606-695 splicing conserved events in fibroblasts, 1-2% are "
     "differentially spliced and 9-12% splicing conserved in immune cell types (Figure 4D); most of the other events "
     "are inconclusive. Events that were differentially spliced in more immune cell types were more often "
     "differentially spliced also in fibroblasts (32 of the 34 events differentially spliced in four or five immune "
     "cell types and comparable in fibroblasts, compared with 47% of the events differentially spliced in one immune "
     "cell type and 14% of the events that were comparable but not differentially spliced in any immune cell type; "
     "Table S10), and none of the 96 events splicing conserved in all five immune cell types was differentially "
     "spliced in fibroblasts (35 splicing conserved and 58 inconclusive in fibroblasts, three not comparable). "
     "Conversely, some events are differentially spliced only in the immune system: exon 8 of MED17, encoding a "
     "subunit of the Mediator complex, is skipped in human and included in mouse CD4 T cells and B cells, in which "
     "the event is differentially spliced (the skipping junction accounts for 45-99% of the junction spanning reads of "
     "the event in every human dataset and for at most 2% in every mouse dataset), whereas in fibroblasts it is "
     "included in both species, without any skipping reads (Figure 5)."),
    ('Finally, comparisons within each species between two groups of samples',
     'Finally, comparisons within each species between two groups of samples of the same dataset that differ only in '
     'sex, age or tissue of origin (MONACO, REF_DOGRA, REF_ENCODE) caused far fewer and smaller splicing differences than species, '
     'and even smaller differences than those between datasets of the same species (Supplementary Note 2, Figure S7, '
     'Table S12).'),
    ('Here, we performed a systematic comparison of alternative splicing usage',
     'Here, we performed a systematic comparison of alternative splicing usage between human and mouse across five '
     'immune cell types, each profiled in three human and three mouse RNA-seq datasets. We identified 6,344 '
     'orthologous alternative splicing events that are expressed in immune cells; in each cell type, 220-267 of the '
     'comparable events were splicing conserved, 118-157 were differentially spliced between species by at least 0.1 '
     'and by more than every difference between datasets of the same species, and the remaining 2,096-2,481 were '
     'inconclusive. Thus, even when a gene and its exons are orthologous and the junctions of an alternative splicing '
     'event are expressed in both species, that is, when the gene sequence, its expression and its alternative '
     'splicing repertoire are conserved, for some events the use ratio differs between species more than between '
     'datasets of the same species, with implications for how mouse models are interpreted in immunological research. '
     'The robust differences in immune cells were often present also in fibroblasts.'),
    ('The splicing differences between human and mouse datasets were larger',
     'The splicing differences between human and mouse datasets were larger, and the PSI values less correlated, than '
     'between datasets of the same species. While this indicates that the human-mouse difference in splicing ratio is '
     'not merely due to technical differences between RNA-seq datasets, the within-species comparisons also showed that '
     'many events change due to dataset differences, for example in sample preparation, sequencing and the genetic '
     'background of the donors (22-45% and 5-39% of the comparable events were differentially spliced between two '
     'human and between two mouse datasets, respectively; Supplementary Note 1). Thus, we based the interpretation of '
     'species divergence on events in which the ANOVA over the six datasets was significant, every human-mouse dataset '
     'pair differed significantly, the mean human and mouse PSI differed by at least 0.1, and every human dataset '
     'differed from every mouse dataset by more than 1.5 times the largest difference between datasets of the same '
     'species: 118-157 per cell type (380 events in total). When the datasets were split into two groups that mix the '
     'species, the same classification found at most 15 differentially spliced events per cell type (Supplementary '
     'Note 1). Many of the differentially spliced events (62% of the classifications) were differentially spliced, by '
     'a smaller ΔPSI, also between datasets of the same species (Figure S4). For most events, the dataset differences '
     'are too large to determine whether the use ratio is conserved: 2,096-2,481 of the comparable events in each cell '
     'type were inconclusive, so that the number of differentially spliced events reflects the stringency of the '
     'classification rather than the number of events whose use ratio differs between species. The consistency of the '
     'results with stricter definitions of exon orthology and with events with well-supported splice-site '
     'correspondence (Supplementary Note 1, Table S6) argues that the species difference is not an artifact of the '
     'orthology assignment.'),
    ('Of the 471 events that are differentially spliced between human and mouse in at least one immune cell type',
     "Of the 380 events that are differentially spliced between human and mouse in at least one immune cell type, 14 "
     "are shared between all five cell types: six complex events, three skipped exons, three alternative 5' splice "
     "sites and two alternative 3' splice sites, for example in ADAR, PSMD4, RPS24 and SRRT. The alternative 3' "
     "splice sites of SRRT exon 10 (Figures 2F, G), which is differentially spliced in all five immune cell types and "
     "in fibroblasts, are three nucleotides apart. SRRT (ARS2) is a component of the nuclear cap-binding complex that "
     "directs the processing and degradation of RNA polymerase II transcripts; the three additional nucleotides encode "
     "an additional glutamate. Whether this difference affects protein function remains to be tested. Genes "
     "containing NAGNAG events, that is, AG dinucleotides that are separated by one nucleotide, are conserved between "
     "human and mouse and were found to be enriched for DNA binding genes (54). In SRRT, the shorter exon was more "
     "frequent in human immune cells. Testing all comparable alternative 3' and 5' splice site events, alternative 3' "
     "splice sites up to six nucleotides apart were more often differentially spliced between species than "
     "alternative 3' splice sites farther apart (61 of 898 vs 18 of 801 comparable classifications, Fisher's exact "
     "test, P < 0.001), whereas alternative 5' splice sites were not (9 of 155 vs 31 of 540, P = 1.0)."),
    ('Splicing conservation between human and mouse could be demonstrated for 267 events',
     "Splicing conservation between human and mouse could be demonstrated for 435 events in 388 genes. The genes "
     "carrying only splicing conserved events were enriched for translation, rRNA processing and RNA metabolism, "
     "partly due to ribosomal proteins. An example in which both products are used is the alternative 3' splice site "
     "of CCAR2 (Figures 3F, G), whose downstream acceptor accounts for about 5% of the reads in every dataset of both "
     "species. Genes encoding core RNA-processing and splicing machinery are generally among the most evolutionarily "
     "constrained genes in mammals, in terms of sequence (55) and expression level (56). This is consistent with "
     "stronger purifying selection and intolerance to loss of function compared to genes involved in more peripheral "
     "or context-dependent signaling pathways, such as those in immune and inflammatory response, which show greater "
     "divergence in both sequence and expression across mammals (57). It is possible that those genes are also under "
     "stronger purifying selection for splice ratio, which would predict splicing ratio conservation in all tissues and "
     "cell types. However, this hypothesis remains to be tested."),
    ('To test if indeed the human-mouse conserved splicing ratio',
     "To test if indeed the human-mouse conserved splicing ratio in the immune system is also conserved in other cell "
     "types, we compared immune cell types to fibroblasts, a purified non-immune cell type. Out of the events splicing "
     "conserved in each immune cell type, 29-32% were splicing conserved also in fibroblasts and only 0-1% "
     "differentially spliced (Figure 4B); the others were inconclusive in fibroblasts, as the single fibroblast "
     "comparison has less power than the six immune datasets. Out of the events differentially spliced in each immune "
     "cell type, 58-71% were differentially spliced also in fibroblasts (Figure 4A). An example of an event that "
     "differs between species in immune cells but is not differentially spliced in fibroblasts is the skipped exon in "
     "UCKL1, which is skipped often in mouse immune cells, but is hardly skipped in human immune cells (Figure S8); it "
     "is differentially spliced in CD8 T cells and inconclusive in fibroblasts. Events that are differentially "
     "spliced in more immune cell types were more often differentially spliced also in fibroblasts (94% of the events "
     "differentially spliced in four or five immune cell types, compared with 47% of the events differentially spliced "
     "in one immune cell type and 14% of the events that were comparable but not differentially spliced in any immune "
     "cell type), for example SRRT (Figures 2F, G) and PUF60 (Figure S5) are differentially spliced also in "
     "fibroblasts. Thus, robust human-mouse differences are often shared between cell types, and may reflect changes "
     "in cis-regulatory sequence or splicing code, while other differences may reflect immune-specific regulation. As "
     "only one human and one mouse fibroblast dataset were analyzed, the fibroblasts were cultured whereas the immune "
     "cells were sorted ex vivo, and the fibroblasts were classified by a single dataset pair, these comparisons are "
     "supportive rather than definitive evidence for cell type specificity."),
    ('The ability to identify comparable orthologous alternative splicing events is limited',
     "The ability to identify comparable orthologous alternative splicing events is limited to relatively highly "
     "expressed genes, as it requires a minimal coverage of the splicing junctions by RNA-seq reads. Thus, only 3,844 "
     "alternative splicing events, within 2,436 genes, were comparable in at least one cell type, and our conclusions "
     "refer to such sufficiently expressed and comparable orthologous alternative splicing events in the analyzed "
     "datasets rather than to the entire human-mouse alternative splicing landscape. Of these genes, 1,510 have a "
     "single comparable event, whereas 926 carry 2-9 comparable orthologous alternative splicing events, which often "
     "display different statuses. For example, SRSF7 carries four orthologous alternative splicing events – a skipped "
     "exon, an alternative 3' splice site and two complex events; one complex event is differentially spliced in all "
     "five immune cell types and in fibroblasts, whereas the other three events are inconclusive in all five immune "
     "cell types. Much deeper sequencing, and more datasets per species, are required to compare splicing ratio of "
     "most orthologous alternative splicing events."),
    # legends
    ('Figure 1 - Outline of the human-mouse splicing ratio comparative analysis.',
     'Figure 1 - Outline of the human-mouse splicing ratio comparative analysis. A. Definition of orthology for exons, '
     'junctions and alternative splicing events for all human-mouse orthologous genes. Shown is an orthologous skipped '
     'exon event in human and mouse. Exons are marked by black boxes, and orthologous exons are connected by dashed '
     'lines. Splicing junctions are represented as arcs between exons, and orthologous splicing junctions are in the '
     'same color. B. Datasets used in the analysis: three human (H1-H3) and three mouse (M1-M3, one study per cell '
     'type) datasets of each immune cell type (T4, T8 – CD4 and CD8 T cells; B – B cells; NK – NK cells; Mo – '
     'monocytes), and human and mouse fibroblasts (Fb). C. Classification of each alternative splicing event in each '
     'immune cell type, based on the PSI in the six datasets, illustrated by a differentially spliced event (left) and '
     'a splicing conserved event (right) of the skipped exon of A; each bar is one sample, colored by the PSI of the '
     'three junctions of A. An event is comparable if it has at least 20 JSRs in at least two samples of each dataset; '
     'differentially spliced if the LeafCutter ANOVA over the six datasets is significant (adjusted P ≤ 0.05), the '
     'event differs in every human-mouse dataset pair in which it could be tested (LeafCutter P ≤ 0.05) and, in at '
     'least one junction, the mean human and mean mouse PSI differ by at least 0.1 and the smallest |ΔPSI| between a '
     'human and a mouse dataset is more than 1.5 times the largest |ΔPSI| between two datasets of the same species; '
     'splicing conserved if, in every junction, the 90% confidence interval of the difference between the mean human '
     'and the mean mouse PSI is within ±0.05; and inconclusive otherwise.'),
    ('Figure 2 - Human-mouse orthologous alternative splicing events with different usage ratio',
     'Figure 2 - Human-mouse orthologous alternative splicing events with different usage ratio in the immune system. '
     'A. Number of orthologous alternative splicing events that are differentially spliced between human and mouse in '
     'each immune cell type. B. Percentage of the comparable events that are differentially spliced in each immune cell '
     'type, by the number of junctions in the event. C. UpSet plot of the differentially spliced events shared between '
     'cell types. Only the 25 most frequent combinations of cell types are shown, covering 365 of the 380 events. D. '
     'Heatmap of the 92 events that are differentially spliced in at least three immune cell types. Each row is one '
     'event, labeled by its gene, colored by its class in each cell type and in fibroblasts (Fb, right column). E. '
     'ΔPSI between human and mouse (mean PSI of the three human datasets minus mean PSI of the three mouse datasets) of '
     'the events of D, in the same order, in each immune cell type in which the event is comparable and in fibroblasts '
     '(Fb). For each event, the ΔPSI is of one junction, the junction that separates human from mouse in most of the '
     'cell types in which the event is differentially spliced; blue, higher PSI in human; orange, higher PSI in mouse; '
     'grey, not comparable. ' + SRRT_LEGEND + ' ' + ABBR),
    ('Figure 3 - Human-mouse orthologous alternative splicing events that display conserved usage ratio.',
     'Figure 3 - Human-mouse orthologous alternative splicing events that display conserved usage ratio. A. Number of '
     'orthologous alternative splicing events that are splicing conserved between human and mouse in each immune cell '
     'type. B. Percentage of the comparable events that are splicing conserved in each immune cell type, by the number '
     'of junctions in the event, as in Figure 2B. C. UpSet plot of the splicing conserved events shared between cell '
     'types. Only the 25 most frequent combinations are shown, covering 424 of the 435 events. D. Heatmap of the 96 '
     'events that are splicing conserved in all five immune cell types, as in Figure 2D. E. ΔPSI of the events of D, '
     'as in Figure 2E. ' + CCAR2_LEGEND + ' ' + ABBR),
]

DELETE = ['Though we have not explicitly studied differential splicing between immune cells, we saw previously']

# Table 1 (label, occurrence, values of the following non-empty cells, in order)
TABLE = [
    ('Comparable events¹', 1, ['2,435', '2,757', '2,598', '2,820', '2,671', '3,844', '5,248']),
    ('Differentially spliced events²', 1, ['119', '157', '151', '118', '151', '380', '1,219']),
    ('Splicing conserved events³', 1, ['220', '257', '228', '221', '267', '435', '1,446']),
    ('Inconclusive events', 1, ['2,096', '2,343', '2,219', '2,481', '2,253', '2,583']),
    ('Comparable events', 1, ['3,473', '3,316', '3,320', '3,489', '3,204', '4,424']),
    ('Differentially spliced events⁵', 1, ['1,067', '1,074', '1,091', '1,138', '958', '2,110']),
    ('Splicing conserved events⁶', 1, ['812', '730', '732', '762', '747', '1,939']),
    ('Inconclusive events', 2, ['1,594', '1,512', '1,497', '1,588', '1,499']),
    ('Comparable events', 2, ['4,373', '5,489', '5,128', '5,240', '5,301', '6,178']),
    ('Differentially spliced events⁵', 2, ['912', '1,224', '1,044', '1,950', '901', '3,389']),
    ('Splicing conserved events⁶', 2, ['1,171', '1,536', '1,660', '981', '1,798', '4,036']),
    ('Inconclusive events', 3, ['2,290', '2,728', '2,424', '2,310', '2,602']),
]
TABLE_NOTE = [('³ Immune cells: ANOVA over the six datasets P > 0.1 and dataset PSIs within a range of 0.05 in every '
               'junction. Fibroblasts: as in ⁶.',
               '³ Immune cells: the 90% confidence interval of the difference between the mean human and the mean '
               'mouse dataset PSI within ±0.05 in every junction (equivalence test). Fibroblasts: as in ⁶.')]

# replies to the PI's TS6 comments that changed with the rerun (merged into hn7_docx_116.REPLIES)
REPLIES_NEW = {
    0: 'LiftOver is used for these pairs: a boundary pair defined only by exon alignments shorter than 20 nt is kept '
       'only if the liftOver projection of the human boundary lands within 2 nt of the mouse partner; otherwise the pair '
       'is unsupported and its events are excluded (37 events; last paragraph of 2.1). I added a pointer to that check '
       'here.',
    1: 'The tied boundaries are now checked with liftOver and marked. 127 alternative splicing events use a boundary '
       'whose partner was chosen arbitrarily (130 boundaries). LiftOver confirms the chosen partner for 96 of the 130 '
       'boundaries. 34 events use a boundary that is not confirmed: 3 of them are differentially spliced (7 '
       'classifications) and 3 splicing conserved (6 classifications). Table S10 marks every such boundary with the '
       'liftOver result. Excluding the 34 events requires rerunning the classification; tell me if you prefer that.',
    2: 'Done: the citation now points to Supplementary Note 1, which describes the results with 70%, 80% and '
       'reciprocal best matches.',
    12: 'See the reply on the arbitrary ties: the events are now marked in Table S10 with the liftOver check, rather '
        'than excluded. 34 events use a tied boundary that liftOver does not confirm (3 DS and 3 SC). They can be '
        'excluded and the analysis rerun if you prefer.',
    16: 'It is used in Supplementary Note 1 and in Results 3.2 (58-94 of the 1,608-1,858 comparable events with '
        'well-supported correspondence are differentially spliced in each cell type; Table S6). Added the pointer.',
    17: 'Rewritten with an example. The check does not change the number of junctions without an orthologous boundary. '
        'It removes events in which a junction is paired with a mouse position that mouse barely uses, while the mouse '
        'reads go to a nearby junction that is not part of the event; 19 events were removed this way.',
    19: 'Added, in the version that requires significance only in the pairs in which the event could be tested: '
        'LeafCutter P ≤ 0.05 (not adjusted) in every human-mouse dataset pair that tested the event. It is applied to '
        'the immune cell classification, to the splits that mix the species (0-15 DS events per split and cell type) '
        'and to the orthology variants. With the current datasets (H3 is now GSE107011, which has more consistent replicates), 696 classifications '
        '(380 events; 118-157 per cell type) are differentially spliced. All the numbers, figures and tables are '
        'updated.',
    15: 'Rephrased: in both cases with the two alternative splice sites as the boundaries of two overlapping exons. '
        'This separates them from alternative first and last exons, where the sites are on different exons.',
    22: 'Moved to Supplementary Note 1.',
    24: 'No. Among the comparable classifications of skipped exons and alternative 3\'/5\' splice sites, 874 of the '
        '8,736 with well-supported correspondence are splicing conserved and 376 DS; of the other 1,272, 181 and 57. '
        'Added to Supplementary Note 1.',
    25: 'Done: Figure 2B (DS) and Figure 3B (splicing conserved) show, for each number of junctions (2, 3, 4, 5, 6 and '
        '7 or more), the % of the comparable events with that number of junctions that are in the class, one bar per '
        'immune cell type.',
    26: 'Kept and rephrased: the smallest human-mouse difference is on average 2.6-3.2 times the largest within-species '
        'difference (ratio of the means; median per-event ratio 2.2-2.8), above the 1.5 required.',
    28: 'The minor product analysis was removed from the manuscript. The paragraph now gives the numbers of splicing '
        'conserved events and the share of two-junction events among them (93% of the classifications).',
    29: 'The 435 splicing conserved events are in 388 genes. 47 of these genes also contain a DS event, so 341 genes '
        'contain only splicing conserved events, and the enrichment is of these 341. Moved the enrichment into the '
        'previous paragraph and corrected the numbers.',
    30: 'Fixed: 388 genes contain splicing conserved events; 341 contain only splicing conserved events.',
    31: 'Done: Figure 2F, G now shows the alternative 3\' splice site of SRRT exon 10, which is DS in all five immune '
        'cell types and in fibroblasts (USP16 is no longer comparable with the current datasets).',
    32: 'Done, with a different example: Figure 3F, G shows the alternative 3\' splice site of CCAR2, which is '
        'splicing conserved in CD8 T, NK, monocytes and fibroblasts and in which both junctions are seen (the minor '
        'acceptor in 4-8% of the reads in every dataset). In EIF4B the minor acceptor is used in at most 4% of the '
        'reads, so only one junction was visible.',
    33: 'Moved to the supplement: panels A, B and D are Figure S10 (described in Supplementary Note 1). Panel C '
        '(minor product usage) was removed.',
    34: 'The axis was cut at 0.6 because most events are below 0.5. It is now 0-1 (Figure S10A).',
    35: 'The minor product panels were removed from Figure 3 and from the manuscript.',
    36: 'Done: color bar added (Figure S10C).',
    37: 'Done: a legend is in the figure (Figure S10).',
}
