#!/usr/bin/env python3
"""
Supplementary tables of the manuscript (short versions): only the data that the manuscript reports or cites.
The full tables written by build_supp_tables_116.py, confounder_outputs_116.py, table_dataset_search_116.py and
build_sample_metadata_116.py are first moved to supplementary/full_tables/ (done here), and the short tables are
written as supplementary/Table_S<n>.xlsx. Tables S4, S5 and S10 are already short and are kept as they are.
Run after the full tables are (re)built.
"""
import os
import shutil
import sys

import openpyxl
import pandas as pd

import build_supp_tables_116 as bst
import table_numbers_116 as tn
import table_dataset_search_116 as tds
from excluded_events_116 import excluded_events

SUP = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/revision_6ds/HN7/supplementary/'
FULL = SUP + 'full_tables/'
SHORT = ['S1', 'S2', 'S3', 'S6', 'S8', 'S9', 'S11', 'S12', 'S13']   # internal names (published: table_numbers_116)
CELLS = ['CD4T', 'CD8T', 'NveB', 'NK', 'Mono']


def read(n, sheet=0, header=2):
    return pd.read_excel(FULL + f'Table_{tn.name(n)}.xlsx', sheet_name=sheet, header=header)


def main(only=None):
    """only: table names to (re)build, e.g. ['S2', 'S3']; default all."""
    os.makedirs(FULL, exist_ok=True)
    for n in SHORT:   # a freshly built full table replaces the copy in full_tables/
        n = tn.name(n)
        src = SUP + f'Table_{n}.xlsx'
        if os.path.exists(src) and (not os.path.exists(FULL + f'Table_{n}.xlsx') or
                                    os.path.getmtime(src) > os.path.getmtime(FULL + f'Table_{n}.xlsx') + 1):
            if openpyxl.load_workbook(src, read_only=True).properties.keywords != 'short table':  # a full table
                shutil.copy2(src, FULL + f'Table_{n}.xlsx')
    bst.OUT = SUP
    write = bst.write

    def tagged(name, *a, **k):   # mark the short tables, so that a rerun does not copy them to full_tables/
        write(name, *a, **k)
        name = tn.name(name)
        wb = openpyxl.load_workbook(SUP + f'{name}.xlsx')
        wb.properties.keywords = 'short table'
        wb.save(SUP + f'{name}.xlsx')
    bst.write = tagged

    def liftover_check():   # PI, 2026-11-29: the liftOver correction of the boundary pairs in a table
        t = pd.read_csv('/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/liftover_check/ambiguous_boundaries.tsv', sep='\t')
        t = t[['symbol', 'position_h', 'position_m', 'type', 'mouse_canonical', 'lifted', 'dist_chosen', 'status',
               'proposed_m', 'proposed_canonical', 'decision']]
        return t.rename(columns={'symbol': 'gene', 'position_h': 'human boundary', 'position_m': 'mouse partner',
                                 'mouse_canonical': 'partner in canonical transcript', 'lifted': 'projected position',
                                 'dist_chosen': 'distance to partner (nt)', 'status': 'projection',
                                 'proposed_m': 'proposed mouse site',
                                 'proposed_canonical': 'proposed site in canonical transcript'})

    def s1():
        # S1: orthology counts per definition and exon-rank consistency (Results 3.1)
        s1 = read('S1', 'orthology_map')[['variant', 'definition', 'genes_with_ortholog_exons', 'exons_h',
                                          'exons_h_with_ortholog', 'exons_m', 'exons_m_with_ortholog', 'unique_boundaries']]
        rc = read('S1', 'rank_consistency')[['orthology', 'in_canonical_transcript_of_both', 'pct_same_rank',
                                            'pct_constant_offset_within_gene']]
        bst.write('Table_S1', 'Supplementary Table S1: Human-mouse exon orthology',
                  {'orthology': 'For each definition of exon orthology: genes with orthologous exons, human (h) and mouse '
                                '(m) exons and those with an ortholog, and unique orthologous exon boundaries.',
                   'rank_consistency': 'For the exon boundaries used by the alternative splicing events, in canonical '
                                       'transcripts of both species: % with the same exon rank in human and mouse, and % '
                                       'whose rank offset (human rank - mouse rank) equals the most frequent offset of '
                                       'its gene (offset 0, i.e. the same rank, or a non-zero offset shared by the gene).',
                   'constant_offset_genes': 'Genes whose event boundaries in canonical transcripts of both species all '
                                            'have the same exon rank offset (human rank - mouse rank; 0 = same rank), '
                                            'main orthology definition (id50): gene, Ensembl ID, offset, and number of '
                                            'boundaries.',
                   'excluded_events': f'The {len(excluded_events("id50"))} alternative splicing events excluded by the splice-site quality control '
                                      '(Methods 2.4): gene, event type, human junctions and the orthologous mouse '
                                      'positions of their ends, the reason (a flagged junction, an unsupported boundary '
                                      'pair, or both) and the junction reads or boundary alignment behind it.',
                   'liftover_check': 'The 65,919 ambiguous orthologous boundary pairs (Methods 2.1: the human boundary or '
                                     'its mouse partner has another annotated splice site of the same type within 30 nt): '
                                     'the human boundary projected onto mm39 (UCSC hg38ToMm39 chain), the status of the '
                                     'projection (agree, nearest to the chosen partner; disagree, nearest to another '
                                     'annotated mouse site; far, more than 30 nt from all candidates; no_lift, not '
                                     'projected), the proposed site, whether it is in the canonical transcript, and the '
                                     'decision (switch: the partner was replaced by the proposed site; keep).'},
                  {'orthology': s1, 'rank_consistency': rc,
                   'constant_offset_genes': pd.read_csv('/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/'
                                                        'orthology/constant_offset_genes_116_id50_6ds.tsv', sep='\t'),
                   'excluded_events': excluded_events('id50'),
                   'liftover_check': liftover_check()})

    def s2():
        # S2: one row per sample, the fields named in Methods 2.2
        s2 = read('S2', header=1)
        keep = ['dataset', 'species', 'GSM', 'sample_name_used', 'group_name', 'tissue_source',
                'sorting_definition_markers', 'cell_state', 'treatment_condition', 'donor_or_mouse_id', 'sex', 'age',
                'strain_or_ethnicity', 'read_length_nt', 'flagstat_mapped', 'alignment_rate_pct']
        # % of the reads (or pairs) aligned: HISAT2 overall alignment rate, or samtools flagstat 'primary mapped' %
        # for the BAMs without a HISAT2 log (identical where both exist); built from the BAMs on 2026-11-17
        ar = pd.read_csv('/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/metadata/alignment_rate.tsv', sep='\t')[['sample_name_used', 'alignment_rate_pct']]
        s2 = s2.merge(ar, on='sample_name_used', how='left')
        assert s2['alignment_rate_pct'].notna().all()
        bst.write('Table_S2', 'Supplementary Table S2: Samples',
                  'Samples used: dataset, accession, cell type group, tissue, sorting markers, cell state, treatment, donor or '
                  'mouse identity, sex, age, strain, read length, mapped reads (flagstat, including secondary alignments) '
                  'and alignment rate (% of the reads aligned by HISAT2).', {'samples': s2[[c for c in keep if c in s2.columns]]})

    def s3():
        # S3: dataset, whether used and why not
        s3 = read('S3')[['Species', 'Accession', 'Link', 'Cell types', 'Main analysis (human vs mouse)',
                         'Reason not used in the main analysis', 'Control analysis (sex, age, tissue)',
                         'Reason not used in the control analysis']]
        bst.write('Table_S3', 'Supplementary Table S3: Datasets of this study and candidate datasets',
                  'Main analysis: the GEO and BioProject queries of Methods 2.2 (published until 19 October 2026); control '
                  'analysis: search of 19 October 2026. Selection criteria in Methods 2.2.',
                  {'datasets': s3})
        tds.hyperlink(SUP + 'Table_S3.xlsx')   # clickable links, as in the full table

    def s6():
        # S6: only the sensitivity results reported in the text
        orth = read('S6', 'orthology_cutoff')[['orthology', 'cell', 'comparable', 'pct_DS', 'DS events (any cell type)']]
        ce = read('S6', 'common_events')
        ss = read('S6', 'splice_site_subset')
        ss = ss[ss['subset'].isin(['all', 'correspondence'])][['subset', 'cell', 'comparable', 'pct_DS']]
        sc = read('S6', 'single_cell_type_DS')[['DS_in_one_cell_type', 'status_in_other_cell_types', 'percent']].replace({'not testable': 'not comparable'})
        sp = read('S6', 'species_vs_mixed_splits')
        bst.write('Table_S6', 'Supplementary Table S6: Sensitivity analyses', {
            'orthology_cutoff': 'Human-mouse classification with each definition of exon orthology (id50, id70, id80: at '
                                'least 50%, 70% or 80% identity; id50_rbh: 50% identity and reciprocal best match): '
                                'comparable events and % differentially spliced (DS) per immune cell type, and the number '
                                'of events DS in at least one cell type.',
            'common_events': 'Events comparable in all 15 dataset pairs of a cell type (common_events): for each pair, '
                             'the mean max|dPSI| of the events and the Pearson r of the junction PSIs (Figure S10). '
                             'kind: HH, human-human; MM, mouse-mouse; cross, human-mouse.',
            'splice_site': 'Comparable events and % differentially spliced per cell type, among all events and among the '
                           'events with well-supported human-mouse splice-site correspondence (Methods).',
            'single_cell_type_DS': 'Events differentially spliced in only one immune cell type: their status in the '
                                   'other cell types (% of the event x cell type combinations).',
            'species_vs_mixed_splits': 'Number of differentially spliced events per cell type when the classification '
                                       'is applied to each split of the six datasets into two groups of three: the '
                                       'human-mouse split and the nine splits that mix the species.'},
                  {'orthology_cutoff': orth, 'common_events': ce, 'splice_site': ss,
                   'single_cell_type_DS': sc,
                   'species_vs_mixed_splits': sp})

    def s7():
        # S7: odds ratios and P values
        s7 = read('S7')[['outcome', 'term', 'odds_ratio', 'p']]
        bst.write('Table_S7', 'Supplementary Table S7: Effect of coverage on testability and classification',
                  'Logistic regression over event x cell type (cell type as covariate): odds ratio and P value of event '
                  'coverage (log10 reads per sample), number of junctions and number of events per gene.', {'model': s7})

    def s8():
        # S8: all the junctions of the 6,784 events (built from the event matrix, not from the LeafCutter outputs,
        # which omit the junctions LeafCutter did not test): orthologous coordinates, and one sheet per dataset pair
        # with, per cell type, the PSI of each group (mean over its samples with >= 20 JSRs in the event; as for
        # max|dPSI|), dPSI = group 2 - group 1, the LeafCutter p.adjust of the event and the JSRs of the junction
        # summed over the samples of each group
        counts = pd.read_csv(bst.ED + 'AS_clusters_value.txt', sep='\t', index_col=0)
        ids = counts.index.to_series()
        ann = pd.read_csv(bst.ED + 'classification/events_annotation.tsv', sep='\t')
        points = pd.read_csv(bst.BASE + f'orthology/unique_points_116_{bst.V}.txt', sep='\t', index_col=0)
        j = bst.junction_annotation(ids, points, ann)
        assert j['Human junction'].is_unique and j['Alternative splicing event ID'].nunique() == ids.str.rsplit(':', n=1).str[1].nunique(), len(j)
        jun = pd.read_csv(bst.ED + 'effects/junction_effects.tsv', sep='\t',
                          usecols=['intron', 'comparison', 'cell', 'group1', 'group2', 'psi1', 'psi2', 'dpsi'])
        sheets = {'junctions': j.reset_index(drop=True)}
        notes = {'junctions': 'Each junction of the alternative splicing events with its orthologous mouse junction, '
                              'exon ranks, event, gene and event type.'}
        what = ('per cell type: PSI of each group (mean over its samples with at least 20 JSRs in the event; empty if no '
                'such sample), deltaPSI (second minus first group), LeafCutter adjusted P value of the event (empty if '
                'LeafCutter did not test it) and the JSRs of the junction summed over the samples of each group.')

        def pair_sheet(root, pair, jun, cnt):
            out = j[['Human junction', 'Alternative splicing event ID', 'Human gene symbol']].copy()
            for cell in CELLS + ['Fibro']:
                d = root + f'{pair}/{cell}/'
                if not os.path.exists(d + 'groups_file.txt'):
                    continue
                grp = pd.read_csv(d + 'groups_file.txt', sep='\t', header=None, names=['sample', 'group'])
                a, b = grp['group'].unique()[:2]
                e = jun[(jun['comparison'] == pair) & (jun['cell'] == cell)].set_index('intron')
                assert len(e) and (e['group1'] == a).all() and (e['group2'] == b).all(), (pair, cell)
                sig = pd.read_csv(d + 'leafcutter_ds_cluster_significance.txt', sep='\t', usecols=['cluster', 'p.adjust'])
                padj = dict(zip(sig['cluster'], sig['p.adjust']))
                c = 'Fibroblasts' if cell == 'Fibro' else cell
                out[f'{c}_PSI_{a}'] = e['psi1'].reindex(ids.index).round(4)
                out[f'{c}_PSI_{b}'] = e['psi2'].reindex(ids.index).round(4)
                out[f'{c}_deltaPSI_{b}-{a}'] = e['dpsi'].reindex(ids.index).round(4)
                out[f'{c}_p.adjust'] = out['Alternative splicing event ID'].map(padj)
                for g in (a, b):
                    sm = grp.loc[grp['group'] == g, 'sample']
                    assert sm.isin(cnt.columns).all(), (pair, cell, g)
                    out[f'{c}_JSR_{g}'] = cnt[sm].sum(axis=1).reindex(ids.index).astype(int)
            return out.reset_index(drop=True)

        lc = bst.ED + 'leafcutter/original/'
        for pair in sorted(os.listdir(lc)):
            if os.path.isdir(lc + pair):
                sheets[pair] = pair_sheet(lc, pair, jun, counts)
                notes[pair] = f'Dataset pair {pair.replace("_", " vs ")}, ' + what
        # the sex, age and tissue control comparisons (Supplementary Note 2, Table S13)
        import confounder_outputs_116 as co
        cnt_c = pd.read_csv(bst.ED + 'AS_clusters_value_confounders.txt', sep='\t', index_col=0)
        jun_c = pd.read_csv(bst.ED + 'effects_confounders/junction_effects.tsv', sep='\t',
                            usecols=['intron', 'comparison', 'cell', 'group1', 'group2', 'psi1', 'psi2', 'dpsi'])
        for comp, label, ds in co.CONTROLS:
            sheets['control_' + comp] = pair_sheet(bst.ED + 'leafcutter/confounders/', comp, jun_c, cnt_c)
            cell = sorted(os.listdir(bst.ED + f'leafcutter/confounders/{comp}'))[0]
            order = pd.read_csv(bst.ED + f'leafcutter/confounders/{comp}/{cell}/groups_file.txt', sep='\t',
                                header=None)[1].unique()[:2]
            notes['control_' + comp] = (f'Control comparison: {label.lower()}, '
                                        f'{" vs ".join(order).replace("_", " ")} ({ds}), ' + what)
        bst.write('Table_S8', 'Supplementary Table S8: Orthologous junctions and their splicing in each dataset pair',
                  notes, sheets)

    def s9():
        # S9: the single-pair results shown in Figure S9
        s9 = read('S9')[['comparison', 'kind', 'cell', 'comparable events', '% differentially spliced',
                         '% splicing conserved']]
        s9['% inconclusive'] = (100 - s9['% differentially spliced'] - s9['% splicing conserved']).round(1)
        bst.write('Table_S9', 'Supplementary Table S9: Single dataset pairs',
                  'Per dataset pair and cell type: comparable events and % differentially spliced (LeafCutter adjusted '
                  'P <= 0.05 and max|dPSI| >= 0.1), splicing conserved (LeafCutter P > 0.1 and max|dPSI| <= 0.05) and inconclusive '
                  '(Figure S9).',
                  {'comparisons': s9})

    def s11():
        # S11: the class of each event in each cell type and in fibroblasts
        tie = 'Boundary with arbitrarily chosen partner (tie)'
        s11 = read('S11')[['Alternative splicing event', 'Gene', 'Type'] + CELLS + ['Fibroblasts (human vs mouse)', tie]]
        bst.write('Table_S11', 'Supplementary Table S11: Classification of each event',
                  'Per immune cell type: differentially spliced (DS), splicing conserved, inconclusive or not comparable (Table S10, '
                  'Methods 2.6); fibroblasts: single human-mouse pair. Boundary with arbitrarily chosen partner: human '
                  'boundaries of the event whose orthologous partner was tied with other candidates on all criteria and '
                  'was chosen as the first in genomic coordinate order (Methods 2.1), with the liftOver check of the pair '
                  '(confirmed: the human boundary lifted to mm39 lands within 2 nt of the chosen mouse partner; not '
                  'confirmed: it lands elsewhere; no liftOver: it cannot be lifted).', {'events': s11})

    def s12():
        # S12: the significant terms
        x = pd.ExcelFile(FULL + f'Table_{tn.name("S12")}.xlsx')
        sig = []
        for s in x.sheet_names:
            if s == 'coverage_check':
                continue
            d = pd.read_excel(x, s, header=2)
            d = d[d['Adjusted P-value'] <= 0.1][['Term', 'Overlap', 'Adjusted P-value']]
            sig.append(d.assign(list=s.split('_')[0], library=s.split('_', 2)[-1]))
        sig = pd.concat(sig)[['list', 'library', 'Term', 'Overlap', 'Adjusted P-value']]
        bst.write('Table_S12', 'Supplementary Table S12: Functional enrichment',
                  'Significant terms (FDR <= 0.1) of the genes with only splicing conserved events and of the genes with '
                  'only differentially spliced events.',
                  {'significant_terms': sig})

    def s13():
        # S13 (published S12): the control results of the supplementary note, in the PI's layout (TS2, 2026-11-30):
        # groups as columns, medians instead of means
        full = read('S13')
        NAMES = {'male': 'Male', 'female': 'Female', 'young': 'Young', 'old': 'Old', 'blood': 'Blood',
                 'spleen': 'Spleen', 'liver': 'Liver', 'bone marrow': 'Bone marrow'}
        AGES = {'GSE143213': ('23-35 years', '65-78 years'), 'GSE184496': ('7-11 weeks', '83-86 weeks')}

        def row(r):
            grp = dict(g.split(': ', 1) for g in r['group_samples'].split('; '))
            grp = {k.replace('_', ' '): len(v.split(', ')) for k, v in grp.items()}
            a, b = r['comparison'].split('(')[1].rstrip(')').split(' vs ')
            g1, g2 = NAMES[a], NAMES[b]
            if r['dataset'] in AGES:
                g1, g2 = f'{g1} ({AGES[r["dataset"]][0]})', f'{g2} ({AGES[r["dataset"]][1]})'
            return pd.Series({
                'Dataset': 'ENCODE¹' if r['dataset'] == 'ENCODE' else r['dataset'],
                'Species': r['comparison'].split()[0], 'Group 1': g1, 'Group 2': g2,
                'Cell type': {'CD4T': 'CD4 T', 'CD8T': 'CD8 T', 'NveB': 'B', 'NK': 'NK', 'Mono': 'Monocytes'}[r['cell_type']],
                'Replicates, group 1': grp[a], 'Replicates, group 2': grp[b],
                'Comparable events': r['common_events'], 'DS in the control (%)': r['pct_DS_control'],
                'Median max(|ΔPSI|), control': r['median_abs_dpsi_control'],
                'Median max(|ΔPSI|), human-mouse pairs': r['median_abs_dpsi_cross'],
                'Pearson r, control': r['pearson_median_control'],
                'Pearson r, human-mouse pairs': r['pearson_median_cross']})
        s13 = full.apply(row, axis=1)
        bst.write('Table_S13', 'Supplementary Table S13: Sex, age and tissue control comparisons',
                  'Human-mouse pairs: median over the nine pairs. ¹ENCODE ENCSR703ACF, ENCSR788PEE, ENCSR243UCH and '
                  'ENCSR092BBW.', {'controls': s13})

    steps = {'S1': s1, 'S2': s2, 'S3': s3, 'S6': s6, 'S8': s8, 'S9': s9, 'S11': s11, 'S12': s12, 'S13': s13}
    for n, step in steps.items():
        if only and n not in only:
            continue
        if not os.path.exists(FULL + f'Table_{tn.name(n)}.xlsx'):   # full table not built yet (e.g. a partial rerun)
            print(f'skipped Table_{n}: no full table in', FULL)
            continue
        step()


if __name__ == '__main__':
    main(sys.argv[1:] or None)
