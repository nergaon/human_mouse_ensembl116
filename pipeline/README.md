# Human-mouse splicing in immune cells: six-dataset pipeline (Ensembl 116)

All the scripts needed to reproduce the analysis, from the raw reads to the tables, figures and
tracked-change manuscript of revision HN11, are in this folder. Run the five numbered drivers in order.
Earlier script versions (six/, anova/, separation/, merge_sample/, liftover/, root copies) are kept in git
history only.

Paths: data `/gpfs0/tals/projects/Analysis/human_mouse_exons/<study>/`; results
`/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/` (below: `ensembl116/`).

| Step | Driver | How to run | Main outputs |
|---|---|---|---|
| 1 | `01_reference_and_datasets.sh <section>` | sections one at a time: `reference`, `sheets`, `align`, `jsr`, `metadata` | `ensembl116/ref/`, `all/`, `metadata/`, `m3/`, `<study>/leafcutter_0.2.9/*_JSR_junction_counts_no_strand.tsv` |
| 2 | `02_orthology.sh` | `qsub 02_orthology.sh` (`SKIP_EXONS=1` reuses the exon pairs) | `ensembl116/orthology/`, `liftover_check/human_side/` |
| 3 | `03_events_leafcutter.sh` | `qsub 03_events_leafcutter.sh` (runs on sge1051, submits the LeafCutter arrays and waits) | `ensembl116/junctions/<v>/`, `events/<v>_6ds/`, `events/<v>_6ds_anova/`; progress `logs/events.status` |
| 4 | `04_downstream.sh` | `bash 04_downstream.sh` (needs internet for the enrichment gene sets) | `events/<v>_6ds_anova/revision/`, `revision_6ds/HN7/manuscript_numbers.md`; progress `logs/downstream.status` |
| 5 | `05_figures_tables_text.sh` | `bash 05_figures_tables_text.sh` | `revision_6ds/HN11/figures/`, `tables/`, `*_tracked.docx` |

Variants `<v>`: `id50` (main), `id70`, `id80`, `id50_rbh` (orthology sensitivity).

## Step 1: reference and datasets
- `reference`: Ensembl 116 GTFs (checked against CHECKSUMS), UCSC hg38ToMm39 chain, LeafCutter exon file
  (`make_leafcutter_exon_file_116.py`), one-to-one orthologs (`get_homologous_table_116.py`).
- `sheets`: sample sheets (`make_sample_sheets.py`, `add_confounder_samples_116.py`). The M3 sheet
  (`ensembl116/m3/sample_sheet_m3.tsv`) is stored with the data.
- `align`: download, cutadapt, HISAT2, samtools and regtools junctions, one SGE task per sample
  (`submitter_job.sh` → `process_sample.sh`; `process_sample_m3.sh`).
  H1 GSE60424, H2 GSE115736, GSE116177 and the fibroblasts (E-MTAB-5919) were aligned earlier with the same steps.
  Their scripts are in `legacy_alignment/<study>/` (`execute_all_*.sh` → `execute_single_*.sh`).
- `jsr`: junction read-count table of each study (`leafcutter_JSR_table.py`).
- `metadata`: sample metadata (Table S3), dataset search (Table S2), mouse dataset plan.

## Step 2: orthology
1. `exon_orthology_116.py`
2. `orthology_points_116.py` (mutual-best boundary pairs)
3. `liftover_boundaries.py`: the mouse-side liftOver rule. The mutual-best file is kept as
   `unique_points_116_<v>_mutual_best.txt`.
4. `fix_labels.py`
5. `correct_human_boundaries.py`: the human-side liftOver rule.

## Step 3: events, LeafCutter and classification
1. `map_junctions_116.sh`
2. `build_events_6ds.py`
3. `qc_splice_sites_116.py`
4. `variant_pair_jobs_6ds.py`
5. `confounders_116.py`
6. LeafCutter:
   - pairs and controls: `run_leafcutter_116.sh`
   - six-group test: `run_lcanova6_116.sh` → `leafcutter_anova6_116.R`
7. `effect_size_analysis.py`
8. `summarize_comparisons_116.py`
9. `classify_events_116.py`
10. `single_status_116.py`
11. `classify_anova_116.py`: the final classification, DS / splicing conserved / inconclusive. It imports
    `pairwise_p_116.py` for the raw pairwise LeafCutter P values.

## Step 5: manuscript text
`hn11_docx_116.py` and `hn11_supp_docx_116.py` write tracked changes onto two base files:
- the PI's HN11 manuscript;
- the HN9 Supplementary Material.

Their "old" numbers come from `ensembl116/pre_humanfix_20261207/` (`hn11_numbers_116.py`).
The tracked-change engine is `tracked_docx_116.py`, the Word styling is `docx_style_116.py`, and the
helper that accepts earlier changes is `accept_tracked_116.py`.

## Python environments
- `../.venv/bin/python` (`$VPY`): pandas, lxml, openpyxl, python-docx, gseapy, matplotlib. Used by most steps.
- `/gpfs0/tals/projects/software/anaconda3/envs/spyder-env/bin/python`: networkx. Used by map/build events,
  effect sizes and confounders (step 3).
- R with leafcutter for the LeafCutter steps.

## Checks done on 2026-12-07
- **Step 2:** rerun in a separate folder. The unique points of all four variants and the human-side decisions
  were identical to the files in use.
- **Step 4:** 44 of 50 outputs were identical. The 6 enrichment tables differed only in the order of genes
  within the Genes column.
- **Step 5:** Tables S1–S9, S11–S12 and both documents (document.xml) were identical. Table S10 (enrichment)
  differed only in that gene order.
