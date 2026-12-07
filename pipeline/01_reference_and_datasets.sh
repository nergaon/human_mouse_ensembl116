#!/bin/bash
# Step 1: reference files, sample sheets, read download / trimming / alignment / junction extraction, and the
# junction read-count (JSR) table of each study. The alignment runs one SGE task per sample; run the sections one at a
# time (they wait for the cluster). Paths: data in /gpfs0/tals/projects/Analysis/human_mouse_exons/<study>/
# (bam_files/, leafcutter_0.2.9/), the M3 studies in ensembl116/m3/<study>/.
set -euo pipefail
P=/gpfs0/tals/projects/Analysis/human_mouse_exons/scripts/ensembl116/pipeline
VPY=$P/../.venv/bin/python
BASE=/gpfs0/tals/projects/Analysis/human_mouse_exons
E=$BASE/ensembl116
cd $P
section=${1:-help}

case $section in
reference)
    # Ensembl 116 GTFs (checked against the Ensembl CHECKSUMS files), the UCSC hg38 -> mm39 liftOver chain,
    # the LeafCutter exon file and the BioMart one-to-one ortholog table (ensembl116/all/).
    # Genome FASTA / HISAT2 indexes: /gpfs0/tals/projects/data/Genomes/hg38/grch38 and .../mouse/GRCm39.
    mkdir -p $E/ref $E/liftover_check/ref
    cd $E/ref
    wget -N https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz
    wget -N https://ftp.ensembl.org/pub/release-116/gtf/mus_musculus/Mus_musculus.GRCm39.116.gtf.gz
    wget -O CHECKSUMS_h_gtf https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/CHECKSUMS
    wget -O CHECKSUMS_m_gtf https://ftp.ensembl.org/pub/release-116/gtf/mus_musculus/CHECKSUMS
    for f in Homo_sapiens.GRCh38.116.gtf.gz:h Mus_musculus.GRCm39.116.gtf.gz:m; do   # BSD sum, as in CHECKSUMS
        grep -qx "$(sum ${f%:*}) ${f%:*}" CHECKSUMS_${f#*:}_gtf || { echo "checksum mismatch ${f%:*}"; exit 1; }
    done
    wget -N -P $E/liftover_check/ref https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToMm39.over.chain.gz
    cd $P
    $VPY make_leafcutter_exon_file_116.py
    python3 get_homologous_table_116.py
    ;;
sheets)
    # sample sheets (rows are SGE task ids; new rows are only appended): immune datasets H3 / M1-M2 studies and the
    # sex / age / tissue control samples -> ensembl116/metadata/sample_sheet_new_datasets.tsv;
    # the M3 studies -> ensembl116/m3/sample_sheet_m3.tsv (kept with the data)
    $VPY make_sample_sheets.py
    $VPY add_confounder_samples_116.py
    ;;
align)
    # download (ENA / ENCODE), cutadapt (H3 and mouse immune datasets), HISAT2 2.0.5, samtools, regtools junctions
    n=$(($(wc -l < $E/metadata/sample_sheet_new_datasets.tsv) - 1))
    qsub submitter_job.sh 1 $n                                   # process_sample.sh, at most 5 at once
    m=$(($(wc -l < $E/m3/sample_sheet_m3.tsv) - 1))
    qsub -t 1-$m -tc 5 process_sample_m3.sh
    # H1 GSE60424, H2 GSE115736, GSE116177 (mouse tissue control) and the fibroblasts (E-MTAB-5919) were aligned with
    # the same HISAT2 / regtools steps by the scripts in legacy_alignment/<study>/ (execute_all_*.sh -> execute_single_*)
    ;;
jsr)
    # junction read counts per study, without clustering (leafcutter_JSR_table.py; strand ignored)
    # -> <study>/leafcutter_0.2.9/<study>_JSR_junction_counts_no_strand.tsv
    # (the M3 studies are counted by build_events_6ds.py when their table is missing)
    for s in GSE60424 GSE115736 GSE107011 GSE287527 GSE261448 GSE313371 GSE184496 PRJNA797236 GSE116177 \
             GSE133383 GSE143213 ENCODEB GSE233347; do
        cd $BASE/$s/leafcutter_0.2.9
        ls *.junc > juncfiles.txt
        python3 $P/leafcutter_JSR_table.py -j juncfiles.txt -o ${s}_JSR -l 100000 --nochromcheck -v
    done
    cd $BASE/fibroblast/E-MTAB-5919/leafcutter_0.2.9
    ls HS*.junc > juncfiles_H.txt; python3 $P/leafcutter_JSR_table.py -j juncfiles_H.txt -o E-MTAB-5919_H_JSR -l 100000 --nochromcheck -v
    ls MM*.junc > juncfiles_M.txt; python3 $P/leafcutter_JSR_table.py -j juncfiles_M.txt -o E-MTAB-5919_M_JSR -l 100000 --nochromcheck -v
    ;;
metadata)
    # sample metadata (Table S3), dataset search (Table S2), mouse dataset plan
    $VPY build_sample_metadata_116.py
    $VPY table_dataset_search_116.py
    $VPY dataset_plan_3x3_116.py
    ;;
*)
    echo "usage: 01_reference_and_datasets.sh reference|sheets|align|jsr|metadata"
    ;;
esac
