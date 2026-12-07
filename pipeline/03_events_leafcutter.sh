#!/bin/bash
#$ -cwd
#$ -V
#$ -q tals.q
#$ -l hostname=sge1051
#$ -N events116
# Step 3: orthologous junctions -> alternative splicing events -> LeafCutter -> classification, all four variants.
# One cluster job on sge1051 (a submit host): it submits the LeafCutter arrays with qsub -sync y and waits.
#   qsub 03_events_leafcutter.sh
# Progress: ensembl116/logs/events.status; step logs ensembl116/logs/events_<step>.log
#   map_junctions_116.sh        orthologous junction tables of every study (junctions/<v>/)
#   build_events_6ds.py         six-dataset events (H1-H3, M1-M3, + fibroblasts) -> events/<v>_6ds/
#   qc_splice_sites_116.py      splice-site QC (near-miss junctions, unsupported boundary pairs)
#   variant_pair_jobs_6ds.py    the nine human-mouse pairs of the other variants
#   confounders_116.py          sex / age / tissue control comparisons (counts, design)
#   run_leafcutter_116.sh       LeafCutter pairs + controls; run_lcanova6_116.sh: six-group test (leafcutter_anova6_116.R)
#   effect_size_analysis.py, summarize_comparisons_116.py, classify_events_116.py, single_status_116.py
#   classify_anova_116.py       the human-mouse classification (DS / splicing conserved / inconclusive)
set -euo pipefail
P=/gpfs0/tals/projects/Analysis/human_mouse_exons/scripts/ensembl116/pipeline
E=/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116
PY=/gpfs0/tals/projects/software/anaconda3/envs/spyder-env/bin/python   # networkx
VPY=$P/../.venv/bin/python
LOG=$E/logs
STATUS=$LOG/events.status
VARIANTS=(id50 id70 id80 id50_rbh)
mkdir -p $LOG
: > $STATUS
trap 'rc=$?; [ $rc = 0 ] || echo "$(date "+%F %T") FAILED exit=$rc" >> $STATUS' EXIT
step() { local name=$1; shift; echo "$(date '+%F %T') start $name" >> $STATUS
         "$@" > $LOG/events_$name.log 2>&1; echo "$(date '+%F %T') done $name" >> $STATUS; }
cd $P

# 1. junction tables (the M3 tables are remapped by build_events_6ds.py), events, QC
rm -rf $E/m3/junctions/id50 $E/m3/junctions/id70 $E/m3/junctions/id80 $E/m3/junctions/id50_rbh
rm -f $E/m3/junctions/*_orthologs_junctions.tsv
for v in "${VARIANTS[@]}"; do
    step map_$v bash map_junctions_116.sh $v
    rm -rf $E/events/${v}_6ds
    step build_$v $PY build_events_6ds.py $v
    step qc_$v $VPY qc_splice_sites_116.py $v
    [ $v = id50 ] || step pairjobs_$v $VPY variant_pair_jobs_6ds.py $v
done
E6=$E/events/id50_6ds
A6=$E/events/id50_6ds_anova
for v in "${VARIANTS[@]}"; do rm -rf $E/events/${v}_6ds_anova/leafcutter_anova6; done
mkdir -p $A6
for name in AS_clusters_value.txt junction_presence.tsv leafcutter sample_design.tsv; do ln -sfn $E6/$name $A6/$name; done
J=$E/junctions/id50
step conf_counts $PY confounders_116.py counts \
    GSE107011:$J/GSE107011_orthologs_junctions.tsv GSE133383:$J/GSE133383_orthologs_junctions.tsv \
    GSE143213:$J/GSE143213_orthologs_junctions.tsv ENCODEB:$J/ENCODEB_orthologs_junctions.tsv \
    GSE233347:$J/GSE233347_orthologs_junctions.tsv GSE184496:$J/GSE184496_orthologs_junctions.tsv \
    GSE116177:$J/GSE116177_orthologs_junctions.tsv PRJNA797236:$J/PRJNA797236_orthologs_junctions.tsv
step conf_design $PY confounders_116.py design

# 2. LeafCutter arrays: dataset pairs (all variants), control comparisons, six-group test (4 variants x 5 cell types)
echo "$(date '+%F %T') start leafcutter" >> $STATUS
pids=()
for v in "${VARIANTS[@]}"; do
    d=$E/events/${v}_6ds/leafcutter
    qsub -sync y -N lc_$v -t 1-$(wc -l < $d/jobs.txt) run_leafcutter_116.sh $d $E/events/${v}_6ds/AS_clusters_value.txt \
        > $LOG/events_submit_$v.log 2>&1 &
    pids+=($!)
done
C=$A6/leafcutter/confounders
qsub -sync y -N lc_conf -t 1-$(wc -l < $C/jobs.txt) run_leafcutter_116.sh $C $A6/AS_clusters_value_confounders.txt \
    > $LOG/events_submit_conf.log 2>&1 &
pids+=($!)
qsub -sync y -N lc_anova6 -t 1-20 run_lcanova6_116.sh > $LOG/events_submit_anova.log 2>&1 &
pids+=($!)
for pid in "${pids[@]}"; do wait $pid || true; done
missing=0
for v in "${VARIANTS[@]}"; do
    while read -r d; do [ -s $d/leafcutter_ds_cluster_significance.txt ] || { echo "missing $d" >> $STATUS; missing=1; }; done \
        < $E/events/${v}_6ds/leafcutter/jobs.txt
    for c in CD4T CD8T NveB NK Mono; do
        [ -s $E/events/${v}_6ds_anova/leafcutter_anova6/$c.tsv ] || { echo "missing six-group $v $c" >> $STATUS; missing=1; }
    done
done
while read -r d; do [ -s $d/leafcutter_ds_cluster_significance.txt ] || { echo "missing $d" >> $STATUS; missing=1; }; done < $C/jobs.txt
[ $missing = 0 ]   # rerun the missing tasks (qsub -t <task> ...) and then the rest of this script
echo "$(date '+%F %T') done leafcutter" >> $STATUS

# 3. effect sizes, single-comparison status, classification
args=(); for d in $E6/leafcutter/original/*/; do args+=(--comparison "$(basename $d)=$d"); done
step effects $PY effect_size_analysis.py --counts $E6/AS_clusters_value.txt "${args[@]}" --out-dir $E6/effects
step summarize $PY summarize_comparisons_116.py $E6/effects
args=(); for d in $C/*/; do args+=(--comparison "$(basename $d)=$d"); done
step effects_conf $PY effect_size_analysis.py --counts $A6/AS_clusters_value_confounders.txt "${args[@]}" \
    --out-dir $E6/effects_confounders
step classify_pairs $PY classify_events_116.py id50_6ds
step single_status $VPY single_status_116.py
for v in "${VARIANTS[@]}"; do step classify_$v $VPY classify_anova_116.py ${v}_6ds; done
echo "$(date '+%F %T') COMPLETE" >> $STATUS
