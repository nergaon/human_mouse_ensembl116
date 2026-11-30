#!/bin/bash
#$ -cwd
#$ -V
#$ -q tals.q
#$ -l hostname=sge1051
#$ -N rerun_mon
#$ -o /gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/logs/
#$ -e /gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/logs/
# Rerun with H3 = GSE107011 (Monaco et al. 2019) instead of GSE118165, and splicing conserved = TOST (90% CI of the
# human-mouse dPSI within +-0.05) (user, 2026-11-30). Orthologous junction tables are unchanged (no remapping).
# Events + QC (4 variants), LeafCutter: 15 pairs + FH-FM (id50), 9 human-mouse pairs (other variants), controls,
# six-group test; effects, classification and downstream analyses. Figures, tables and text are rebuilt afterwards.
#   qsub six/rerun_monaco_6ds.sh
# Progress: ensembl116/logs/rerun_monaco.status; step logs rerunMon_<step>.log. Previous state: ensembl116/pre_monaco_20261130/
set -u
BASE=/gpfs0/tals/projects/Analysis/human_mouse_exons
E=$BASE/ensembl116
S=$BASE/scripts/ensembl116
PY=/gpfs0/tals/projects/software/anaconda3/envs/spyder-env/bin/python   # networkx (as in rerun_liftover_6ds.sh)
[ -x $PY ] || PY=$S/.venv/bin/python
VPY=$S/.venv/bin/python
STATUS=$E/logs/rerun_monaco.status
VARIANTS="id50 id70 id80 id50_rbh"
E6=$E/events/id50_6ds
A6=$E/events/id50_6ds_anova
: > $STATUS
step() { local name=$1; shift; echo "$(date '+%F %T') start $name" >> $STATUS
         "$@" > $E/logs/rerunMon_$name.log 2>&1; echo "$(date '+%F %T') exit $? $name" >> $STATUS; }
wait_jobs() { sleep 30; while qstat -u nergaon | awk 'NR>2{print $3}' | grep -q "^$1"; do sleep 60; done; }
lc_failed() { local i=0; while read d; do i=$((i+1)); [ -s $d/leafcutter_ds_cluster_significance.txt ] || echo $i; done < $1; }
lca_missing() { local i=0; for v in $VARIANTS; do for c in CD4T CD8T NveB NK Mono; do i=$((i+1))
            f=$E/events/${v}_6ds_anova/leafcutter_anova6/$c.tsv
            [ -s $f ] && [ $(wc -l < $f) -gt 1000 ] || echo $i; done; done; }

# 1. events and splice-site QC
cd $S/six
for v in $VARIANTS; do
    rm -rf $E/events/${v}_6ds
    step build_$v $PY build_events_6ds.py $v
    step qc_$v $VPY qc_splice_sites_116.py $v
    [ $v != id50 ] && step pairjobs_$v $VPY variant_pair_jobs_6ds.py $v
done

# 2. LeafCutter: pairs (all variants), controls, six-group test
L=$E6/leafcutter
qsub -N lcm_main -t 1-$(wc -l < $L/jobs.txt) $S/run_leafcutter_116.sh $L $E6/AS_clusters_value.txt >> $STATUS
for v in id70 id80 id50_rbh; do
    Lv=$E/events/${v}_6ds/leafcutter
    qsub -N lcm_$v -t 1-$(wc -l < $Lv/jobs.txt) $S/run_leafcutter_116.sh $Lv $E/events/${v}_6ds/AS_clusters_value.txt >> $STATUS
done
for v in $VARIANTS; do rm -rf $E/events/${v}_6ds_anova/leafcutter_anova6; done
qsub -N lcm_a6 -t 1-20 run_lcanova6_116.sh >> $STATUS
J=$E/junctions/id50
step conf_counts $PY confounders_116.py counts GSE107011:$J/GSE107011_orthologs_junctions.tsv \
    GSE133383:$J/GSE133383_orthologs_junctions.tsv GSE143213:$J/GSE143213_orthologs_junctions.tsv \
    ENCODEB:$J/ENCODEB_orthologs_junctions.tsv GSE233347:$J/GSE233347_orthologs_junctions.tsv \
    GSE184496:$J/GSE184496_orthologs_junctions.tsv GSE116177:$J/GSE116177_orthologs_junctions.tsv \
    PRJNA797236:$J/PRJNA797236_orthologs_junctions.tsv
step conf_design $PY confounders_116.py design
C=$A6/leafcutter/confounders
qsub -N lcm_conf -t 1-$(wc -l < $C/jobs.txt) $S/run_leafcutter_116.sh $C/ $A6/AS_clusters_value_confounders.txt >> $STATUS
wait_jobs lcm_
# resubmit failed tasks once
for t in $(lc_failed $L/jobs.txt); do qsub -N lcmr -t $t $S/run_leafcutter_116.sh $L $E6/AS_clusters_value.txt >> $STATUS; done
for v in id70 id80 id50_rbh; do Lv=$E/events/${v}_6ds/leafcutter
    for t in $(lc_failed $Lv/jobs.txt); do qsub -N lcmr -t $t $S/run_leafcutter_116.sh $Lv $E/events/${v}_6ds/AS_clusters_value.txt >> $STATUS; done; done
for t in $(lc_failed $C/jobs.txt); do qsub -N lcmr -t $t $S/run_leafcutter_116.sh $C/ $A6/AS_clusters_value_confounders.txt >> $STATUS; done
for t in $(lca_missing); do qsub -N lcmr -t $t run_lcanova6_116.sh >> $STATUS; done
wait_jobs lcmr
echo "missing: main $(lc_failed $L/jobs.txt | wc -l), controls $(lc_failed $C/jobs.txt | wc -l), six-group $(lca_missing | wc -l)" >> $STATUS
for v in id70 id80 id50_rbh; do echo "missing $v pairs: $(lc_failed $E/events/${v}_6ds/leafcutter/jobs.txt | wc -l)" >> $STATUS; done

# 3. effect sizes, per-comparison status, classification
cd $S
args=(); for d in $L/original/*/; do args+=(--comparison "$(basename $d)=$d"); done
step effects bash -c "python3 effect_size_analysis.py --counts $E6/AS_clusters_value.txt ${args[*]} --out-dir $E6/effects && python3 summarize_comparisons_116.py $E6/effects"
cargs=(); for d in $C/*/; do cargs+=(--comparison "$(basename $d)=$d"); done
step effects_conf python3 effect_size_analysis.py --counts $A6/AS_clusters_value_confounders.txt "${cargs[@]}" --out-dir $E6/effects_confounders
step classify_events $PY classify_events_116.py id50_6ds
cd $S/six
step single_status $VPY single_status_116.py
for v in $VARIANTS; do step classify_$v $VPY classify_anova_116.py ${v}_6ds; done

# 4. downstream analyses
step minor_usage $VPY minor_usage_116.py id50_6ds_anova
step single_cell $VPY single_cell_breakdown_116.py
step nagnag $VPY nagnag_test_116.py
step conf_summary $VPY confounders_116.py summary
step revision $VPY revision_analyses_116.py id50_6ds_anova
step conserved_options $VPY conserved_options_116.py
step facts $VPY facts_116.py
echo "$(date '+%F %T') done" >> $STATUS
