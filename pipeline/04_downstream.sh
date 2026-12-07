#!/bin/bash
# Step 4: analyses on the classification (minutes; runs on the login / submit node):
# rank consistency, single cell type DS, NAGNAG test, control summary, revision analyses (sensitivity, enrichment;
# needs internet for the gene sets), splits of the datasets (conserved_options), all numbers (facts ->
# revision_6ds/HN7/manuscript_numbers.md), short-alignment boundary pairs.
#   bash 04_downstream.sh      Progress: ensembl116/logs/downstream.status
set -euo pipefail
P=/gpfs0/tals/projects/Analysis/human_mouse_exons/scripts/ensembl116/pipeline
VPY=$P/../.venv/bin/python
LOG=/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/logs
STATUS=$LOG/downstream.status
cd $P
: > $STATUS
step() { local name=$1; shift; echo "$(date '+%F %T') start $name" >> $STATUS
         "$@" > $LOG/downstream_$name.log 2>&1 && echo "$(date '+%F %T') done $name" >> $STATUS \
         || { echo "$(date '+%F %T') FAILED $name" >> $STATUS; exit 1; }; }
for v in id50 id70 id80 id50_rbh; do step rank_$v $VPY rank_consistency_116.py $v; done
step minor_usage $VPY minor_usage_116.py id50_6ds_anova
step single_cell $VPY single_cell_breakdown_116.py
step nagnag $VPY nagnag_test_116.py
step conf_summary $VPY confounders_116.py summary
step revision $VPY revision_analyses_116.py id50_6ds_anova
step conserved_options $VPY conserved_options_116.py
step facts $VPY facts_116.py
step short_alignment $VPY short_alignment_pairs_116.py
echo "$(date '+%F %T') COMPLETE" >> $STATUS
