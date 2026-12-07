#!/bin/bash
# Downstream analyses after the human-side boundary correction (liftover/correct_human_boundaries.py).
# The core rerun (mapping, events, LeafCutter, classification) ran in revision_6ds/HN11/work and its outputs were
# moved to ensembl116/{orthology,junctions,m3/junctions,events}; the previous state is in ensembl116/pre_humanfix_20261207.
set -euo pipefail
S=/gpfs0/tals/projects/Analysis/human_mouse_exons/scripts/ensembl116/six
VPY=$S/../.venv/bin/python
LOG=/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/logs
STATUS=$LOG/rerun_humanfix.status
cd $S
step() { local name=$1; shift; echo "$(date '+%F %T') start $name" >> $STATUS
         "$@" > $LOG/humanfix_$name.log 2>&1 && echo "$(date '+%F %T') done $name" >> $STATUS || { echo "$(date '+%F %T') FAILED $name" >> $STATUS; exit 1; }; }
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
