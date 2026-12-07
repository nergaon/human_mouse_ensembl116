#!/bin/bash
# Effect sizes / equivalence of the pooled human-mouse comparison, its nine mixed-species null splits and the matched
# sample set for one variant:
#   run_effects_merge_116.sh id50
# Output: ensembl116/merge_sample/events/<variant>/effects_merge/ (event_effects.tsv, junction_effects.tsv, psi_correlations.tsv)
set -euo pipefail
E=/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/merge_sample/events/$1
cd /gpfs0/tals/projects/Analysis/human_mouse_exons/scripts/ensembl116/merge_sample
args=()
for d in $E/leafcutter_merge/original/*/; do args+=(--comparison "$(basename $d)=$d"); done
for d in $E/leafcutter_merge/matched/*/; do args+=(--comparison "matched_$(basename $d)=$d"); done
python3 effect_size_analysis.py --counts $E/AS_clusters_value.txt "${args[@]}" --out-dir $E/effects_merge > $E/effects_merge.log 2>&1
