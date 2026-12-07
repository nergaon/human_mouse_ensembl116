#!/bin/bash
# Pooled human (H1+H2+H3) vs mouse (M1+M2) LeafCutter analysis: set up the output folder, design the runs and submit
# the LeafCutter arrays for every orthology variant. Run on a submit host:
#   bash submit_merge_leafcutter_116.sh [variants...]        (default: id50 id70 id80 id50_rbh)
# Output: ensembl116/merge_sample/events/<variant>/leafcutter_merge/<original|matched>/<HM|null_*>/<cell>/
# The orthologous events (AS_clusters_value.txt, shared junction tables) and the pairwise / control LeafCutter
# runs of the earlier analysis are linked read-only; nothing in ensembl116/events/ is modified.
set -eu
E116=/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116
S=/gpfs0/tals/projects/Analysis/human_mouse_exons/scripts/ensembl116/merge_sample
PY=/gpfs0/tals/projects/software/anaconda3/envs/spyder-env/bin/python
M=$E116/merge_sample
VARIANTS=${*:-id50 id70 id80 id50_rbh}
cd $S
for v in $VARIANTS; do
    OLD=$E116/events/$v; NEW=$M/events/$v
    mkdir -p $NEW/classification $NEW/revision
    for f in AS_clusters_value.txt AS_clusters_value_confounders.txt junction_presence.tsv shared_junctions_cluster_all.tsv \
             shared_junctions_filtered.tsv effects effects_confounders leafcutter; do
        [ -e $OLD/$f ] && [ ! -L $NEW/$f ] && ln -s $OLD/$f $NEW/$f
    done
    rm -rf $NEW/leafcutter_merge; mkdir -p $NEW/leafcutter_merge
    $PY merge_design_116.py --counts $NEW/AS_clusters_value.txt --out-dir $NEW/leafcutter_merge
    n=$(wc -l < $NEW/leafcutter_merge/jobs.txt)
    qsub -N lcm_$v -t 1-$n run_leafcutter_116.sh $NEW/leafcutter_merge $NEW/AS_clusters_value.txt
done
