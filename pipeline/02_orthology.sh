#!/bin/bash
#$ -cwd
#$ -V
#$ -q tals.q
#$ -pe shared 32
#$ -N orthology116
# Step 2: human-mouse exon orthology and orthologous boundary pairs (Ensembl 116), all four variants.
#   1. exon_orthology_116.py        exon pairs of the one-to-one ortholog genes  -> orthology/exon_pairs_116.tsv ...
#   2. orthology_points_116.py      mutual-best boundary pairs                   -> orthology/unique_points_116_<v>.txt
#   3. liftover_boundaries.py       mouse-side liftOver rule (copy kept as unique_points_116_<v>_mutual_best.txt)
#   4. fix_labels.py                exon labels of the switched pairs
#   5. correct_human_boundaries.py  human-side liftOver rule (decisions in liftover_check/human_side/)
#   qsub 02_orthology.sh            (SKIP_EXONS=1: start from the existing exon pairs; E116=<dir>: other output base)
set -euo pipefail
P=/gpfs0/tals/projects/Analysis/human_mouse_exons/scripts/ensembl116/pipeline
VPY=$P/../.venv/bin/python
E=${E116:-/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/}
export E116=$E
O=$E/orthology
cd $P
[ "${SKIP_EXONS:-0}" = 1 ] || python3 exon_orthology_116.py --threads ${NSLOTS:-32}
$VPY orthology_points_116.py
for v in id50 id70 id80 id50_rbh; do
    cp $O/unique_points_116_$v.txt $O/unique_points_116_${v}_mutual_best.txt
    $VPY liftover_boundaries.py $v
    d=$E/liftover_check/; [ $v = id50 ] || d=$d$v/
    cp $d/unique_points_116_${v}_liftover.txt $O/unique_points_116_$v.txt
done
$VPY fix_labels.py
$VPY correct_human_boundaries.py
echo "orthology done"
