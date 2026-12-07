#!/bin/sh
#/gpfs0/tals/projects/Analysis/human_mouse_exons/scripts/E-MTAB-5919->qsub -cwd -V -q tals.q leafcutter_JSR.sh
#activate conda env
#source /gpfs0/tals/projects/software/anaconda3/etc/profile.d/conda.sh
#conda activate leafcutter

leafcutter_folder="/gpfs0/tals/projects/Analysis/human_mouse_exons/fibroblast/E-MTAB-5919/leafcutter_0.2.9/"

#count JSR for each junction, without clustering 
cd $leafcutter_folder
#human
#ls HS*.junc > juncfiles_H.txt
#python /gpfs0/tals/projects/Analysis/human_mouse_exons/scripts/ensembl116/pipeline/leafcutter_JSR_table.py -j juncfiles_H.txt -o E-MTAB-5919_H_JSR -l 100000 --nochromcheck -v
#mouse
ls MM*.junc > juncfiles_M.txt
python /gpfs0/tals/projects/Analysis/human_mouse_exons/scripts/ensembl116/pipeline/leafcutter_JSR_table.py -j juncfiles_M.txt -o E-MTAB-5919_M_JSR -l 100000 --nochromcheck -v  
#leafcutter_cluster_regtools.py
#-j, --juncfiles, text file with all junction files to be processed
#-o, --outprefix, output prefix (default leafcutter))
#-q, --quiet,don't print status messages to stdout (default=True)
#-r, --rundir, write to directory (default ./))
#-l, --maxintronlen, maximum intron length in bp (default 100,000bp)
#-m, --minclureads, minimum reads in a cluster (default 30 reads)
#-p, --mincluratio, minimum fraction of reads in a cluster that support a junction (default 0.001)
#-c, --cluster, refined cluster file when clusters are already made, (default = None)
#-k, --nochromcheck, Don't check that the chromosomes are well formated e.g. chr1, chr2, ..., or 1, 2, ..., (default = False)
#-C, --includeconst, also include constitutive introns, (default = False)
