#!/bin/sh

bam_folder="/gpfs0/tals/projects/Analysis/human_mouse_exons/GSE116177/bam_files"
	
NAME1=$1  	#SRR
NAME2=$2	#sample name

echo $NAME1	#name

cd $bam_folder
/gpfs0/tals/projects/software/anaconda3/envs/SRA/bin/fastq-dump.3.0.0 $NAME1
