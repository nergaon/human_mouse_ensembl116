#!/bin/sh
#COMMAND: qsub -cwd -V -q tals.q execute_all_human_HN2.sh /gpfs0/tals/projects/Analysis/human_mouse_exons/fibroblast/E-MTAB-5919/bam_files/srr_names_mouse.txt
#parameters_file_name - text file with input names. Begin at first line (no headers, etc.)

bam_folder="/gpfs0/tals/projects/Analysis/human_mouse_exons/fibroblast/E-MTAB-5919/bam_files/"
#remove the list and programs from the previous run
rm -f $bam_folder/*bam*
rm -f sample*
rm -f $bam_folder/flagStat.txt
i=0
arg2="hadas"
while IFS='' read -r line || [[ -n "$line" ]];
	do
	#r=$(qstat -u nergaon|wc -l)
	#while [ $r -ge 390 ]; #if i have more than 390 jobs the program will run only 390 and wait. ge-greater or equal
	#do
	#	r     =$(qstat -u nergaon|wc -l)
	#	sleep 30
	#done
	arrIN=(${line//,/ })
	arg1=${arrIN[0]/$'\r'/}			#fasta folder
	arg2=${arrIN[1]/$'\r'/}			#name 
	arg3=${arrIN[2]/$'\r'/}			#fastq_R1
	arg4=${arrIN[3]/$'\r'/}			#fsatq_R2
	echo $arg1
	qsub -cwd -V -q tals.q execute_single_bam_junc_mouse_HN1.sh $arg2 $arg3 $arg4 #create bam and junc files
	
	let i=$i+1
done < "$1"
