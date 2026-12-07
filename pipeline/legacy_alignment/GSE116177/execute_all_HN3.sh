#!/bin/sh
#download fasta or align to the genome
#download fasta: qsub -cwd -V -q tals.q execute_all_HN3.sh /gpfs0/tals/projects/Analysis/human_mouse_exons/GSE116177/bam_files/srr_names.txt
#alignemt:       qsub -cwd -V -q tals.q execute_all_HN3.sh /gpfs0/tals/projects/Analysis/human_mouse_exons/GSE116177/bam_files/srr_names_alignment.txt
#parameters_file_name - text file with input names. Begin at first line (no headers, etc.)

bam_folder="/gpfs0/tals/projects/Analysis/human_mouse_exons/GSE116177/bam_files/"
#remove the list and programs from the previous run
rm -f $bam_folder/*bam*
rm -f sample*
rm -f $bam_folder/flagStat.txt

i=0
arg2="hadas"
mergeCom=$bam_folder$arg2"_merge.sh"
while IFS='' read -r line || [[ -n "$line" ]];
	do
	#r=$(qstat -u nergaon|wc -l)
	#while [ $r -ge 390 ]; #if i have more than 390 jobs the program will run only 390 and wait. ge-greater or equal
	#do
	#	r     =$(qstat -u nergaon|wc -l)
	#	sleep 30
	#done
	arrIN=(${line//,/ })
	arg1=${arrIN[0]/$'\r'/}			#SRR
	arg2_new=${arrIN[1]/$'\r'/}			#name 
  arg3=${arrIN[2]/$'\r'/}			#pair or single read
	echo $arg1 $arg2_new $arg3 
	#qsub -cwd -V -q tals.q execute_single_fastq_HN1.sh $arg1 $arg2 #download fastq
	qsub -cwd -V -q tals.q execute_single_bam_junc_HN1.sh $arg1 $arg2_new $arg3 #create bam and junc files
	#create the programs that merge the 2 fastq
	#if [ "$arg2" == "$arg2_new" ]    
	#	then
	#		mergeBam=$bam_folder$arg1".fastq"
  #    echo -n $mergeBam " ">> $mergeCom
	#else 
  #    echo "> $arg2.fastq" >> $mergeCom 
	#		mergeCom=$bam_folder$arg2_new"_merge.sh"
	#		mergeBam=$bam_folder$arg1".fastq"
	#		echo -n "cat" $mergeBam " "> $mergeCom
	#		arg2=$arg2_new
	#fi
	
	let i=$i+1
done < "$1"
