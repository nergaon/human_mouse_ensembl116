#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
split paired fastq file to 2 file, each contain single read
"""
import re

def split_fastq(input_file, output_file1, output_file2, read_len):
    with open(input_file, 'r') as f:
        with open(output_file1, 'w') as f1:
            with open(output_file2, 'w') as f2:
                while True:
                    # Read four lines at a time (one read)
                    read_header = f.readline().strip()
                    if not read_header:
                        break  # End of file
                    # Replace pattern "length=\d+" with "length=100"
                    new_len = "length=" + str(read_len)
                    read_header = re.sub(r"length=\d+", new_len, read_header)
                    read_sequence = f.readline().strip()
                    read_plus = f.readline().strip()
                    read_plus = re.sub(r"length=\d+", new_len, read_plus)
                    read_quality = f.readline().strip()

                    # Write the first 100bp of the read to output_file1
                    f1.write(f"{read_header}\n{read_sequence[:100]}\n{read_plus}\n{read_quality[:100]}\n")

                    # Write the rest of the read to output_file2
                    f2.write(f"{read_header}\n{read_sequence[100:]}\n{read_plus}\n{read_quality[100:]}\n")

def main():
    dir = "/gpfs0/tals/projects/Analysis/human_mouse_exons/GSE116177/bam_files/"
    read_len = 100 #the length of each read
    #fastq_files = ['EffCD4T-1','EffCD4T-2','MemCD4T-1','MemCD4T-2','NveCD4T-1','NveCD4T-2','MemCD8T-1','MemCD8T-2','NveCd8T-1','NveCd8T-2','NeutPB-3','NeutPB-4','NK-1','NK-2']
    fastq_files = ['MemCD8T-2','NveCd8T-1','NveCd8T-2','NeutPB-3','NeutPB-4','NK-1','NK-2']
    for fastq in fastq_files:
        print(fastq)
        input_file = dir + fastq + ".fastq"
        output_file1 = dir + fastq + "_R1.fastq"
        output_file2 = dir + fastq + "_R2.fastq"
        split_fastq(input_file, output_file1, output_file2, read_len)
    
    return
          
if __name__ == "__main__":
      main() 
