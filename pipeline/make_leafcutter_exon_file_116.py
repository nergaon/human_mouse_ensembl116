#!/usr/bin/env python3
"""
LeafCutter exon file (chr, start, end, strand, gene_name) from the Ensembl 116 human GTF, used by leafcutter_ds.R
(--exon_file) to label the clusters with genes: every exon feature, 'chr' prefix (MT -> chrM), gene_name (gene_id when the gene has
no name), unique rows in GTF order.
Input:  ensembl116/ref/Homo_sapiens.GRCh38.116.gtf.gz   Output: ensembl116/ref/ensembl116_human_exons_leafcutter.txt.gz
"""
import gzip
import re
import sys

REF = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/ref/'
GTF = REF + 'Homo_sapiens.GRCh38.116.gtf.gz'
OUT = sys.argv[1] if len(sys.argv) > 1 else REF + 'ensembl116_human_exons_leafcutter.txt.gz'


def main():
    seen = set()
    with gzip.open(GTF, 'rt') as f, gzip.open(OUT, 'wt') as out:
        out.write('chr\tstart\tend\tstrand\tgene_name\n')
        for line in f:
            if line.startswith('#'):
                continue
            c = line.rstrip('\n').split('\t')
            if c[2] != 'exon':
                continue
            name = re.search(r'gene_name "([^"]+)"', c[8]) or re.search(r'gene_id "([^"]+)"', c[8])
            row = ('chrM' if c[0] == 'MT' else 'chr' + c[0], c[3], c[4], c[6], name.group(1))
            if row not in seen:
                seen.add(row)
                out.write('\t'.join(row) + '\n')


if __name__ == '__main__':
    main()
