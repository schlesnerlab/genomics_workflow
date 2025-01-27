#!/bin/bash

samtools depth -r $1 -a --reference /hpc/gpfs2/home/u/frajonas/references_hg38/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta $2 | cut -f 3 