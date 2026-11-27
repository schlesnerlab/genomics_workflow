#!/usr/bin/env bash
# Screening of the cases for potentially disease-explaining SNVs/InDels (thesis Section 2.2.1;
# Tables 2, 3 and 5).
#
# 1. The genes of the ALS/FTD gene list (als_ftd_genes.txt, thesis Table S5) are taken from the
#    GENCODE v45 gene BED and extended by <extension_bp> on both sides with awk (default 100 kb).
# 2. The cohort-level DeepVariant/GLnexus call set is intersected with these intervals
#    (bedtools intersect).
# 3. The variants are annotated with VEP 109 in offline mode with the GRCh38 cache: global gnomAD
#    genome allele frequencies (--af_gnomadg), the variant class (--variant_class) and CADD scores
#    (--plugin CADD).
# The annotated VCF is the starting point of the manual review; candidate variants were passed to
# the clinical collaborators for interpretation.
#
# Usage: disease_gene_screening.sh <cohort.vcf.gz> <genes.txt> <genes.bed> <reference.fasta> \
#            <vep_cache_dir> <cadd_snv.tsv.gz> <cadd_indel.tsv.gz> <out_prefix> [extension_bp] [threads]
#   <cohort.vcf.gz>   cohort SNVs/InDels of the cases (results_case/variant_calling/SNP/deepvariant/
#                     cohort.SNP.vcf.gz of snakefile_main)
#   <genes.txt>       gene symbols, one per line (als_ftd_genes.txt)
#   <genes.bed>       GENCODE v45 gene coordinates (references/genes.bed, see the main README)
#   <vep_cache_dir>   VEP cache folder (release 109, GRCh38) with the plugins in <vep_cache_dir>/Plugins
#   <cadd_*.tsv.gz>   CADD score files for SNVs and InDels (as used by the VEP CADD plugin)
#   <out_prefix>      writes <out_prefix>.genes.bed, <out_prefix>.vcf.gz and <out_prefix>.vep.vcf.gz
# Requires awk, bedtools (2.30.0), bgzip/tabix and vep (release 109) on the PATH.
#
# Example:
#   bash disease_gene_screening.sh path/to/results_case/variant_calling/SNP/deepvariant/cohort.SNP.vcf.gz \
#       als_ftd_genes.txt ../references/genes.bed path/to/Homo_sapiens_assembly38.fasta \
#       path/to/.vep path/to/whole_genome_SNVs.tsv.gz path/to/gnomad.genomes.r4.0.indel.tsv.gz \
#       screening/cases
set -euo pipefail

if [[ $# -lt 8 ]]; then
    echo "Usage: $0 <cohort.vcf.gz> <genes.txt> <genes.bed> <reference.fasta> <vep_cache_dir> <cadd_snv.tsv.gz> <cadd_indel.tsv.gz> <out_prefix> [extension_bp] [threads]" >&2
    exit 1
fi

vcf=$1
gene_list=$2
genes_bed=$3
fasta=$4
vep_cache=$5
cadd_snv=$6
cadd_indel=$7
out=$8
extension=${9:-100000}
threads=${10:-5}

mkdir -p "$(dirname "$out")"

# 1. gene intervals +/- extension (start clipped at 0)
awk -v ext="$extension" 'BEGIN { OFS = "\t" }
     NR == FNR { keep[$1] = 1; next }
     ($4 in keep) { start = $2 - ext; if (start < 0) start = 0; print $1, start, $3 + ext, $4 }' \
    "$gene_list" "$genes_bed" > "$out.genes.bed"
echo "Gene intervals: $(wc -l < "$out.genes.bed") (genes in list: $(grep -c . "$gene_list"))"

# 2. variants within the intervals
bedtools intersect -header -wa -a "$vcf" -b "$out.genes.bed" | bgzip -c > "$out.vcf.gz"
tabix -p vcf "$out.vcf.gz"

# 3. VEP annotation
vep -i "$out.vcf.gz" -o "$out.vep.vcf" --vcf --fasta "$fasta" --species homo_sapiens --assembly GRCh38 \
    --offline --cache --cache_version 109 --dir_cache "$vep_cache" --dir_plugins "$vep_cache/Plugins" \
    --af_gnomadg --variant_class \
    --plugin CADD,snv="$cadd_snv",indels="$cadd_indel" \
    --fork "$threads" --no_stats --force_overwrite
bgzip -f "$out.vep.vcf"
tabix -p vcf "$out.vep.vcf.gz"
