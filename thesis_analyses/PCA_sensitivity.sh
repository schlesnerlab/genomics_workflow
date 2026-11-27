#!/usr/bin/env bash
# PCA sensitivity check without the ancestry outliers (thesis Section 2.2.1; Figure 2B).
#
# Removes the outliers flagged by PCA.R from the cohort VCF and recomputes the top ten principal
# components with PLINK 1.9 (--pca 10 var-wts, half-calls set to missing).
#
# Usage: PCA_sensitivity.sh <cohort.vcf.gz> <outliers.txt> <plink1.9> <out_dir> [threads]
#   <cohort.vcf.gz>  joint cohort VCF of cases and controls; sample names must match <outliers.txt>
#   <outliers.txt>   one sample name per line (first column of outliers.tsv written by PCA.R,
#                    without the header)
#   <plink1.9>       PLINK 1.9 binary (the thesis run used v1.90b7.2)
#   <out_dir>        output folder; the PCA is written as <out_dir>/pca_results.eigenvec/.eigenval,
#                    so `Rscript PCA.R <out_dir> <case_label> <plot_dir>` plots it
#   [threads]        default 4
# Requires bcftools on the PATH.
#
# Example:
#   tail -n +2 pca_fALS/outliers.tsv | cut -f1 > pca_fALS/outliers.txt
#   bash PCA_sensitivity.sh path/to/cohort.vcf.gz pca_fALS/outliers.txt path/to/plink pca_fALS_wo_outliers
set -euo pipefail

if [[ $# -lt 4 ]]; then
    echo "Usage: $0 <cohort.vcf.gz> <outliers.txt> <plink1.9> <out_dir> [threads]" >&2
    exit 1
fi

vcf=$1
outliers=$2
plink=$3
out_dir=$4
threads=${5:-4}

mkdir -p "$out_dir"
filtered_vcf="$out_dir/cohort_wo_outliers.vcf.gz"

bcftools view --threads "$threads" -S "^$outliers" --force-samples -Oz -o "$filtered_vcf" "$vcf"

"$plink" --vcf "$filtered_vcf" --vcf-half-call missing --pca 10 var-wts \
    --threads "$threads" --out "$out_dir/pca_results"
