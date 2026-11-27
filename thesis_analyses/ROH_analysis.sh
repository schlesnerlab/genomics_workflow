#!/usr/bin/env bash
set -euo pipefail


# Runs of homozygosity (ROH) as run for the thesis cohorts, outside the Snakemake workflow.
#
# Usage: ROH_analysis.sh <cohort.vcf.gz|bcf> <threads> <plink1.9_binary> <ROH_out_prefix>
#   <cohort.vcf.gz|bcf>  joint-genotyped cohort file (e.g. results/snp/cohort.SNP.vcf.gz of snakefile_snps)
#   <ROH_out_prefix>     PLINK prefix; <ROH_out_prefix>.bed/.bim/.fam are written, ROH results go to
#                        <ROH_out_prefix>/roh.hom, roh.hom.summary, ...
#
# Steps:
#   1. variant QC with bcftools (QUAL > 20; DP > 7 for SNVs, > 10 for indels; allele balance of
#      heterozygous calls > 0.15 for SNVs, > 0.20 for indels) and conversion to PLINK format
#   2. PLINK --homozyg with <ROH_out_prefix>/correct.fam, a .fam file with case/control status.
#      Create it from <ROH_out_prefix>.fam with ROH_fam_adjustment.sh after step 1; if it does not
#      exist yet, the script stops after step 1.
# Requires bcftools on the PATH.
#
# Example:
#   ROH_analysis.sh path/to/cohort.SNP.vcf.gz 5 path/to/plink path/to/ROH/fALS

bcf=$1
threads=$2
out_vcf="${bcf%.bcf}_roh_analysis.vcf.gz"
plink_binary=$3
ROH_out_dir=$4

bcftools filter \
        -i 'QUAL>20' \
        -Ov --threads "$threads" "$bcf" | \
bcftools +fill-tags -Ov -- -t TYPE | \
bcftools filter \
        --include '((TYPE="snp" & FORMAT/DP > 7) | (TYPE="indel" & FORMAT/DP > 10))' \
        -Ov --threads "$threads" | \
bcftools filter \
        --include 'COUNT(GT="het")=0 || (GT="het" & ((TYPE="snp" & (FORMAT/AD[*:1] / FORMAT/AD[*:0]) > 0.15) | (TYPE="indel" & (FORMAT/AD[*:1] / FORMAT/AD[*:0]) > 0.20)))' \
        -Oz --threads "$threads" -o "$out_vcf"

        
bcftools index -t --threads "$threads" "$out_vcf"

# 1. convert VCF → PLINK (all samples at once)
$plink_binary --make-bed \
--vcf "$out_vcf" \
        --double-id \
        --vcf-half-call 'm' \
       --out "$ROH_out_dir"

rm "$out_vcf" "$out_vcf".tbi

$plink_binary --bfile "$ROH_out_dir" \
       --fam   "$ROH_out_dir/correct.fam" \
       --homozyg \
       --homozyg-window-snp 50  --homozyg-snp 50 \
       --homozyg-kb 1500        --homozyg-gap 1000 \
       --homozyg-density 50     --homozyg-window-missing 5 \
       --homozyg-window-het 1 \
       --allow-no-sex \
       --out   "$ROH_out_dir/roh"

