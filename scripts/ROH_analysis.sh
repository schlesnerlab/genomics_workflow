#!/usr/bin/env bash
set -euo pipefail


# Usage: roh_analysis.sh <input.bcf> <threads> <plink_binary> <ROH_out_dir>
# /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/git_schlesnerlab/complete_workflow_publish/scripts/ROH_analysis.sh /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/regenie/results_fALS/input_data/cohort.SNP.vcf.gz 5 /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/PCA_plink/plink /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/ROH/fALS
# /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/git_schlesnerlab/complete_workflow_publish/scripts/ROH_analysis.sh /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/regenie/input_data/cohort.SNP.vcf.gz 5 /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/PCA_plink/plink /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/ROH/FTD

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

# --- paths -----------------------------------------------------------------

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

