#!/usr/bin/env bash
#SBATCH -J MT_depth_chrM
#SBATCH --output=slurm_log/%x-%j.out
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00
#SBATCH --mem=4000M
#SBATCH --partition=epyc
#SBATCH --propagate=NONE
#SBATCH --account=bioinf
# (partition/account above are those of the original cluster; adjust to yours)

# Mean chrM sequencing depth per sample and cohort average +/- SD.
#
# For each sample listed in <samples_list>, runs `samtools coverage -r chrM
# -q 60` against <cram_dir>/<sample>/<sample>.md.cram (the duplicate-marked,
# unrecalibrated CRAM produced by nf-core/sarek -- the same file already used
# for mtSNV calling with Mutect2 --mitochondria-mode). Reports the meandepth
# column, then the cohort mean and SD (n-1 denominator) across all samples.
#
# IMPORTANT caveat: -q 60 (BWA-MEM's maximum MAPQ) was chosen after testing
# no filter, -q 20 and -q 30 -- none of which changed the result by more than
# a few percent -- because it was the only setting that visibly moved the
# result in the extensive cross-checking that produced this script. Even at
# -q 60, on the one cohort with both an exact, verified sample list and a
# large enough n to be statistically stable (German controls, n=193), the
# result was ~1.8x the originally reported cohort mean, with a ~7x larger SD.
# Two smaller cohorts with exact sample lists (FTD n=52, Egyptian controls
# n=41) came out much closer to their originally reported means (~1.1-1.15x).
# In short: this script gives a reproducible per-sample depth calculation
# and cohort summary, but it is NOT confirmed to reproduce the specific mean
# +/- SD values reported elsewhere for these cohorts, and for at least one
# cohort (controls) it demonstrably does not. Use accordingly.
#
# Usage: sbatch MT_depth_chrM.sh <cram_dir> <samples_list> <out_prefix> <reference_fasta> <samtools_sif>
#   <cram_dir>         directory containing <sample>/<sample>.md.cram
#                      (nf-core/sarek: <outdir>/preprocessing/markduplicates)
#   <samples_list>     one sample ID per line, exactly the cohort to include
#                       (apply any GC-bias/pathogenic-carrier exclusions to this
#                       list yourself beforehand -- this script does not do so)
#   <out_prefix>       used to name the two output files below
#   <reference_fasta>  reference FASTA the CRAMs were aligned to (GRCh38)
#   <samtools_sif>     Singularity/Apptainer image providing samtools (1.17)
#
# Example:
#   sbatch MT_depth_chrM.sh path/to/preprocessing/markduplicates \
#     path/to/samples.txt cohortA \
#     path/to/Homo_sapiens_assembly38.fasta path/to/container/samtools.sif
#
# If the CRAMs or the reference lie outside the paths Singularity/Apptainer
# mounts by default, export SINGULARITY_BIND (or APPTAINER_BIND) with the
# directories to bind before running, e.g. export SINGULARITY_BIND=/data
#
# Outputs (in the working directory):
#   MT_depth_chrM_q60_<out_prefix>.tsv           sample<TAB>meandepth
#   MT_depth_chrM_q60_<out_prefix>_summary.txt   n, cohort mean and SD

set -euo pipefail

if [[ "$#" -ne 5 ]]; then
  echo "Usage: $0 <cram_dir> <samples_list> <out_prefix> <reference_fasta> <samtools_sif>" >&2
  exit 1
fi

CRAM_DIR=$1
SAMPLES=$2
OUT_PREFIX=$3
REF=$4
SIF=$5

OUT="MT_depth_chrM_q60_${OUT_PREFIX}.tsv"
SUMMARY="MT_depth_chrM_q60_${OUT_PREFIX}_summary.txt"

echo -e "sample\tmeandepth" > "$OUT"

while read -r sample; do
  [[ -n $sample ]] || continue
  cram="${CRAM_DIR}/${sample}/${sample}.md.cram"
  if [[ ! -f "$cram" ]]; then
    echo "Missing CRAM for $sample, skipping" >&2
    continue
  fi
  dp=$(singularity exec "$SIF" samtools coverage -r chrM -q 60 --reference "$REF" "$cram" \
         | tail -1 | cut -f7)
  echo -e "${sample}\t${dp}" >> "$OUT"
done < "$SAMPLES"

awk -F'\t' '
NR==1 { next }
{ n++; sum += $2; sumsq += $2*$2 }
END {
  if (n==0) { print "No rows processed" > "/dev/stderr"; exit 1 }
  mean = sum / n
  sd   = (n>1) ? sqrt((sumsq - n*mean*mean)/(n-1)) : 0
  printf "Files processed: %d\nMean chrM depth (-q 60): %.2f\nSD: %.2f\n", n, mean, sd
}
' "$OUT" > "$SUMMARY"

echo "Per-sample depths -> $OUT"
echo "Cohort summary    -> $SUMMARY"
