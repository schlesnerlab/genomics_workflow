#!/usr/bin/env bash
#SBATCH -J gc_bias
#SBATCH --output=slurm_log/%x-%j.out
#SBATCH --cpus-per-task=5
#SBATCH --time=60:00:00
#SBATCH --mem=20000M
# (resources as used for the thesis; add partition/account for your cluster)

# GC bias of one library with deepTools computeGCBias (thesis Section 2.2.3).
#
# The CRAM is converted to a temporary coordinate-sorted BAM (samtools view/index), computeGCBias
# is run with default bias-estimation parameters, and the BAM is deleted again. The reference must
# be given in .2bit format; create it once from the GRCh38 FASTA with
#   faToTwoBit Homo_sapiens_assembly38.fasta Homo_sapiens_assembly38.2bit
#
# Usage: gc_bias_compute.sh <sample.cram> <reference.fasta> <reference.2bit> <out_dir> [threads]
#   <out_dir>/freq/<sample>.txt   observed/expected read counts per GC bin
#                                 (--GCbiasFrequenciesFile; input of ../scripts/compute_gc_bias_score.py)
#   <out_dir>/plots/<sample>.png  computeGCBias bias plot
# <sample> is the CRAM file name up to the first dot. Requires samtools and computeGCBias
# (deepTools 3.5.4) on the PATH, e.g. from ../scripts/conda_plotting.yaml plus samtools 1.17.
#
# Example, all samples of a cohort (nf-core/sarek layout):
#   for cram in path/to/results_case/preprocessing/recalibrated/*/*.recal.cram; do
#       sbatch gc_bias_compute.sh "$cram" path/to/Homo_sapiens_assembly38.fasta \
#           path/to/Homo_sapiens_assembly38.2bit gc_bias
#   done
set -euo pipefail

if [[ $# -lt 4 ]]; then
    echo "Usage: $0 <sample.cram> <reference.fasta> <reference.2bit> <out_dir> [threads]" >&2
    exit 1
fi

cram=$1
fasta=$2
twobit=$3
out_dir=$4
threads=${5:-5}

sample=$(basename "$cram")
sample=${sample%%.*}
mkdir -p "$out_dir/freq" "$out_dir/plots" "$out_dir/tmp"
bam="$out_dir/tmp/${sample}.bam"

samtools view -@ "$threads" -b -T "$fasta" "$cram" -o "$bam"
samtools index -b -@ "$threads" "$bam"

# effective genome size of GRCh38 (deepTools documentation)
computeGCBias -b "$bam" --effectiveGenomeSize 2862010578 -g "$twobit" \
    --GCbiasFrequenciesFile "$out_dir/freq/${sample}.txt" \
    --biasPlot "$out_dir/plots/${sample}.png" --plotFileFormat png -p "$threads"

rm "$bam" "$bam.bai"
