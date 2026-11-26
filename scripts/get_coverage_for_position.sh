#!/bin/bash
# Print the per-base read depth (samtools depth -a) of region $1 in the alignment file $2, one value per line.
# Called by the CNV/SV case/control analysis scripts.
#
# The reference FASTA (required for CRAM input) is taken from $REF_FASTA if set, otherwise from
# ref_dir_gatk + ref_fasta in config_main.yaml in the same folder as this script.

cfg="$(dirname "$0")/config_main.yaml"

# helper: pull the first match for a key, strip leading/trailing spaces & quotes
get_val () {
    grep -m1 -E "^[[:space:]]*$1:" "$cfg" \
    | awk -F':' '{sub(/^[[:space:]]+/, "", $2); gsub(/^[[:space:]]+|["'\'']/, "", $2); print $2}'
}

if [[ -n "${REF_FASTA:-}" ]]; then
    full_ref=$REF_FASTA
else
    ref_dir=$(get_val "ref_dir_gatk")    # e.g. /data/genomes/GRCh38/GATK
    ref_fa=$(get_val "ref_fasta")        # e.g. Homo_sapiens_assembly38.fasta

    # make sure we don't duplicate or miss the slash
    ref_fa=${ref_fa#/}    # drop a leading / if any
    ref_dir=${ref_dir%/}  # drop a trailing / if any

    full_ref="${ref_dir}/${ref_fa}"
fi

samtools depth -r $1 -a --reference ${full_ref} $2 | cut -f 3
