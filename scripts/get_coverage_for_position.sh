#!/bin/bash

cfg="config_main.yaml"

# helper: pull the first match for a key, strip leading/trailing spaces & quotes
get_val () {
    grep -m1 -E "^[[:space:]]*$1:" "$cfg" \
    | awk -F':' '{sub(/^[[:space:]]+/, "", $2); gsub(/^[[:space:]]+|["'\'']/, "", $2); print $2}'
}

ref_dir=$(get_val "ref_dir_gatk")    # e.g. /data/genomes/GRCh38/GATK
ref_fa=$(get_val "ref_fasta")        # e.g. Homo_sapiens_assembly38.fasta

# make sure we don’t duplicate or miss the slash
ref_fa=${ref_fa#/}    # drop a leading / if any
ref_dir=${ref_dir%/}  # drop a trailing / if any

full_ref="${ref_dir}/${ref_fa}"

samtools depth -r $1 -a --reference ${full_ref} $2 | cut -f 3 