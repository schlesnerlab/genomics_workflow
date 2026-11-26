#!/bin/bash
# Build the sample information table used for the regenie phenotype and PLINK sex files.
#
# Usage: create_diagnosis_table.sh <case_cram_dir> <control_cram_dir> <sample_map> <out_table> \
#                                  <case_ploidy_calls> <control_ploidy_calls>
#   <case_cram_dir>, <control_cram_dir>  nf-core/sarek preprocessing/recalibrated folders (one sub-folder per sample);
#                                        a sample found in the first folder is a case, in the second a control
#   <sample_map>                         "<sample name> <integer ID>" per line
#   <*_ploidy_calls>                     GATK DetermineGermlineContigPloidy output folders (ploidy-calls/SAMPLE_<i>/)
#
# Output (space-separated, with header): FID IID genetic_sex Case Control
#   genetic_sex: 1 = male, 2 = female (from the chrY ploidy call), 0 = no ploidy call found
set -euo pipefail

case_dir=$1
control_dir=$2
samples_file=$3
temp_out=$4
sex_directories=("$5" "$6")

printf "FID IID genetic_sex Case Control\n" > "$temp_out"

while read -r sample_str sample_int; do
    [[ -z "${sample_str:-}" ]] && continue

    sex=0
    for sex_dir in "${sex_directories[@]}"; do
        for sex_file in "$sex_dir"/*/sample_name.txt; do
            [[ -e "$sex_file" ]] || continue
            sample_name=$(cat "$sex_file")
            if [[ $sample_name == *"$sample_str"_* ]]; then
                number=$(grep -m 1 'chrY' "${sex_file%/*}/contig_ploidy.tsv" | cut -f 2)
                if (( number > 0 )); then
                    sex=1
                else
                    sex=2
                fi
            fi
        done
    done

    if [[ -e "$case_dir/$sample_str" ]]; then
        printf "%s %s %s 1 0\n" "$sample_int" "$sample_int" "$sex" >> "$temp_out"
    elif [[ -e "$control_dir/$sample_str" ]]; then
        printf "%s %s %s 0 1\n" "$sample_int" "$sample_int" "$sex" >> "$temp_out"
    else
        echo "WARNING: $sample_str found in neither $case_dir nor $control_dir; left out" >&2
    fi
done < "$samples_file"
