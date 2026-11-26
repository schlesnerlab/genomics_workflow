#!/usr/bin/env bash
# Set the phenotype column (6th column) of a PLINK .fam file for the ROH
# case-control analysis.
#
# The .fam sample names (1st column) are the renamed IDs used for REGENIE/PLINK;
# <mapping_file> maps them back to the original sample names ("old_name
# new_name" per line, as in the workflow's sample_map file). For each .fam row:
#   6th column = 1  (control)  if the original name is an immediate
#                              sub-directory of <control_dir>
#   6th column = 2  (case)     if the name is in the mapping but not a control
#   6th column = -9 (missing)  if the name is not in the mapping
# Debug messages (control directory names, mapped names) go to stderr.
#
# Usage: ROH_fam_adjustment.sh <input_file> <mapping_file> <output_file> <control_dir>
#   <input_file>    PLINK .fam file to update
#   <mapping_file>  "old_name new_name" sample rename file
#   <output_file>   updated .fam file (space-separated)
#   <control_dir>   directory with one sub-directory per control sample, named
#                   by its original sample name (e.g. nf-core/sarek
#                   <outdir>/preprocessing/recalibrated of the control cohort)
#
# Example:
#   ROH_fam_adjustment.sh path/to/roh/cohort.fam path/to/sample_map.tsv \
#     path/to/roh/correct.fam path/to/results_control/preprocessing/recalibrated

set -euo pipefail

if [[ "$#" -ne 4 ]]; then
  echo "Usage: $0 <input_file> <mapping_file> <output_file> <control_dir>" >&2
  exit 1
fi

input_file=$1
mapping_file=$2
output_file=$3
base_dir=$4

# Ensure files/dir exist
if [[ ! -f "$mapping_file" ]]; then
  echo "Mapping file '$mapping_file' not found" >&2
  exit 1
fi

if [[ ! -f "$input_file" ]]; then
  echo "Input file '$input_file' not found" >&2
  exit 1
fi

if [[ ! -d "$base_dir" ]]; then
  echo "Directory '$base_dir' not found" >&2
  exit 1
fi

awk -v base="$base_dir" '
BEGIN {
    # If you need tab-separated output, uncomment:
    # OFS = "\t"

    # Load immediate subdirectory names into hasdir[]
    cmd = "find \"" base "\" -mindepth 1 -maxdepth 1 -type d -printf \"%f\\n\""
    while ((cmd | getline d) > 0) {
        if (!(d in hasdir)) {
            hasdir[d] = 1
            if (hasdir_list == "") {
                hasdir_list = d
            } else {
                hasdir_list = hasdir_list "," d
            }
        }
    }
    close(cmd)

    # Print hasdir once to shell (stderr)
    print "[DEBUG] hasdir: " hasdir_list > "/dev/stderr"
}

NR == FNR {
    # Mapping file: old_name new_name
    # Build map[new_name] = old_name
    if (NF >= 2 && $1 !~ /^#/ && $2 !~ /^#/) {
        map[$2] = $1
    }
    next
}

{
    key = $1
    if (key in map) {
        old = map[key]

        # Print each old name once to shell (stderr)
        if (!(old in printed_name)) {
            print "[DEBUG] name: " old > "/dev/stderr"
            printed_name[old] = 1
        }

        $6 = (old in hasdir) ? 1 : 2
    } else {
        $6 = -9
    }
    print
}
' "$mapping_file" "$input_file" > "$output_file"


# Alternative rule kept for reference (not executed): controls identified by
# an original sample name starting with HG or NA instead of <control_dir>.
: <<'COMMENT'
{
    # For each line in the input file, examine the first column (sample name)
    key = $1
    if (key in map) {
        old = map[key]
        if (old ~ /^(HG|NA)/) {
            $6 = 1
        } else {
            $6 = 2
        }
    } else {
        $6 = -9
    }
    print
}' "$mapping_file" "$input_file" > "$output_file"
COMMENT
