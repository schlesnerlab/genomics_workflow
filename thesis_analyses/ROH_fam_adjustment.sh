#!/usr/bin/env bash
# Script to update the 6th column of an input file based on name mappings.
# Usage: ./update_col6.sh <input_file> <mapping_file> <output_file>
# /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/git_schlesnerlab/complete_workflow_publish/scripts/ROH_fam_adjustment.sh /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/ROH/fALS.fam /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/regenie/results_fALS/input_data/sample_rename.txt /hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/ROH/fALS/correct.fam

#!/usr/bin/env bash
set -euo pipefail

if [[ "$#" -ne 3 ]]; then
  echo "Usage: $0 <input_file> <mapping_file> <output_file>" >&2
  exit 1
fi

input_file=$1
mapping_file=$2
output_file=$3

base_dir="/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_egypt_control_hg38/preprocessing/recalibrated"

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