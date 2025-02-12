#!/bin/bash

directories=($1 $2)
sex_directories=($5 $6)
temp_out=$4
samples_file=$3

# Declare an associative array
declare -A mapping

# Read the file line by line
while read -r sample_str sample_int; do
    mapping["$sample_str"]="$sample_int"
done < "$samples_file"

echo -n > $temp_out
printf "FID IID genetic_sex Case Control\n" >> $temp_out

for sample_str in "${!mapping[@]}"; do
    echo $sample_str
    # Iterate over each directory
    for dir in "${directories[@]}"; do
        for file in "$dir"/*; do
            if [[ $sample_str == $(basename "$file") ]]; then
                # Extract the directory 3 levels above the file
                dir_three_levels_up=$(dirname "$file")
                dir_three_levels_up=$(dirname "$dir_three_levels_up")
                dir_three_levels_up=$(dirname "$dir_three_levels_up")
                # Extract the last part of the directory path
                last_part=$(basename "$dir_three_levels_up")
                # Extract the string between the last and the next-to-last underscore
                disease=$(echo "$last_part" | awk -F'_' '{ if(NF>1) print $(NF-1) }')

                for sex_dir in "${sex_directories[@]}"; do
                    for sex_file in "$sex_dir"/*/sample_name.txt ; do
                        sample_name=$(cat "$sex_file");
                        if [[ $sample_name == *"$sample_str"_* ]]; then
                            dir_path="${sex_file%/*}/"
                            new_path="${dir_path}contig_ploidy.tsv"
                            number=$(grep -m 1 'chrY' "$new_path" | cut -f 2)
                            if (($number>0)); then
                                sex=1 #male
                            else
                                sex=2 #female
                            fi
                        fi
                    done
                done
            fi
        done
    done

    echo $disease
    if [[ "$disease" == *"control"* ]]; then
        printf "%s %s %s 0 1\n" "${mapping[$sample_str]}" "${mapping[$sample_str]}" "$sex" >> $temp_out
    elif [[ "$disease" == *"case"* ]]; then
        printf "%s %s %s 1 0\n" "${mapping[$sample_str]}" "${mapping[$sample_str]}" "$sex" >> $temp_out
    fi
done
