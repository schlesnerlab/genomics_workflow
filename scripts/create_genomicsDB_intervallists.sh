#!/bin/bash

# Replace 'input_file.txt' with your actual file name
input_file="wgs_calling_regions.hg38.interval_list"

# Create an array to store lines starting with '@'
declare -a at_lines
while IFS= read -r line; do
    if [[ $line == @* ]]; then
        at_lines+=("$line")
    fi
done < "$input_file"

# Loop through the file again to process lines without '@'
file_counter=0
while IFS= read -r line; do
    if [[ $line != @* ]]; then
        {
            for at_line in "${at_lines[@]}"; do
                echo "$at_line"
            done
            echo "$line"
        } > "${file_counter}.interval_list"
        file_counter=$((file_counter + 1))
    fi
done < "$input_file"
