#!/bin/bash

cases=$1
control=$2
out_dir=$3

# Extract the base filename (without the directory path)
base_filename=$(basename "$cases")
# Replace the suffix from .vcf.gz to .bed
new_filename="${base_filename%.vcf.gz}.bed"
# Combine the output directory with the new filename
cases_bed="$out_dir/$new_filename"

zcat $cases | awk -F'\t' 'BEGIN {OFS=FS} 
/^##/ {print} 
/^#[^#]/ {
    printf "%s\t%s\tEND", $1, $2; 
    for (i=3; i<=NF; i++) printf "\t%s", $i; 
    print ""
} 
/^[^#]/ {
    split($8, arr, ";END="); 
    split(arr[2], arr2, ";"); 
    printf "%s\t%s\t%s", $1, $2, arr2[1]; 
    for (i=3; i<=NF; i++) printf "\t%s", $i; 
    print ""
}' > $cases_bed


# Extract the base filename (without the directory path)
base_filename=$(basename "$control")
# Replace the suffix from .vcf.gz to .bed
new_filename="${base_filename%.vcf.gz}.bed"
# Combine the output directory with the new filename
control_bed="$out_dir/$new_filename"

zcat $control | awk -F'\t' 'BEGIN {OFS=FS} 
/^##/ {print} 
/^#[^#]/ {
    printf "%s\t%s\tEND", $1, $2; 
    for (i=3; i<=NF; i++) printf "\t%s", $i; 
    print ""
} 
/^[^#]/ {
    split($8, arr, ";END="); 
    split(arr[2], arr2, ";"); 
    printf "%s\t%s\t%s", $1, $2, arr2[1]; 
    for (i=3; i<=NF; i++) printf "\t%s", $i; 
    print ""
}' > $control_bed




target_statistical_testing="${out_dir}/cnv_intersected.bed"
target_statistical_testing_w_genes="${out_dir}/cnv_intersected_genes.bed"
target_only_cases="${out_dir}/cnv_only_cases.bed"
target_only_cases_wo_PAR="${out_dir}/cnv_only_cases_PAR.bed"
target_only_cases_wo_PAR_w_genes="${out_dir}/cnv_only_cases_PAR_genes.bed"
genes_extended="${out_dir}/genes_extended.bed"
genes_extended_wPLOF="${out_dir}/genes_extended_plof.bed"

PAR=$4
genes=$5
bp_around_genes=$6
gnomad_plof=$7


awk 'BEGIN {FS="\t"; OFS="\t"} { $2=$2-$bp_around_genes; $3=$3+$bp_around_genes; if ($2 < 0) $2=0; print }' $genes > $genes_extended
python ./scripts/add_plof.py $genes_extended $gnomad_plof $genes_extended_wPLOF

# Get headers and concatenate by tab
grep '^#' $cases | grep -v '##' > temp1
grep '^#' $control | grep -v '##' > temp2
paste temp1 temp2 > $target_statistical_testing
paste temp1 temp2 > temp3
cat temp1 > $target_only_cases
cat temp1 > $target_only_cases_wo_PAR
#cat temp1 > $target_RNA
awk '{print $0 "\tchr\tstart\tend\tgene\tlof.oe\tlof.pLI\tlof.z_score"}' temp1 > "$target_only_cases_wo_PAR_w_genes"
awk '{print $0 "\tchr\tstart\tend\tgene\tlof.oe\tlof.pLI\tlof.z_score"}' temp3 > "$target_statistical_testing_w_genes"
rm temp1 temp2 temp3

bedtools intersect -a $cases -b $control -wa -wb  >> $target_statistical_testing
bedtools intersect -a $cases -b $control -v >> $target_only_cases

# Remove PAR regions from cases file
bedtools intersect -a $target_only_cases -b $PAR -v >> $target_only_cases_wo_PAR

# Intersect with genes.bed
bedtools intersect -a $target_only_cases_wo_PAR -b $genes_extended_wPLOF -loj >> $target_only_cases_wo_PAR_w_genes
bedtools intersect -a $target_statistical_testing -b $genes_extended_wPLOF -loj >> $target_statistical_testing_w_genes

gzip $target_only_cases_wo_PAR_w_genes
gzip $target_statistical_testing_w_genes

rm $target_only_cases_wo_PAR $target_only_cases $genes_extended $genes_extended_wPLOF $target_statistical_testing


