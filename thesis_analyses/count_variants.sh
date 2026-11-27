#!/usr/bin/env bash
# Per-sample variant counts of one cohort (thesis Section 2.3.6; Tables 6 and 7).
#
# Usage: count_variants.sh <class> <input_dir> <samples.txt> <exclude.txt> <out.tsv>
#
#   <class>        <input_dir> (stage 1 output of the workflow)          per sample
#   snv            results_<cohort>/variant_calling/SNP/deepvariant      <sample>.deepvariant.vcf.gz
#   sv             results_<cohort>/variant_calling/SV/delly             <sample>.bcf
#   cnv            results_<cohort>/variant_calling/CNV/delly            <sample>.bcf
#   mt             results_<cohort>/variant_calling/MT_analysis/vcfs     <sample>.vcf.gz
#   str_locus      results_<cohort>/variant_calling/STR/denovo           <sample>.locus.tsv
#   str_motif      results_<cohort>/variant_calling/STR/denovo           <sample>.motif.tsv
#
#   snv: records with FILTER=PASS and QUAL > 20, counted with bcftools stats (number of SNPs,
#        number of indels, Ti/Tv); columns snvs, indels, titv
#   sv, cnv: Delly calls with FILTER=PASS and QUAL > 20 (bcftools view -H | wc -l); column count
#   mt: per-sample Mutect2 calls (bcftools view -H | wc -l); column count
#   str_locus, str_motif: data rows of the ExpansionHunter Denovo TSV (header excluded); column count
#
# <samples.txt> lists the cohort (one ID per line); samples in <exclude.txt> (e.g. GC-biased or
# carriers of known pathogenic variants; may be empty) are counted but marked "skip" in the status
# column. Mean and SD (n-1) over the "keep" samples are printed. The output tables are the input of
# variant_count_statistics.py.
#
# Requires bcftools (1.17) on the PATH for snv, sv, cnv and mt.
#
# Example:
#   bash count_variants.sh cnv path/to/results_case/variant_calling/CNV/delly cases.txt \
#       samples_to_exclude.txt counts/cnv_cases.tsv
set -euo pipefail

if [[ $# -ne 5 ]]; then
    echo "Usage: $0 <snv|sv|cnv|mt|str_locus|str_motif> <input_dir> <samples.txt> <exclude.txt> <out.tsv>" >&2
    exit 1
fi

class=$1
dir=$2
samples=$3
exclude=$4
out=$5

declare -A skip
while read -r id; do
    [[ -n $id ]] && skip["$id"]=1
done < "$exclude"

case $class in
    snv)       suffix=".deepvariant.vcf.gz"; header="sample\tsnvs\tindels\ttitv\tstatus" ;;
    sv|cnv)    suffix=".bcf";                header="sample\tcount\tstatus" ;;
    mt)        suffix=".vcf.gz";             header="sample\tcount\tstatus" ;;
    str_locus) suffix=".locus.tsv";          header="sample\tcount\tstatus" ;;
    str_motif) suffix=".motif.tsv";          header="sample\tcount\tstatus" ;;
    *) echo "Unknown class: $class" >&2; exit 1 ;;
esac

mkdir -p "$(dirname "$out")"
printf "%b\n" "$header" > "$out"

while read -r sample; do
    [[ -n $sample ]] || continue
    file="$dir/${sample}${suffix}"
    if [[ ! -f $file ]]; then
        echo "Missing $file, skipping" >&2
        continue
    fi
    status="keep"
    [[ -n "${skip[$sample]:-}" ]] && status="skip"

    case $class in
        snv)
            stats=$(bcftools filter -i 'FILTER="PASS" && QUAL>20' "$file" | bcftools stats -)
            snvs=$(awk -F'\t' '$1=="SN" && $3=="number of SNPs:" {print $4}' <<< "$stats")
            indels=$(awk -F'\t' '$1=="SN" && $3=="number of indels:" {print $4}' <<< "$stats")
            titv=$(awk -F'\t' '$1=="TSTV" {print $5; exit}' <<< "$stats")
            printf "%s\t%d\t%d\t%.6f\t%s\n" "$sample" "$snvs" "$indels" "$titv" "$status" >> "$out"
            ;;
        sv|cnv)
            n=$(bcftools view -H -i 'FILTER=="PASS" && QUAL>20' "$file" | wc -l)
            printf "%s\t%d\t%s\n" "$sample" "$n" "$status" >> "$out"
            ;;
        mt)
            n=$(bcftools view -H "$file" | wc -l)
            printf "%s\t%d\t%s\n" "$sample" "$n" "$status" >> "$out"
            ;;
        str_locus|str_motif)
            n=$(awk 'NR>1' "$file" | wc -l)
            printf "%s\t%d\t%s\n" "$sample" "$n" "$status" >> "$out"
            ;;
    esac
done < "$samples"

# Mean and SD (n-1) of every count column over the "keep" samples
awk -F'\t' '
NR==1 { for (i = 2; i < NF; i++) name[i] = $i; last = NF; next }
$last == "keep" {
    n++
    for (i = 2; i < last; i++) { sum[i] += $i; sq[i] += $i * $i }
}
END {
    printf "Samples (keep): %d\n", n
    if (n == 0) exit
    for (i = 2; i < last; i++) {
        mean = sum[i] / n
        sd = (n > 1) ? sqrt((sq[i] - n * mean * mean) / (n - 1)) : 0
        printf "%-7s mean = %.3f  SD = %.3f\n", name[i], mean, sd
    }
}' "$out"
