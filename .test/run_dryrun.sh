#!/usr/bin/env bash
# Dry-run every entry point of the workflow against empty placeholder input files.
# This checks that all Snakefiles parse and that every rule graph resolves from the
# expected inputs to the final targets. Nothing is executed and no tools are needed
# apart from Snakemake.
#
# Usage (from the repository root):  bash .test/run_dryrun.sh
# Run a subset only, e.g.:           ONLY=str bash .test/run_dryrun.sh
# (targets must come before --configfile, which accepts several values)
set -euo pipefail

if [[ ! -f snakefile_main ]]; then
    echo "Run this script from the repository root." >&2
    exit 1
fi

data=.test/data
rm -rf "$data"
mkdir -p "$data/ref"

samples=(S1 S2)
printf '%s\n' "${samples[@]}" > "$data/samples.txt"
: > "$data/samples_to_exclude.txt"
printf 'S1\tF1\nS2\tF2\n' > "$data/family_file.tsv"

# --- reference placeholders (only files that are rule inputs need to exist)
ref="$data/ref"
mkdir -p "$ref/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta"
touch "$ref/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta" \
      "$ref/gnomad.genomes.r3.0.1.coverage.summary.tsv.bgz" \
      "$ref/genes.bed" "$ref/hg38.fa.fai"

# --- stage 1 input: nf-core/sarek output per cohort
for cohort in case control; do
    res="$data/results_$cohort"
    for s in "${samples[@]}"; do
        for d in recalibrated markduplicates; do
            mkdir -p "$res/preprocessing/$d/$s"
        done
        touch "$res/preprocessing/recalibrated/$s/$s.recal.cram" \
              "$res/preprocessing/markduplicates/$s/$s.md.cram"
    done
done

# --- stage 2 input: outputs of the main workflow used by the case/control analyses.
# Created only after the main dry-runs, so that those still schedule every rule.
make_stage2_inputs () {
    for cohort in case control; do
        res="$data/results_$cohort"
        mkdir -p "$res/variant_calling/SNP/deepvariant" "$res/variant_calling/STR/denovo" \
                 "$res/variant_calling/CNV" "$res/variant_calling/SV" "$res/variant_calling/MT_analysis"
        for s in "${samples[@]}"; do
            touch "$res/variant_calling/SNP/deepvariant/${s}_${cohort}.deepvariant.g.vcf.gz" \
                  "$res/variant_calling/STR/denovo/${s}_${cohort}.str_profile.json"
        done
        touch "$res/variant_calling/CNV/CNV_germline.vcf.gz" \
              "$res/variant_calling/SV/SV_germline.vcf.gz" \
              "$res/variant_calling/MT_analysis/merged.vcf.gz" \
              "$res/variant_calling/MT_analysis/haplogrep3" \
              "$res/variant_calling/MT_analysis/haplocheck_contaminated_samples.txt"
    done
}

dryrun () {
    local name=$1; shift
    if [[ -n "${ONLY:-}" && "$name" != "$ONLY"* ]]; then return 0; fi
    echo "### $name"
    if ! snakemake --dry-run --quiet rules "$@" > "$data/$name.log" 2>&1; then
        cat "$data/$name.log"
        echo "FAILED: $name" >&2
        exit 1
    fi
    grep -E "^total +[0-9]+" "$data/$name.log" | sed 's/^total */    jobs: /' || true
}

dryrun main_case           -s snakefile_main --configfile .test/config/config_main.yaml
dryrun main_control        -s snakefile_main --configfile .test/config/config_main.yaml --config case_or_control=control
dryrun main_regional_genes -s snakefile_main --configfile .test/config/config_main.yaml --config regional_analysis=yes region_or_genes=genes
dryrun main_regional_bed   -s snakefile_main --configfile .test/config/config_main.yaml --config regional_analysis=yes region_or_genes=regions

make_stage2_inputs
dryrun snps                -s snakefile_snps --configfile .test/config/config_snp.yaml
dryrun snps_roh            -s snakefile_snps .test/data/results/roh/roh_results.tsv --configfile .test/config/config_snp.yaml
dryrun cnv_analysis        -s snakefile_cnv_analysis --configfile .test/config/config_cnv.yaml
dryrun cnv_case_control    -s snakefile_cnv_analysis case_control --configfile .test/config/config_cnv.yaml
dryrun sv_analysis         -s snakefile_sv_analysis --configfile .test/config/config_sv.yaml
dryrun sv_case_control     -s snakefile_sv_analysis case_control --configfile .test/config/config_sv.yaml
dryrun str_analysis        -s snakefile_str_analysis --configfile .test/config/config_str.yaml
dryrun str_genome_wide     -s snakefile_str_analysis --configfile .test/config/config_str.yaml --config only_genes=False
dryrun mt                  -s snakefile_mt --configfile .test/config/config_mt.yaml
dryrun mt_haplogroups      -s snakefile_mt .test/data/results/mt_analysis/haplogroup_enrichment.tsv --configfile .test/config/config_mt.yaml

# run_workflow.sh: all modules in one call (the stage 2 inputs exist at this point)
if [[ -z "${ONLY:-}" || "wrapper" == "$ONLY"* ]]; then
    echo "### wrapper"
    if ! CONFIG_DIR=.test/config PROFILE= bash run_workflow.sh -c "$data/samples.txt" -k "$data/samples.txt" \
            -- --dry-run --quiet rules > "$data/wrapper.log" 2>&1; then
        cat "$data/wrapper.log"
        echo "FAILED: wrapper" >&2
        exit 1
    fi
    echo "    snakemake calls: $(grep -c '^### ' "$data/wrapper.log")"
fi

echo "All dry-runs passed."
