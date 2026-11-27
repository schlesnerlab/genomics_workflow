#!/usr/bin/env bash
# Run several modules of the workflow in one go.
#
# Stage 1 (snakefile_main) is run once for the case and once for the control cohort, then the
# selected stage 2 modules are run one after the other. Each module can also be run on its own
# with `snakemake -s <snakefile>` (see README.md).
#
# Usage (from the repository root):
#   bash run_workflow.sh -c <cases.txt> -k <controls.txt> [-m <modules>] [-- <snakemake options>]
#
#   -c  sample list of the case cohort (one ID per line); needed for module "main"
#   -k  sample list of the control cohort; needed for module "main"
#   -m  comma-separated modules, in this order: main,snps,cnv,sv,str,mt (default: all)
#   --  everything after it is passed to every snakemake call, e.g.
#       -- --singularity-args "-B /path/to/references" -n
#
# Environment:
#   PROFILE        Snakemake profile (default: scripts/snakemake_profile_cookiecutter;
#                  set to an empty string to run without a profile)
#   CONFIG_DIR     optional folder with config_<module>.yaml files that are passed with
#                  --configfile in addition to the defaults in scripts/ (used by .test/run_dryrun.sh)
#
# Example:
#   bash run_workflow.sh -c cases.txt -k controls.txt -m main,snps,cnv \
#     -- --singularity-args "-B $(pwd) -B /path/to/references"
set -euo pipefail

if [[ ! -f snakefile_main ]]; then
    echo "Run this script from the repository root." >&2
    exit 1
fi

cases=""
controls=""
modules="main,snps,cnv,sv,str,mt"
while getopts ":c:k:m:h" opt; do
    case $opt in
        c) cases=$OPTARG ;;
        k) controls=$OPTARG ;;
        m) modules=$OPTARG ;;
        h) sed -n '2,26p' "$0"; exit 0 ;;
        *) echo "Unknown option -$OPTARG (see -h)" >&2; exit 1 ;;
    esac
done
shift $((OPTIND - 1))
[[ "${1:-}" == "--" ]] && shift
extra=("$@")

profile=("--profile" "${PROFILE-scripts/snakemake_profile_cookiecutter}")
[[ -z "${PROFILE-x}" ]] && profile=()

# module -> Snakefile and config name
declare -A snakefile=([main]=snakefile_main [snps]=snakefile_snps [cnv]=snakefile_cnv_analysis
                      [sv]=snakefile_sv_analysis [str]=snakefile_str_analysis [mt]=snakefile_mt)
declare -A config=([main]=main [snps]=snp [cnv]=cnv [sv]=sv [str]=str [mt]=mt)

run () {
    local module=$1; shift
    local cfg=()
    if [[ -n "${CONFIG_DIR:-}" && -f "$CONFIG_DIR/config_${config[$module]}.yaml" ]]; then
        cfg=(--configfile "$CONFIG_DIR/config_${config[$module]}.yaml")
    fi
    echo "### ${snakefile[$module]} $*"
    snakemake -s "${snakefile[$module]}" "${profile[@]}" "${extra[@]}" "${cfg[@]}" "$@"
}

IFS=',' read -r -a selected <<< "$modules"
for module in "${selected[@]}"; do
    [[ -n "${snakefile[$module]:-}" ]] || { echo "Unknown module: $module" >&2; exit 1; }
done

for module in main snps cnv sv str mt; do
    [[ ",$modules," == *",$module,"* ]] || continue
    if [[ $module == main ]]; then
        [[ -n $cases && -n $controls ]] || { echo "Module main needs -c and -k." >&2; exit 1; }
        run main --config case_or_control=case sample_file="$cases"
        run main --config case_or_control=control sample_file="$controls"
    else
        run "$module"
    fi
done
