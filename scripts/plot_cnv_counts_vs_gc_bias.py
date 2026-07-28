#!/usr/bin/env python3
"""
Plot per-sample CNV counts against the per-sample GC-bias score.

CNV counts are computed exactly as in
ALS_workflow/scripts_setup/qc_metrics/CNV_metrics.sh: for each sample's delly
CNV call file (*.bcf), the count is the number of records with
FILTER=="PASS" and QUAL>20.

GC-bias scores are read from a two-column TSV (sample<TAB>score), e.g.
GC_bias/gc_biased_wo_egypt.tsv, produced from deepTools computeGCBias output.
"""
import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

DEFAULT_CNV_DIRS = [
    "/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_caucasian_reference_hg38/variant_calling/CNV/delly",
    "/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_fALS_hg38/variant_calling/CNV/delly",
    "/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_sALS_hg38/variant_calling/CNV/delly",
    "/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_FTD_hg38/variant_calling/CNV/delly",
]


def find_bcf(sample, cnv_dirs):
    for d in cnv_dirs:
        candidate = Path(d) / f"{sample}.bcf"
        if candidate.is_file():
            return candidate
    return None


def count_cnvs(bcf_path, bcftools):
    """Count CNV records with FILTER==PASS and QUAL>20 (as in CNV_metrics.sh)."""
    cmd = [bcftools, "view", "-H", "-i", 'FILTER=="PASS" && QUAL>20', str(bcf_path)]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"bcftools failed on {bcf_path}: {result.stderr}")
    if not result.stdout:
        return 0
    return sum(1 for _ in result.stdout.splitlines())


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--gc-bias-tsv",
        default="/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/GC_bias/gc_biased_wo_egypt.tsv",
        help="Two-column TSV: sample name, GC-bias score",
    )
    parser.add_argument(
        "--gc-critical-samples",
        default="/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/GC_bias/gc_critical_samples_wo_egypt.txt",
        help="Optional file listing GC-critical (to-be-excluded) sample IDs, one per line, to highlight in the plot. Pass an empty string to disable.",
    )
    parser.add_argument(
        "--cnv-dirs",
        nargs="+",
        default=DEFAULT_CNV_DIRS,
        help="Directories to search (in order) for each sample's <sample>.bcf delly CNV call file",
    )
    parser.add_argument("--bcftools", default="bcftools", help="Path to the bcftools executable")
    parser.add_argument(
        "--output-counts",
        default="cnv_counts_vs_gc_bias.tsv",
        help="Output TSV with the merged sample / gc_bias / cnv_count table",
    )
    parser.add_argument(
        "--output-plot",
        default="cnv_counts_vs_gc_bias.png",
        help="Output plot file (format inferred from extension, e.g. .png/.pdf/.svg)",
    )
    parser.add_argument(
        "--log-y",
        action="store_true",
        help="Plot the CNV count axis on a log scale (useful since GC-biased samples can have orders of magnitude more calls)",
    )
    args = parser.parse_args()

    gc_df = pd.read_csv(args.gc_bias_tsv, sep="\t")
    gc_df.columns = ["sample", "gc_bias"]

    critical = set()
    if args.gc_critical_samples:
        crit_path = Path(args.gc_critical_samples)
        if crit_path.is_file():
            critical = {line.strip() for line in crit_path.read_text().splitlines() if line.strip()}

    counts = []
    missing = []
    for sample in gc_df["sample"]:
        bcf = find_bcf(sample, args.cnv_dirs)
        if bcf is None:
            missing.append(sample)
            counts.append(pd.NA)
            continue
        counts.append(count_cnvs(bcf, args.bcftools))

    gc_df["cnv_count"] = counts
    gc_df["gc_critical"] = gc_df["sample"].isin(critical)

    if missing:
        print(f"WARNING: no CNV .bcf file found for {len(missing)} sample(s), left blank in output: {missing}", file=sys.stderr)

    gc_df.to_csv(args.output_counts, sep="\t", index=False)

    plot_df = gc_df.dropna(subset=["cnv_count"]).copy()
    plot_df["cnv_count"] = plot_df["cnv_count"].astype(int)
    plot_df["status"] = plot_df["gc_critical"].map({True: "excluded (GC-critical)", False: "retained"})

    sns.set_theme(style="whitegrid")
    plt.figure(figsize=(8, 6))
    ax = sns.scatterplot(
        data=plot_df,
        x="gc_bias",
        y="cnv_count",
        hue="status",
        hue_order=["retained", "excluded (GC-critical)"],
        palette={"retained": "grey", "excluded (GC-critical)": "red"},
        alpha=0.8,
        s=60,
    )
    if args.log_y:
        ax.set_yscale("log")
    ax.set_xlabel("GC-bias score")
    ax.set_ylabel("Number of CNVs per sample (FILTER=PASS, QUAL>20)")
    ax.legend(title="Sample status")
    plt.tight_layout()
    plt.savefig(args.output_plot, dpi=300)
    print(f"Wrote plot to {args.output_plot} and counts table to {args.output_counts}")


if __name__ == "__main__":
    main()
