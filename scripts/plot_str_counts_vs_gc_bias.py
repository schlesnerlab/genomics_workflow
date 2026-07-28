#!/usr/bin/env python3
"""
Plot per-sample denovo STR counts against the per-sample GC-bias score.

STR counts are computed exactly as described in the thesis methods (variant
counts, denovo STRs): the number of variant rows in the ExpansionHunterDenovo
per-sample *.locus.tsv output (excluding the header row).

GC-bias scores are read from a two-column TSV (sample<TAB>score), e.g.
GC_bias/gc_biased_wo_egypt.tsv, produced from deepTools computeGCBias output.

This is the STR-count counterpart of plot_cnv_counts_vs_gc_bias.py.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import spearmanr

DEFAULT_STR_DIRS = [
    "/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_caucasian_reference_hg38/variant_calling/STR/denovo",
    "/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_fALS_hg38/variant_calling/STR/denovo",
    "/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_sALS_hg38/variant_calling/STR/denovo",
    "/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/results_FTD_hg38/variant_calling/STR/denovo",
]


def find_locus_tsv(sample, str_dirs):
    for d in str_dirs:
        candidate = Path(d) / f"{sample}.locus.tsv"
        if candidate.is_file():
            return candidate
    return None


def count_strs(locus_tsv_path):
    """Count variant rows in a *.locus.tsv file, excluding the header."""
    with open(locus_tsv_path) as fh:
        return sum(1 for _ in fh) - 1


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
        "--str-dirs",
        nargs="+",
        default=DEFAULT_STR_DIRS,
        help="Directories to search (in order) for each sample's <sample>.locus.tsv ExpansionHunterDenovo output",
    )
    parser.add_argument(
        "--output-counts",
        default="str_counts_vs_gc_bias.tsv",
        help="Output TSV with the merged sample / gc_bias / str_count table",
    )
    parser.add_argument(
        "--output-plot",
        default="str_counts_vs_gc_bias.png",
        help="Output plot file (format inferred from extension, e.g. .png/.pdf/.svg)",
    )
    parser.add_argument(
        "--log-y",
        action="store_true",
        help="Plot the STR count axis on a log scale",
    )
    parser.add_argument(
        "--output-stats",
        default="str_counts_vs_gc_bias_correlation.txt",
        help="Output text file with the Spearman correlation between GC-bias score and STR count",
    )
    parser.add_argument(
        "--sample-whitelist",
        default=None,
        help="Optional file with one sample ID per line; if given, restrict the analysis to exactly these samples "
             "(e.g. the German fALS+FTD cohort). Any listed sample missing from --gc-bias-tsv is reported as a warning.",
    )
    args = parser.parse_args()

    gc_df = pd.read_csv(args.gc_bias_tsv, sep="\t")
    gc_df.columns = ["sample", "gc_bias"]

    if args.sample_whitelist:
        whitelist = [line.strip() for line in Path(args.sample_whitelist).read_text().splitlines() if line.strip()]
        missing_from_tsv = sorted(set(whitelist) - set(gc_df["sample"]))
        if missing_from_tsv:
            print(f"WARNING: {len(missing_from_tsv)} whitelisted sample(s) not found in {args.gc_bias_tsv}: {missing_from_tsv}", file=sys.stderr)
        gc_df = gc_df[gc_df["sample"].isin(whitelist)].reset_index(drop=True)
        print(f"Restricted to sample whitelist: {len(gc_df)}/{len(whitelist)} samples found")

    critical = set()
    if args.gc_critical_samples:
        crit_path = Path(args.gc_critical_samples)
        if crit_path.is_file():
            critical = {line.strip() for line in crit_path.read_text().splitlines() if line.strip()}

    counts = []
    missing = []
    for sample in gc_df["sample"]:
        locus_tsv = find_locus_tsv(sample, args.str_dirs)
        if locus_tsv is None:
            missing.append(sample)
            counts.append(pd.NA)
            continue
        counts.append(count_strs(locus_tsv))

    gc_df["str_count"] = counts
    gc_df["gc_critical"] = gc_df["sample"].isin(critical)

    if missing:
        print(f"WARNING: no .locus.tsv file found for {len(missing)} sample(s), left blank in output: {missing}", file=sys.stderr)

    gc_df.to_csv(args.output_counts, sep="\t", index=False)

    plot_df = gc_df.dropna(subset=["str_count"]).copy()
    plot_df["str_count"] = plot_df["str_count"].astype(int)
    plot_df["status"] = plot_df["gc_critical"].map({True: "excluded (GC-critical)", False: "retained"})

    # Spearman rank correlation: robust to non-linearity/skew and to ties at
    # gc_bias == 0; doesn't assume linearity/normality like Pearson would.
    rho, p_value = spearmanr(plot_df["gc_bias"], plot_df["str_count"])
    stats_text = f"Spearman's rho = {rho:.3f} (p = {p_value:.2e}, n = {len(plot_df)})"
    print(stats_text)
    Path(args.output_stats).write_text(stats_text + "\n")

    sns.set_theme(style="whitegrid")
    plt.figure(figsize=(8, 6))
    ax = sns.scatterplot(
        data=plot_df,
        x="gc_bias",
        y="str_count",
        hue="status",
        hue_order=["retained", "excluded (GC-critical)"],
        palette={"retained": "grey", "excluded (GC-critical)": "red"},
        alpha=0.8,
        s=60,
    )
    if args.log_y:
        ax.set_yscale("log")
    ax.set_xlabel("GC-bias score")
    ax.set_ylabel("Number of denovo STR calls per sample")
    ax.legend(title="Sample status")
    ax.text(
        0.03, 0.97, stats_text,
        transform=ax.transAxes,
        ha="left", va="top",
        fontsize=10,
        bbox=dict(boxstyle="round", facecolor="white", alpha=0.8, edgecolor="grey"),
    )
    plt.tight_layout()
    plt.savefig(args.output_plot, dpi=300)
    print(f"Wrote plot to {args.output_plot}, counts table to {args.output_counts}, and correlation to {args.output_stats}")


if __name__ == "__main__":
    main()
