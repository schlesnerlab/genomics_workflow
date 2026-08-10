#!/usr/bin/env python3
"""
Plot per-sample denovo STR motif counts against the per-sample GC-bias score,
for one or more cohorts at once, sharing the same x/y axis limits across all
of them (computed as the max/min across all cohorts given in this invocation)
so the resulting plots are directly visually comparable.

STR motif counts are the number of variant rows in the ExpansionHunterDenovo
per-sample *.motif.tsv output (excluding the header row) -- the motif-level
profiling output, as opposed to the per-locus *.locus.tsv output used by
plot_str_counts_vs_gc_bias.py.

GC-bias scores are read from a two-column TSV (sample<TAB>score), e.g.
GC_bias/gc_biased_wo_egypt.tsv, produced from deepTools computeGCBias output.

This is the motif-count counterpart of plot_str_counts_vs_gc_bias.py and
plot_cnv_counts_vs_gc_bias.py; see plot_cnv_counts_vs_gc_bias.py's docstring
for a full example invocation with multiple cohorts.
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

# Sentinel value meaning "no whitelist / no gc-critical-samples file for this cohort"
NONE_TOKEN = "NONE"


def find_motif_tsv(sample, str_dirs):
    for d in str_dirs:
        candidate = Path(d) / f"{sample}.motif.tsv"
        if candidate.is_file():
            return candidate
    return None


def count_motifs(motif_tsv_path):
    """Count variant rows in a *.motif.tsv file, excluding the header."""
    with open(motif_tsv_path) as fh:
        return sum(1 for _ in fh) - 1


def load_cohort(gc_bias_tsv, sample_whitelist, gc_critical_samples, str_dirs):
    gc_df = pd.read_csv(gc_bias_tsv, sep="\t")
    gc_df.columns = ["sample", "gc_bias"]

    if sample_whitelist and sample_whitelist != NONE_TOKEN:
        whitelist = [line.strip() for line in Path(sample_whitelist).read_text().splitlines() if line.strip()]
        missing_from_tsv = sorted(set(whitelist) - set(gc_df["sample"]))
        if missing_from_tsv:
            print(f"WARNING: {len(missing_from_tsv)} whitelisted sample(s) not found in {gc_bias_tsv}: {missing_from_tsv}", file=sys.stderr)
        gc_df = gc_df[gc_df["sample"].isin(whitelist)].reset_index(drop=True)
        print(f"Restricted to sample whitelist: {len(gc_df)}/{len(whitelist)} samples found")

    critical = set()
    if gc_critical_samples and gc_critical_samples != NONE_TOKEN:
        crit_path = Path(gc_critical_samples)
        if crit_path.is_file():
            critical = {line.strip() for line in crit_path.read_text().splitlines() if line.strip()}

    counts = []
    missing = []
    for sample in gc_df["sample"]:
        motif_tsv = find_motif_tsv(sample, str_dirs)
        if motif_tsv is None:
            missing.append(sample)
            counts.append(pd.NA)
            continue
        counts.append(count_motifs(motif_tsv))

    gc_df["motif_count"] = counts
    gc_df["gc_critical"] = gc_df["sample"].isin(critical)

    if missing:
        print(f"WARNING: no .motif.tsv file found for {len(missing)} sample(s), left blank in output: {missing}", file=sys.stderr)

    return gc_df


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--label", nargs="+", required=True, help="One label per cohort (used in console output only)")
    parser.add_argument("--gc-bias-tsv", nargs="+", required=True, help="One two-column (sample, GC-bias score) TSV per cohort")
    parser.add_argument(
        "--sample-whitelist",
        nargs="+",
        default=None,
        help=f"One sample-whitelist file per cohort (one sample ID per line), or '{NONE_TOKEN}' for a cohort with no restriction",
    )
    parser.add_argument(
        "--gc-critical-samples",
        nargs="+",
        default=None,
        help=f"One GC-critical-samples file per cohort to highlight, or '{NONE_TOKEN}' to disable for a cohort",
    )
    parser.add_argument("--output-plot", nargs="+", required=True, help="One output plot path per cohort")
    parser.add_argument("--output-counts", nargs="+", required=True, help="One output counts TSV path per cohort")
    parser.add_argument("--output-stats", nargs="+", required=True, help="One output correlation-stats path per cohort")
    parser.add_argument(
        "--str-dirs",
        nargs="+",
        default=DEFAULT_STR_DIRS,
        help="Directories to search (in order) for each sample's <sample>.motif.tsv ExpansionHunterDenovo output (shared across all cohorts)",
    )
    parser.add_argument(
        "--log-y",
        action="store_true",
        help="Plot the STR motif count axis on a log scale",
    )
    args = parser.parse_args()

    n = len(args.label)
    lists = {
        "gc_bias_tsv": args.gc_bias_tsv,
        "output_plot": args.output_plot,
        "output_counts": args.output_counts,
        "output_stats": args.output_stats,
    }
    for name, values in lists.items():
        if len(values) != n:
            parser.error(f"--{name.replace('_', '-')} must have {n} value(s) to match --label, got {len(values)}")
    sample_whitelists = args.sample_whitelist if args.sample_whitelist is not None else [NONE_TOKEN] * n
    gc_critical_lists = args.gc_critical_samples if args.gc_critical_samples is not None else [NONE_TOKEN] * n
    if len(sample_whitelists) != n:
        parser.error(f"--sample-whitelist must have {n} value(s) to match --label, got {len(sample_whitelists)}")
    if len(gc_critical_lists) != n:
        parser.error(f"--gc-critical-samples must have {n} value(s) to match --label, got {len(gc_critical_lists)}")

    # --- Load + count every cohort first ---
    cohorts = []
    for i, label in enumerate(args.label):
        print(f"=== Cohort: {label} ===")
        gc_df = load_cohort(
            args.gc_bias_tsv[i], sample_whitelists[i], gc_critical_lists[i], args.str_dirs,
        )
        gc_df.to_csv(args.output_counts[i], sep="\t", index=False)

        plot_df = gc_df.dropna(subset=["motif_count"]).copy()
        plot_df["motif_count"] = plot_df["motif_count"].astype(int)
        plot_df["status"] = plot_df["gc_critical"].map({True: "excluded (GC-critical)", False: "retained"})

        # Spearman rank correlation: robust to non-linearity/skew and to ties
        # at gc_bias == 0; doesn't assume linearity/normality like Pearson would.
        rho, p_value = spearmanr(plot_df["gc_bias"], plot_df["motif_count"])
        stats_text = f"Spearman's rho = {rho:.3f} (p = {p_value:.2e}, n = {len(plot_df)})"
        print(stats_text)
        Path(args.output_stats[i]).write_text(stats_text + "\n")

        cohorts.append({
            "label": label,
            "plot_df": plot_df,
            "stats_text": stats_text,
            "output_plot": args.output_plot[i],
        })

    # --- Shared axis limits, computed from the max/min across ALL cohorts ---
    x_max = max(c["plot_df"]["gc_bias"].max() for c in cohorts)
    y_max = max(c["plot_df"]["motif_count"].max() for c in cohorts)
    y_min = min(c["plot_df"]["motif_count"].min() for c in cohorts)
    xlim = (-0.02 * x_max, x_max * 1.05)
    ylim = (y_min * 0.9, y_max * 1.1) if args.log_y else (0, y_max * 1.05)
    print(f"Shared axis limits across {n} cohort(s): xlim={xlim}, ylim={ylim}")

    # --- Plot each cohort with the shared limits ---
    sns.set_theme(style="whitegrid", rc={
        "axes.labelsize": 13,
        "axes.titlesize": 13,
        "xtick.labelsize": 12,
        "ytick.labelsize": 12,
        "legend.fontsize": 12,
        "legend.title_fontsize": 13,
    })
    for c in cohorts:
        plt.figure(figsize=(8, 6))
        ax = sns.scatterplot(
            data=c["plot_df"],
            x="gc_bias",
            y="motif_count",
            hue="status",
            hue_order=["retained", "excluded (GC-critical)"],
            palette={"retained": "grey", "excluded (GC-critical)": "red"},
            alpha=0.8,
            s=60,
        )
        if args.log_y:
            ax.set_yscale("log")
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.set_xlabel("GC-bias score")
        ax.set_ylabel("Number of denovo STR motif calls per sample")
        ax.legend(title="Sample status")
        ax.text(
            0.03, 0.97, c["stats_text"],
            transform=ax.transAxes,
            ha="left", va="top",
            fontsize=11,
            bbox=dict(boxstyle="round", facecolor="white", alpha=0.8, edgecolor="grey"),
        )
        plt.tight_layout()
        plt.savefig(c["output_plot"], dpi=300)
        plt.close()
        print(f"Wrote plot for cohort '{c['label']}' to {c['output_plot']}")


if __name__ == "__main__":
    main()
