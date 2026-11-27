#!/usr/bin/env python3
"""
Compare per-sample variant counts between case cohorts and controls (thesis Section 2.3.6;
Tables 6 and 7, Figures 7 and 8).

Reads the per-sample count tables written by count_variants.sh, named
<counts_dir>/<class>_<label>.tsv (class: snv, mt, sv, str_motif, str_locus or cnv; label: cohort
label given with --control / --cases). Only samples with status
"keep" are used. For every variant class it reports mean and SD (n-1) per cohort and the P-value
of a two-sided Mann-Whitney U test of each case cohort against the controls (unadjusted), and draws
the per-sample counts with seaborn.swarmplot.

Example (German cohorts):
  python variant_count_statistics.py --counts-dir counts --control control --cases fALS FTD \\
      --out-dir variant_counts
Example (Egyptian cohort, controls coloured by data source):
  python variant_count_statistics.py --counts-dir counts --control control --cases ALS \\
      --colour-groups control_sources.tsv --out-dir variant_counts_egypt

Outputs in --out-dir: variant_count_statistics.tsv (class, cohort, n, mean, sd, p_mwu) and one
swarm plot per class, swarmplot_<class>.png (600 dpi).
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from scipy.stats import mannwhitneyu

# (variant class, count table, column, y-axis label), in the panel order of Figures 7 and 8
VARIABLES = [
    ("SNV", "snv", "snvs", "number of SNVs per sample"),
    ("InDel", "snv", "indels", "number of InDel variants per sample"),
    ("TiTv", "snv", "titv", "Ti/Tv ratio per sample"),
    ("mtSNV", "mt", "count", "number of mtSNVs per sample"),
    ("SV", "sv", "count", "number of SVs per sample"),
    ("STR_motif", "str_motif", "count", "number of STR motif variants per sample"),
    ("STR_locus", "str_locus", "count", "number of STR locus variants per sample"),
    ("CNV", "cnv", "count", "number of CNVs per sample"),
]
CASE_COLOURS = ["#0072B2", "#D55E00", "#CC79A7", "#E69F00"]
CONTROL_COLOUR = "#009E73"
EXTRA_COLOURS = ["#D55E00", "#CC79A7", "#E69F00"]


def load(counts_dir, table, label):
    path = Path(counts_dir) / f"{table}_{label}.tsv"
    if not path.is_file():
        return None
    df = pd.read_csv(path, sep="\t")
    df = df[df["status"] == "keep"].copy()
    df["cohort"] = label
    return df


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--counts-dir", required=True, help="Folder with the count_variants.sh tables")
    parser.add_argument("--control", required=True, help="Label of the control cohort")
    parser.add_argument("--cases", nargs="+", required=True, help="Labels of the case cohorts")
    parser.add_argument("--colour-groups",
                        help="Optional sample <TAB> group table; listed samples are coloured by group "
                             "(e.g. public-repository controls)")
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    cohorts = args.cases + [args.control]

    colour_groups = {}
    if args.colour_groups:
        cg = pd.read_csv(args.colour_groups, sep="\t", header=None, names=["sample", "group"])
        colour_groups = dict(zip(cg["sample"].astype(str), cg["group"]))
    palette = {label: CASE_COLOURS[i] for i, label in enumerate(args.cases)}
    palette[args.control] = CONTROL_COLOUR
    for i, group in enumerate(sorted(set(colour_groups.values()) - set(palette))):
        palette[group] = EXTRA_COLOURS[i]

    rows = []
    for name, table, column, axis_label in VARIABLES:
        frames = [load(args.counts_dir, table, label) for label in cohorts]
        if any(f is None for f in frames):
            print(f"Skipping {name}: not all {table}_<label>.tsv tables found", file=sys.stderr)
            continue
        df = pd.concat(frames, ignore_index=True)
        control_values = df.loc[df["cohort"] == args.control, column].dropna()

        for label in cohorts:
            values = df.loc[df["cohort"] == label, column].dropna()
            p = None
            if label != args.control:
                p = mannwhitneyu(values, control_values, alternative="two-sided", method="auto").pvalue
            rows.append({"class": name, "cohort": label, "n": len(values), "mean": values.mean(),
                         "sd": values.std(ddof=1), "p_mwu": p})

        df["colour"] = [colour_groups.get(str(s), c) for s, c in zip(df["sample"], df["cohort"])]
        sns.set(style="whitegrid")
        plt.figure(figsize=(10, 7))
        ax = sns.swarmplot(data=df, x="cohort", y=column, hue="colour", order=cohorts,
                           dodge=False, size=3, palette=palette)
        fontsize = 18
        ax.set_xlabel("", fontsize=fontsize)
        ax.set_ylabel(axis_label, fontsize=fontsize)
        ax.tick_params(axis="both", labelsize=fontsize)
        ax.yaxis.get_offset_text().set_fontsize(fontsize)
        if ax.get_legend() is not None:
            ax.get_legend().remove()
        plt.tight_layout()
        plt.savefig(out_dir / f"swarmplot_{name}.png", dpi=600)
        plt.close()

    stats = pd.DataFrame(rows)
    stats.to_csv(out_dir / "variant_count_statistics.tsv", sep="\t", index=False)
    print(stats.to_string(index=False))


if __name__ == "__main__":
    main()
