#!/usr/bin/env python3
"""
Genome-wide mean coverage per sample and its histogram (thesis Section 2.2.2; Figures 4 and 5).

Per sample, the mosdepth region file written by nf-core/sarek
(<sarek_outdir>/reports/mosdepth/<sample>/<sample>.recal.regions.bed.gz) is restricted to the main
chromosomes (chr1-22, chrX, chrY) and the genome-wide mean coverage is taken as the mean of the
per-region mean depths (4th column). The cohort N, mean and SD (n-1) are printed and the
per-sample values are drawn with seaborn.histplot.

Example (Figure 4A, then Figure 5 with the GC-biased cases excluded):
  python mean_coverage_histogram.py --mosdepth-dir path/to/results_case/reports/mosdepth \\
      --samples cases.txt --output-plot coverage_cases.png --output-tsv coverage_cases.tsv
  python mean_coverage_histogram.py --mosdepth-dir path/to/results_case/reports/mosdepth \\
      --samples cases.txt --exclude gc_critical_samples.txt \\
      --output-plot coverage_cases_wo_gc_biased.png --output-tsv coverage_cases_wo_gc_biased.tsv
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

MAIN_CHROMOSOMES = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}


def mean_coverage(regions_file):
    data = pd.read_csv(regions_file, sep="\t", header=None, compression="gzip")
    data = data[data[0].astype(str).isin(MAIN_CHROMOSOMES)]
    return float(data.iloc[:, 3].mean())


def read_ids(path):
    return [line.strip() for line in Path(path).read_text().splitlines() if line.strip()]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--mosdepth-dir", required=True,
                        help="nf-core/sarek reports/mosdepth folder (one sub-folder per sample)")
    parser.add_argument("--samples", required=True, help="Sample IDs, one per line")
    parser.add_argument("--exclude", help="Sample IDs to leave out, one per line (optional)")
    parser.add_argument("--output-plot", required=True, help="Histogram (PNG, 600 dpi)")
    parser.add_argument("--output-tsv", required=True, help="Per-sample mean coverage (sample, mean_coverage)")
    args = parser.parse_args()

    samples = read_ids(args.samples)
    excluded = set(read_ids(args.exclude)) if args.exclude else set()
    kept = [s for s in samples if s not in excluded]
    print(f"Total IDs: {len(samples)}, excluded: {len(samples) - len(kept)}, keeping: {len(kept)}")

    rows, missing = [], []
    for sample in kept:
        regions = Path(args.mosdepth_dir) / sample / f"{sample}.recal.regions.bed.gz"
        if not regions.is_file():
            missing.append(sample)
            continue
        rows.append((sample, mean_coverage(regions)))
    if missing:
        print(f"WARNING: no mosdepth file for {len(missing)} sample(s)", file=sys.stderr)

    df = pd.DataFrame(rows, columns=["sample", "mean_coverage"])
    df.to_csv(args.output_tsv, sep="\t", index=False)

    n = len(df)
    if n == 0:
        sys.exit("No values loaded; nothing to summarise.")
    mean = df["mean_coverage"].mean()
    sd = df["mean_coverage"].std(ddof=1) if n > 1 else 0.0
    print(f"Files processed: {n}\nMean           : {mean:.6f}\nSD             : {sd:.6f}")

    sns.set(style="whitegrid")
    plt.figure(figsize=(10, 6))
    sns.histplot(data=df, x="mean_coverage")
    plt.xlabel("genome-wide mean coverage", fontsize=18)
    plt.ylabel("Count", fontsize=18)
    plt.title(f"Distribution of Mean Coverage (N={n})", fontsize=20)
    plt.tick_params(axis="both", which="major", labelsize=14)
    plt.tight_layout()
    plt.savefig(args.output_plot, dpi=600)
    print(f"Plot saved to: {args.output_plot}")


if __name__ == "__main__":
    main()
