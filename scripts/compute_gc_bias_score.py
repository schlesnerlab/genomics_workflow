#!/usr/bin/env python3
"""
Compute a per-sample GC-bias score from deepTools computeGCBias output.

Input: for every sample ID in --sample-list, the file <freq-dir>/<sample>.txt
written by `computeGCBias --GCbiasFrequenciesFile` (space-separated, no
header, one row per GC base count of a fragment, i.e. from 0% to 100% GC;
columns: observed read count, expected count from the genome, and their
scaled observed/expected ratio, which deepTools sets to 1 where either count
is 0).

Score, per sample:
  1. Read the 3rd column (observed/expected ratio).
  2. log2-transform it.
  3. Keep only the rows from 20% to 70% of the file length (i.e. roughly the
     20-70% GC range), to avoid the noisy low-/high-GC extremes.
  4. Score = fraction of those rows with |log2(obs/exp)| > 0.5, i.e. GC
     contents whose coverage deviates more than ~1.4-fold from expectation.
The score ranges from 0 (no deviating GC bin) to 1 (all bins deviate).

Output: a TSV with a header line and two columns, `list1` (sample ID) and
`list2` (score), sorted by score in descending order. Samples without a
frequency file are skipped with a warning on stderr.

No sample-level cut-off is applied: the output lists the score of every
sample. To build a `samples_to_exclude` file for the workflow (one sample ID
per line, no header), choose a score threshold and keep the IDs above it,
e.g.  awk -F'\\t' 'NR > 1 && $2 > THRESHOLD {print $1}' scores.tsv

The output TSV is also the --gc-bias-tsv input of the GC-bias QC plots in
thesis_analyses/.

Example:
  python compute_gc_bias_score.py \\
    --freq-dir path/to/computeGCBias_frequencies \\
    --sample-list path/to/samples.txt \\
    --output path/to/gc_bias_scores.tsv
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Bounds of the retained row range, as fractions of the file length
# (not score cut-offs).
MIN_THRESHOLD = 0.2
MAX_THRESHOLD = 0.7


def compute_score(freq_file):
    data = pd.read_csv(freq_file, sep=" ", usecols=[2], header=None).squeeze("columns")
    log2_data = np.log2(data)
    n = len(log2_data)
    middle = log2_data[int(n * MIN_THRESHOLD):int(n * MAX_THRESHOLD)]
    return float((middle.abs() > 0.5).sum() / len(middle))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--freq-dir",
        required=True,
        help="Directory containing deepTools computeGCBias --GCbiasFrequenciesFile output, one <sample>.txt per sample",
    )
    parser.add_argument("--sample-list", required=True, help="File with one sample ID per line")
    parser.add_argument(
        "--output",
        required=True,
        help="Output TSV: header line, then sample ID (column 'list1') and GC-bias score (column 'list2'), sorted by score descending",
    )
    args = parser.parse_args()

    samples = [line.strip() for line in Path(args.sample_list).read_text().splitlines() if line.strip()]
    freq_dir = Path(args.freq_dir)

    rows = []
    missing = []
    for sample in samples:
        freq_file = freq_dir / f"{sample}.txt"
        if not freq_file.is_file():
            missing.append(sample)
            continue
        rows.append((sample, compute_score(freq_file)))

    if missing:
        print(f"WARNING: no freq file for {len(missing)} sample(s): {missing}", file=sys.stderr)

    df = pd.DataFrame(rows, columns=["list1", "list2"]).sort_values("list2", ascending=False)
    df.to_csv(args.output, sep="\t", index=False)
    print(f"Wrote {len(df)}/{len(samples)} sample scores to {args.output}")


if __name__ == "__main__":
    main()
