#!/usr/bin/env python3
"""
Compute the per-sample GC-bias score, following the exact methodology used in
GC_bias/analyze_freq.ipynb to produce the other gc_biased_*.tsv files
(e.g. gc_biased_wo_egypt.tsv, gc_biased_egypt_reference.tsv):

  1. Read the 3rd column (observed/expected read ratio) of each sample's
     deepTools computeGCBias --GCbiasFrequencies output
     (GC_bias/freq/<sample>.txt).
  2. log2-transform that column.
  3. Keep only the middle portion of the file (index 20%-70% of its length),
     to avoid the noisy low-/high-GC extremes.
  4. Score = fraction of |log2(obs/exp)| > 0.5 within that middle portion.

Use this for cohorts that don't already have a precomputed gc_biased_*.tsv
(e.g. the caucasian reference/control cohort), then feed the resulting TSV
into plot_cnv_counts_vs_gc_bias.py / plot_str_counts_vs_gc_bias.py via
--gc-bias-tsv.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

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
        default="/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/GC_bias/freq",
        help="Directory containing deepTools computeGCBias --GCbiasFrequencies output, one <sample>.txt per sample",
    )
    parser.add_argument("--sample-list", required=True, help="File with one sample ID per line")
    parser.add_argument(
        "--output",
        required=True,
        help="Output TSV (list1/list2 columns, matching the existing gc_biased_*.tsv files)",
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
