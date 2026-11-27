#!/usr/bin/env python3
"""
Flag case libraries with marked GC bias (thesis Section 2.2.3).

The cut-off is the mean GC-bias score of the reference controls (the 1000 Genomes NFE controls in
the thesis). Every case library whose score exceeds it is written to the output list, which
becomes part of `samples_to_exclude` in the workflow configs. Controls are not filtered.

Both inputs are score tables written by ../scripts/compute_gc_bias_score.py (columns `list1` =
sample ID, `list2` = fraction of 20-70 % GC bins with |log2(observed/expected)| > 0.5).

Example:
  python flag_gc_biased_samples.py --control-scores controls_gc_bias.tsv \\
      --case-scores cases_gc_bias.tsv --output gc_critical_samples.txt
"""
import argparse

import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--control-scores", required=True, help="GC-bias scores of the reference controls")
    parser.add_argument("--case-scores", required=True, help="GC-bias scores of the case libraries")
    parser.add_argument("--output", required=True, help="Flagged case IDs, one per line")
    args = parser.parse_args()

    controls = pd.read_csv(args.control_scores, sep="\t")
    cases = pd.read_csv(args.case_scores, sep="\t")

    cutoff = controls["list2"].mean()
    print(f"Controls: n = {len(controls)}, without biased bins: {(controls['list2'] == 0).sum()}, "
          f"mean score (cut-off) = {cutoff:.6f}, SD = {controls['list2'].std():.6f}")

    flagged = cases[cases["list2"] > cutoff].sort_values("list1")
    flagged["list1"].to_csv(args.output, index=False, header=False)
    print(f"Cases: n = {len(cases)}, flagged: {len(flagged)} -> {args.output}")


if __name__ == "__main__":
    main()
