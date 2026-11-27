#!/usr/bin/env python3
"""
Manhattan plot of the REGENIE single-variant association results (thesis Section 2.3.1;
Figures 9, 11 and 13) and the variants with the smallest P-values (Tables 8, 10 and 12).

Variants are placed on a continuous coordinate built from the cumulative GRCh38 contig lengths
(.fai index of the reference FASTA), restricted to chr1-22 and chrX (chrY excluded). The dashed
line marks P = 5e-8; the three most significant variants are labelled with chromosome and
position.

Input: the REGENIE step 2 single-variant output of snakefile_snps (<out_dir>/snp_<phenotype>.regenie).

Example:
  python manhattan_single_variant.py --regenie results/snp/snp_Case.regenie \\
      --reference-fai path/to/Homo_sapiens_assembly38.fasta.fai \\
      --output-plot manhattan_fALS.png --output-top top_variants_fALS.tsv
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ALPHA_GWAS = 5e-8
CHROMOSOMES = [str(i) for i in range(1, 23)] + ["X"]


def place_labels(ax, rows, xcol, ycol, textfmt, px_step=12, angle_deg=30, max_tries=200):
    """Place labels along a diagonal; move a label further along it while it overlaps another."""
    theta = np.deg2rad(angle_deg)
    dx_px, dy_px = px_step * np.cos(theta), px_step * np.sin(theta)
    fig = ax.figure
    renderer = fig.canvas.get_renderer()
    placed = []
    for _, row in rows.iterrows():
        x0, y0 = ax.transData.transform((row[xcol], row[ycol]))
        text = textfmt.format(**row)
        for k in range(max_tries):
            x, y = ax.transData.inverted().transform((x0 + k * dx_px, y0 + k * dy_px))
            txt = ax.text(x, y, text, rotation=angle_deg, ha="left", va="bottom", fontsize=6)
            fig.canvas.draw()
            bbox = txt.get_window_extent(renderer=renderer)
            if any(bbox.overlaps(b) for b in placed):
                txt.remove()
            else:
                placed.append(bbox)
                break


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--regenie", required=True, help="REGENIE step 2 single-variant result file")
    parser.add_argument("--reference-fai", required=True, help=".fai index of the GRCh38 reference FASTA")
    parser.add_argument("--output-plot", required=True, help="Manhattan plot (PNG, 600 dpi)")
    parser.add_argument("--output-top", help="Optional TSV with the variants with the smallest P-values")
    parser.add_argument("--n-top", type=int, default=3, help="Number of labelled/listed variants (default 3)")
    args = parser.parse_args()

    df = pd.read_csv(args.regenie, sep=r"\s+", comment="#")
    df["P"] = 10 ** (-df["LOG10P"])
    df["CHROM"] = df["CHROM"].astype(str).replace({"23": "X", "24": "Y"}).str.replace(r"^chr", "", regex=True)

    fai = pd.read_csv(args.reference_fai, sep="\t", header=None, usecols=[0, 1],
                      names=["CHROM_RAW", "length"], dtype={"CHROM_RAW": str, "length": int})
    fai["CHROM"] = fai["CHROM_RAW"].str.replace(r"^chr", "", regex=True)
    fai = fai[fai["CHROM"].isin(CHROMOSOMES)].copy()
    fai["order"] = fai["CHROM"].map({c: i for i, c in enumerate(CHROMOSOMES)})
    fai = fai.sort_values("order")
    chrom_order = fai["CHROM"].tolist()
    chrom_sizes = dict(zip(fai["CHROM"], fai["length"]))

    df = df[df["CHROM"].isin(chrom_order)].copy()
    df["GENPOS"] = pd.to_numeric(df["GENPOS"], errors="coerce")
    df = df.dropna(subset=["GENPOS"])

    offsets, run = {}, 0
    for chrom in chrom_order:
        offsets[chrom] = run
        run += chrom_sizes[chrom]
    df["pos_cum"] = df["GENPOS"] + df["CHROM"].map(offsets)
    ticks = [offsets[c] + chrom_sizes[c] / 2 for c in chrom_order]

    df["minus_log10P"] = -np.log10(df["P"])
    top = df.nsmallest(args.n_top, "P").copy()
    top[["chr", "pos", "rest"]] = top["ID"].str.strip().str.split(":", n=2, expand=True)

    fig, ax = plt.subplots(figsize=(10, 4))
    ax.scatter(df["pos_cum"], df["LOG10P"], s=3, alpha=0.6)
    ax.axhline(-np.log10(ALPHA_GWAS), linestyle="--", linewidth=1)
    for chrom in chrom_order[1:]:
        ax.axvline(offsets[chrom], color="grey", linewidth=0.3)
    place_labels(ax, top, xcol="pos_cum", ycol="minus_log10P", textfmt="{chr}: {pos}")
    ax.set_xticks(ticks)
    ax.set_xticklabels(chrom_order, fontsize=8)
    ax.set_xlabel("Chromosome (continuous coordinate)")
    ax.set_ylabel("-log10(p)")
    plt.tight_layout()
    plt.savefig(args.output_plot, dpi=600)

    print(f"{len(df)} variants plotted -> {args.output_plot}")
    columns = [c for c in ["ID", "CHROM", "GENPOS", "ALLELE0", "ALLELE1", "A1FREQ", "N", "BETA", "SE", "P"]
               if c in top.columns]
    print(top[columns].to_string(index=False))
    if args.output_top:
        top[columns].to_csv(args.output_top, sep="\t", index=False)


if __name__ == "__main__":
    main()
