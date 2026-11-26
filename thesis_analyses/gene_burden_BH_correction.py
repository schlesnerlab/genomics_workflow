#!/usr/bin/env python3
"""
Benjamini-Hochberg FDR correction for the REGENIE gene-burden association
tests (SNV/InDel gene-burden, sections 3.1.4/3.1.5/3.1.6), replacing the
Bonferroni cut-off derived from the total GENCODE v45 gene count (63 187).

For each cohort x mask, BH is applied within the mask (pooling its three
AF thresholds, matching one Manhattan plot = one test family) and, for
reference, also pooled across all five masks of a cohort. Neither changes
the substantive conclusion (no gene reaches significance in any cohort),
but removes the Bonferroni threshold derived from the GENCODE gene
universe rather than the number of tests actually performed.

Also regenerates the 15 gene-burden Manhattan plots (5 masks x 3 cohorts)
using the plotting logic from regenie/manhattan_qq_2.ipynb verbatim, with
the P = 5e-8 dashed significance line removed. The y-axis is locked to the
same height the line used to enforce, so the plots stay visually
comparable to the originals.
"""

import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from statsmodels.stats.multitest import multipletests

# ----- paths -----------------------------------------------------------
REGENIE_DIR = "/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/regenie"
FAI_PATH = (
    "/hpc/gpfs2/home/u/frajonas/references_hg38/Homo_sapiens/GATK/GRCh38/"
    "Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta.fai"
)
OUT_DIR = "/hpc/gpfs2/scratch/g/bioinf-neuro/frajonas/review_output/gene_burden_BH"
TABLES_DIR = os.path.join(OUT_DIR, "tables")
FIGURES_DIR = os.path.join(OUT_DIR, "figures")

MASKS = ["plof", "mis_hard", "mis_soft", "spl_hard", "spl_soft"]

# cohort -> (regenie file template, phenotype suffix in ID column)
COHORTS = {
    "fALS": os.path.join(REGENIE_DIR, "results_fALS", "fALS_gene_{mask}_ALS.regenie"),
    "FTD": os.path.join(REGENIE_DIR, "results_FTD", "FTD_gene_{mask}_FTD.regenie"),
    "egypt": os.path.join(REGENIE_DIR, "results", "egypt_sALS_gene_{mask}_ALS.regenie"),
}

ALPHA_GWAS_LINE = 5e-8  # the line removed from the burden-test plots (kept only for y-axis height)
Q_SIG = 0.05


# ----- FDR ---------------------------------------------------------------

def load_regenie(path):
    df = pd.read_csv(path, sep=r"\s+", comment="#")
    n_failed = df["LOG10P"].isna().sum()
    if n_failed:
        print(f"  {os.path.basename(path)}: dropping {n_failed} non-converged "
              f"test(s) (EXTRA=TEST_FAIL, no P-value) before BH correction")
    df = df.dropna(subset=["LOG10P"]).reset_index(drop=True)
    df["P"] = 10 ** (-df["LOG10P"])
    gene_mask_af = df["ID"].str.split(".", n=2, expand=True)
    df["gene"] = gene_mask_af[0]
    df["AF_threshold"] = gene_mask_af[2]
    return df


def run_fdr():
    os.makedirs(TABLES_DIR, exist_ok=True)
    all_cohorts = []

    for cohort, template in COHORTS.items():
        per_mask_frames = []
        for mask in MASKS:
            path = template.format(mask=mask)
            df = load_regenie(path)
            df["cohort"] = cohort
            df["mask"] = mask

            # BH within this mask (pools the 3 AF thresholds -> matches one Manhattan plot)
            _, q_mask, _, _ = multipletests(df["P"], method="fdr_bh")
            df["q_within_mask"] = q_mask

            per_mask_frames.append(df)

        cohort_df = pd.concat(per_mask_frames, ignore_index=True)

        # BH pooled across all 5 masks of this cohort, for reference
        _, q_cohort, _, _ = multipletests(cohort_df["P"], method="fdr_bh")
        cohort_df["q_within_cohort"] = q_cohort

        cols = ["cohort", "mask", "gene", "AF_threshold", "N", "BETA", "SE",
                "CHISQ", "P", "LOG10P", "q_within_mask", "q_within_cohort"]
        cohort_df = cohort_df[cols].sort_values(["mask", "P"])

        out_path = os.path.join(TABLES_DIR, f"{cohort}_gene_burden_BH.tsv")
        cohort_df.to_csv(out_path, sep="\t", index=False)

        n_sig_mask = int((cohort_df["q_within_mask"] < Q_SIG).sum())
        n_sig_cohort = int((cohort_df["q_within_cohort"] < Q_SIG).sum())
        print(f"[{cohort}] wrote {out_path}  "
              f"(m={len(cohort_df)}, min P={cohort_df['P'].min():.3e}, "
              f"n_sig q_within_mask<{Q_SIG}={n_sig_mask}, "
              f"n_sig q_within_cohort<{Q_SIG}={n_sig_cohort})")

        all_cohorts.append(cohort_df)

    combined = pd.concat(all_cohorts, ignore_index=True)
    combined_path = os.path.join(TABLES_DIR, "all_cohorts_gene_burden_BH.tsv")
    combined.to_csv(combined_path, sep="\t", index=False)
    print(f"wrote {combined_path}")


# ----- Manhattan plots (verbatim logic from manhattan_qq_2.ipynb) --------

def diag_labels_in_pixels(ax, rows, xcol, ycol, textfmt,
                           px_step=12, angle_deg=45, max_tries=100,
                           right_margin_px=30):
    """
    Place labels; if they overlap, move them along 'angle_deg' by
    'px_step' pixels each try. The dot itself never moves.

    If the diagonal path would push a label past the right edge of the
    axes, the horizontal component is clamped there and the remaining
    steps continue climbing straight up instead (there is normally ample
    headroom above the data), rather than growing the plot to fit the label.
    """
    theta = np.deg2rad(angle_deg)
    dx_px = px_step * np.cos(theta)
    dy_px = px_step * np.sin(theta)

    fig = ax.figure
    renderer = fig.canvas.get_renderer()
    placed = []
    x_right_limit = ax.transData.transform((ax.get_xlim()[1], 0))[0] - right_margin_px

    for _, row in rows.iterrows():
        x0_disp, y0_disp = ax.transData.transform((row[xcol], row[ycol]))
        text = textfmt.format(**row)

        for k in range(max_tries):
            x_disp = x0_disp + k * dx_px
            y_disp = y0_disp + k * dy_px
            clamped = x_disp > x_right_limit
            if clamped:
                # convert the horizontal overflow into extra vertical climb,
                # and anchor the label by its right edge so it still reads
                # fully inside the axes instead of growing the plot.
                y_disp += x_disp - x_right_limit
                x_disp = x_right_limit
            x_data, y_data = ax.transData.inverted().transform((x_disp, y_disp))
            txt = ax.text(x_data, y_data, text, rotation=angle_deg,
                          ha=("right" if clamped else "left"), va="bottom", fontsize=6)

            fig.canvas.draw()
            bbox = txt.get_window_extent(renderer=renderer)

            if any(bbox.overlaps(b) for b in placed):
                txt.remove()
            else:
                placed.append(bbox)
                break

    fig.canvas.draw_idle()


def load_fai():
    fai = pd.read_csv(FAI_PATH, sep="\t", header=None, usecols=[0, 1],
                       names=["CHROM_RAW", "length"],
                       dtype={"CHROM_RAW": str, "length": int})
    fai["CHROM"] = fai["CHROM_RAW"].str.replace(r"^chr", "", regex=True)
    allowed = [str(i) for i in range(1, 23)] + ["X"]
    fai = fai[fai["CHROM"].isin(allowed)].copy()

    def sort_key(ch):
        try:
            return (0, int(ch))
        except ValueError:
            return (1, {"X": 23}[ch])

    fai = fai.sort_values("CHROM", key=lambda s: s.apply(sort_key))
    chrom_order = fai["CHROM"].tolist()
    chrom_sizes = dict(zip(fai["CHROM"], fai["length"]))
    return chrom_order, chrom_sizes


def plot_manhattan(regenie_path, out_png, chrom_order, chrom_sizes):
    df = pd.read_csv(regenie_path, sep=r"\s+", comment="#")
    df["P"] = 10 ** (-df["LOG10P"])
    df["CHROM"] = df["CHROM"].astype(str).replace({"23": "X", "24": "Y"})

    if "#CHROM" in df.columns and "CHROM" not in df.columns:
        df = df.rename(columns={"#CHROM": "CHROM"})
    df["CHROM"] = df["CHROM"].astype(str).str.replace(r"^chr", "", regex=True)
    df = df[df["CHROM"].isin(chrom_order)].copy()

    df["GENPOS"] = pd.to_numeric(df["GENPOS"], errors="coerce")
    df = df.dropna(subset=["GENPOS"])

    offsets, run = {}, 0
    for chrom in chrom_order:
        offsets[chrom] = run
        run += chrom_sizes[chrom]

    df["pos_cum"] = df["GENPOS"] + df["CHROM"].map(offsets)
    ticks = [offsets[c] + chrom_sizes[c] / 2 for c in chrom_order]
    labels = chrom_order

    df["minus_log10P"] = -np.log10(df["P"])
    top3 = df.nsmallest(3, "P")
    top3[["gene", "filter", "AF"]] = (
        top3["ID"].str.strip().str.split(".", n=2, expand=True)
    )

    fig, ax = plt.subplots(figsize=(10, 4))
    ax.scatter(df["pos_cum"], df["minus_log10P"], s=3, alpha=0.6)

    # Draw the old GWAS line only so autoscale reserves its height, then drop it.
    sig_line = ax.axhline(-np.log10(ALPHA_GWAS_LINE), linestyle="--", linewidth=1)

    for chrom in chrom_order[1:]:
        ax.axvline(offsets[chrom], color="grey", linewidth=0.3)

    diag_labels_in_pixels(
        ax, top3,
        xcol="pos_cum", ycol="minus_log10P",
        textfmt="{gene}: {AF}",
        px_step=2, angle_deg=30, max_tries=200,
    )

    fig.canvas.draw()
    ylim = ax.get_ylim()
    sig_line.remove()
    ax.set_ylim(ylim)

    ax.set_xticks(ticks)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_xlabel("Chromosome (continuous coordinate)")
    ax.set_ylabel("-log10(p)")
    plt.tight_layout()
    plt.savefig(out_png, dpi=600)
    plt.close(fig)
    print(f"wrote {out_png}")


def run_plots():
    os.makedirs(FIGURES_DIR, exist_ok=True)
    chrom_order, chrom_sizes = load_fai()
    for cohort, template in COHORTS.items():
        for mask in MASKS:
            regenie_path = template.format(mask=mask)
            out_png = os.path.join(FIGURES_DIR, f"manhatten_{cohort}_{mask}.png")
            plot_manhattan(regenie_path, out_png, chrom_order, chrom_sizes)


if __name__ == "__main__":
    run_fdr()
    run_plots()
