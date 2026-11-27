# PCA plots and ancestry outliers (thesis Section 2.2.1; Figures 2, 3 and 6).
#
# Reads the PLINK 2 PCA of the combined case/control cohort (pca_results.eigenvec and
# pca_results.eigenval, written by rule plink2_pca in snakefile_snps), plots PC1 vs PC2 with
# ggplot2 and flags samples beyond 1.5 x IQR of PC1 or PC2 as ancestry outliers.
#
# Usage:
#   Rscript PCA.R <pca_dir> <case_label> <out_dir> [sample_map] [groups.tsv]
#     <pca_dir>     folder with pca_results.eigenvec and pca_results.eigenval
#     <case_label>  label of the case cohort in the plot (e.g. fALS)
#     <out_dir>     output folder
#     [sample_map]  the workflow's sample_map ("<sample name> <integer ID>" per line,
#                   see scripts/config_snp.yaml) to translate the integer IDs of the PLINK files
#                   back to sample names; "NONE" to skip
#     [groups.tsv]  sample name <TAB> group label, to colour samples by group. Without it,
#                   1000 Genomes samples (IDs starting with NA or HG) are labelled as controls
#                   and all other samples as <case_label>.
#
# Outputs in <out_dir>: pca_plot.png (all samples), pca_plot_outliers_filtered.png (without
# outliers), pve_plot.png (variance explained per PC), processed_pca.tsv and outliers.tsv
# (samples beyond 1.5 x IQR on PC1 and/or PC2).
#
# For the sensitivity analysis (PCA recomputed without the outliers) see PCA_sensitivity.sh.

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript PCA.R <pca_dir> <case_label> <out_dir> [sample_map] [groups.tsv]")
}
pca_dir <- args[1]
disease <- args[2]
out_dir <- args[3]
sample_map <- if (length(args) >= 4 && args[4] != "NONE") args[4] else NA
groups_file <- if (length(args) >= 5) args[5] else NA
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

pca <- read_table(
  file.path(pca_dir, "pca_results.eigenvec"),
  col_names = c("FID", "IID", paste0("PC", 1:10)),
  comment = "#"
)
eigenval <- scan(file.path(pca_dir, "pca_results.eigenval"))

# Translate the integer IDs back to sample names
if (!is.na(sample_map)) {
  subs <- read.table(sample_map, header = FALSE, stringsAsFactors = FALSE)
  colnames(subs) <- c("new", "key")
  pca$IID <- ifelse(pca$IID %in% subs$key, subs$new[match(pca$IID, subs$key)], pca$IID)
}

pc_cols <- grep("^PC[0-9]+$", names(pca))
pca[pc_cols] <- lapply(pca[pc_cols], as.numeric)
pca <- pca[, c("IID", names(pca)[pc_cols])]
colnames(pca)[1] <- "ind"

# Case/control groups
if (!is.na(groups_file)) {
  groups <- read.table(groups_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                       col.names = c("ind", "cohort"))
  cohort <- groups$cohort[match(pca$ind, groups$ind)]
  cohort[is.na(cohort)] <- disease
} else {
  cohort <- rep(NA, length(pca$ind))
  cohort[grep("^NA", pca$ind)] <- "Ctl_NA"
  cohort[grep("^HG", pca$ind)] <- "Ctl_HG"
  cohort[is.na(cohort)] <- disease
}
pca <- as_tibble(data.frame(pca, cohort))
write_tsv(pca, file.path(out_dir, "processed_pca.tsv"))

print(paste("PC1 range: Min =", min(pca$PC1), ", Max =", max(pca$PC1)))
print(paste("PC2 range: Min =", min(pca$PC2), ", Max =", max(pca$PC2)))

# Percentage of variance explained by each of the computed PCs
pve <- data.frame(PC = seq_along(eigenval), pve = eigenval / sum(eigenval) * 100)

# Outliers: beyond 1.5 x IQR of PC1 or PC2
pc1_q1 <- quantile(pca$PC1, 0.25)
pc1_q3 <- quantile(pca$PC1, 0.75)
pc1_iqr <- pc1_q3 - pc1_q1
pc1_lower <- pc1_q1 - 1.5 * pc1_iqr
pc1_upper <- pc1_q3 + 1.5 * pc1_iqr

pc2_q1 <- quantile(pca$PC2, 0.25)
pc2_q3 <- quantile(pca$PC2, 0.75)
pc2_iqr <- pc2_q3 - pc2_q1
pc2_lower <- pc2_q1 - 1.5 * pc2_iqr
pc2_upper <- pc2_q3 + 1.5 * pc2_iqr

outliers <- pca %>%
  filter(PC1 < pc1_lower | PC1 > pc1_upper | PC2 < pc2_lower | PC2 > pc2_upper)
print(paste("Total number of outliers:", nrow(outliers)))

pca_filtered <- pca %>%
  filter(!(PC1 < pc1_lower | PC1 > pc1_upper | PC2 < pc2_lower | PC2 > pc2_upper))

# Plots
text_theme <- theme(
  text = element_text(size = 14),
  axis.title = element_text(size = 16),
  axis.text = element_text(size = 14),
  legend.title = element_text(size = 14),
  legend.text = element_text(size = 12),
  plot.title = element_text(size = 18, face = "bold")
)

a <- ggplot(pve, aes(PC, pve)) +
  geom_bar(stat = "identity") +
  ylab("Percentage variance explained") +
  theme_light() +
  text_theme

palette <- c("#D55E00", "#8B0000", "#009E73", "#CC79A7", "#E69F00")
other_groups <- setdiff(unique(pca$cohort), disease)
color_mapping <- setNames(palette[seq_along(other_groups)], other_groups)
color_mapping[disease] <- "#0072B2"

pca_plot <- function(data, legend_position) {
  ggplot(data, aes(PC1, PC2, col = cohort)) +
    geom_point(size = 1, alpha = 0.7) +
    scale_colour_manual(values = color_mapping) +
    theme_light() +
    xlab(paste0("PC1 (", signif(pve$pve[1], 3), "%)")) +
    ylab(paste0("PC2 (", signif(pve$pve[2], 3), "%)")) +
    text_theme +
    theme(
      legend.position = legend_position,
      legend.background = element_rect(fill = alpha("white", 0.7)),
      legend.key = element_rect(fill = "transparent")
    ) +
    guides(colour = guide_legend(override.aes = list(size = 4)))
}
b <- pca_plot(pca, c(0.1, 0.5))
b_filtered <- pca_plot(pca_filtered, c(0.90, 0.85))

ggsave(file.path(out_dir, "pve_plot.png"), plot = a, width = 9, height = 6, dpi = 600)
ggsave(file.path(out_dir, "pca_plot.png"), plot = b, width = 9, height = 6, dpi = 600)
ggsave(file.path(out_dir, "pca_plot_outliers_filtered.png"), plot = b_filtered, width = 9, height = 6, dpi = 600)
write_tsv(outliers, file.path(out_dir, "outliers.tsv"))
