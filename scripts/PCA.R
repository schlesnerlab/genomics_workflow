library(tidyverse)
library(ggplot2)

disease <- "sALS"

pca <- read_table(
paste0("PCA_LiCCA_most_recent/", disease, "/pca_results.eigenvec"), 
  # If the file has N columns, specify them all:
  col_names = c("FID", "IID", "PC1", "PC2", "PC3", 
                "PC4", "PC5", "PC6", "PC7", "PC8", 
                "PC9", "PC10"),
  comment = "#"  # Skip lines starting with '#'
)
eigenval <- scan(paste0("/home/frajonas/R/PCA_LiCCA_most_recent/",disease,"/pca_results.eigenval"))
subs <- read.table(paste0("/home/frajonas/R/PCA_LiCCA_most_recent/",disease,"/sample_rename.txt"), header = FALSE, stringsAsFactors = FALSE)
colnames(subs) <- c("new", "key")


# 3) Perform substitution only on IID
pca$IID <- ifelse(
  pca$IID %in% subs$key,
  subs$new[match(pca$IID, subs$key)],
  pca$IID
)

# 4) Check that PC columns remain numeric
#    Here, the PC columns should be the 3rd onward
pc_cols <- grep("^PC[0-9]+$", names(pca))
pca[pc_cols] <- lapply(pca[pc_cols], as.numeric)

# 5) If you want to combine FID and IID or drop FID, do it carefully.
#    For example, to keep only IID + PCs:
pca <- pca[, c("IID", names(pca)[pc_cols])]
colnames(pca)[1] <- "ind"


# Assign case/control groups based on 'ind'
cohort <- rep(NA, length(pca$ind))
cohort[grep("NA", pca$ind)] <- "Ctl_NA"
cohort[grep("HG", pca$ind)] <- "Ctl_HG"
cohort[is.na(cohort)] <- paste0(disease)

pca <- as_tibble(data.frame(pca, cohort))
write_tsv(pca, paste0("/home/frajonas/R/PCA_LiCCA_most_recent/",disease,"/processed_pca.tsv"))
view(pca)

# Print min and max values of PC1 and PC2
pc1_min <- min(pca$PC1)
pc1_max <- max(pca$PC1)
pc2_min <- min(pca$PC2)
pc2_max <- max(pca$PC2)

print(paste("PC1 range: Min =", pc1_min, ", Max =", pc1_max))
print(paste("PC2 range: Min =", pc2_min, ", Max =", pc2_max))


pve <- data.frame(PC = seq_along(eigenval), pve = eigenval / sum(eigenval) * 100)


# ------------------------------------------------------------
# Compute IQR and cutoff thresholds for PC1 and PC2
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

# Identify outliers
outliers <- pca %>%
  filter(PC1 < pc1_lower | PC1 > pc1_upper | PC2 < pc2_lower | PC2 > pc2_upper)

# Get outlier IIDs and total count
outlier_IIDs <- outliers$ind
outlier_count <- nrow(outliers)

# Print results
print(outlier_IIDs)  # Show IID of outliers
print(paste("Total number of outliers:", outlier_count))

#------------------------------------------------------------


# Create the bar plot
a <- ggplot(pve, aes(PC, pve)) +
  geom_bar(stat = "identity") +
  ylab("Percentage variance explained") +
  theme_light() +
  theme(
    text = element_text(size = 14),        # Default text size
    axis.title = element_text(size = 16),  # Axis labels size
    axis.text = element_text(size = 14),   # Axis tick labels size
    legend.title = element_text(size = 14),# Legend title size
    legend.text = element_text(size = 12), # Legend text size
    plot.title = element_text(size = 18, face = "bold") # Title size and bold
  )




# Keep only non-outliers
pca_filtered <- pca %>%
  filter(!(PC1 < pc1_lower | PC1 > pc1_upper | PC2 < pc2_lower | PC2 > pc2_upper))

# Define colors as a named vector with proper evaluation
color_mapping <- c(
  "Ctl_NA" = "#D55E00",
  "Ctl_HG" = "#8B0000"
)
# Dynamically add the third group using the value of `disease`
color_mapping[disease] <- "#0072B2"


# Create the PCA scatter plot
b <- ggplot(pca, aes(PC1, PC2, col = cohort)) +
  geom_point(size = 1, alpha = 0.7) +
  scale_colour_manual(
    values = color_mapping
  ) +
  theme_light() +
  xlab(paste0("PC1 (", signif(pve$pve[1], 3), "%)")) +
  ylab(paste0("PC2 (", signif(pve$pve[2], 3), "%)")) +
  theme(
    text = element_text(size = 14),        # Default text size
    axis.title = element_text(size = 16),  # Axis labels size
    axis.text = element_text(size = 14),   # Axis tick labels size
    legend.title = element_text(size = 14),# Legend title size
    legend.text = element_text(size = 12), # Legend text size
    plot.title = element_text(size = 18, face = "bold"), # Title size and bold
    legend.position = c(0.1, 0.5),  # Moves legend inside the plot (adjust as needed)
    legend.background = element_rect(fill = alpha("white", 0.7)), # Semi-transparent background
    legend.key = element_rect(fill = "transparent") # No background on legend keys
  ) +
  guides(colour = guide_legend(override.aes = list(size = 4))) # Increase legend dot size

# Create a zoomed-in PCA plot without outliers
b_filtered <- ggplot(pca_filtered, aes(PC1, PC2, col = cohort)) +
  geom_point(size = 1, alpha = 0.7) +
  scale_colour_manual(values = color_mapping) +
  theme_light() +
  xlab(paste0("PC1 (", signif(pve$pve[1], 3), "%)")) +
  ylab(paste0("PC2 (", signif(pve$pve[2], 3), "%)")) +
  theme(
    text = element_text(size = 14),        # Default text size
    axis.title = element_text(size = 16),  # Axis labels size
    axis.text = element_text(size = 14),   # Axis tick labels size
    legend.title = element_text(size = 14),# Legend title size
    legend.text = element_text(size = 12), # Legend text size
    plot.title = element_text(size = 18, face = "bold"), # Title size and bold
    legend.position = c(0.90, 0.85),  # Moves legend inside the plot (adjust as needed)
    legend.background = element_rect(fill = alpha("white", 0.7)), # Semi-transparent background
    legend.key = element_rect(fill = "transparent") # No background on legend keys
  ) +
  guides(colour = guide_legend(override.aes = list(size = 4))) # Increase legend dot size


# Save the plots
ggsave(paste0("/home/frajonas/R/PCA_LiCCA_most_recent/",disease,"/pve_plot.png"), plot = a, width = 9, height = 6, dpi = 600)
ggsave(paste0("/home/frajonas/R/PCA_LiCCA_most_recent/",disease,"/pca_plot.png"), plot = b, width = 9, height = 6, dpi = 600)
ggsave(paste0("/home/frajonas/R/PCA_LiCCA_most_recent/",disease,"/pca_plot_outliers_filtered.png"), plot = b_filtered, width = 9, height = 6, dpi = 600)
# Save the outlier information
write_tsv(outliers, paste0("/home/frajonas/R/PCA_LiCCA_most_recent/",disease,"/outliers.tsv"))

