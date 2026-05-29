# ============================================================
# PFA – RNA-seq Tumor Immune Microenvironment Analysis
# Dataset: GSE46602 (GEO / NCBI)
# Genes: CD4, CD8A, PDCD1 (PD-1), CTLA4
# Authors: Rym Amdouni, Malak Selmi, Nourelhouda Stambouli,
#          Wiem Achrouri, Zeineb Sahraoui – BIO4
# Supervisor: Dr. Samoi Fattouch | 2024-2025
# Language: R (ready to compile in RStudio or Google Colab)
# ============================================================


# ============================================================
# STEP 0 – PACKAGE INSTALLATION
# Run this block only once. Comment it out after first run.
# ============================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(
  c(
    "GEOquery",       # Read GEO series matrix files
    "hgu133a.db",     # Affymetrix HG-U133A annotation (GPL96)
    "AnnotationDbi",  # Probe-to-gene mapping
    "limma",          # Differential expression (optional, used for lmFit)
    "Biobase"
  ),
  ask = FALSE,
  update = FALSE
)

install.packages(
  c(
    "ggplot2",       # Bar charts, boxplots
    "pheatmap",      # Z-score heatmap
    "dplyr",         # Data manipulation
    "tidyr",         # Data reshaping (pivot_longer)
    "gridExtra",     # Multi-panel layout
    "ggpubr",        # Publication-ready ggplot themes
    "RColorBrewer",  # Color palettes
    "scales",        # Axis formatting
    "cowplot",       # Combine ggplot panels
    "reshape2",      # melt() for heatmap data
    "kableExtra"     # Formatted tables (optional)
  ),
  repos = "https://cran.r-project.org"
)


# ============================================================
# STEP 1 – LOAD LIBRARIES
# ============================================================

suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(hgu133a.db)
  library(AnnotationDbi)
  library(ggplot2)
  library(pheatmap)
  library(dplyr)
  library(tidyr)
  library(grid)       # Indispensable pour textGrob
  library(gridExtra)  # Indispensable pour arrangeGrob, tableGrob
  #library(ggpubr)
  library(RColorBrewer)
  library(scales)
  library(cowplot)
  library(reshape2)
})

cat("[OK] All libraries loaded successfully.\n")


# ============================================================
# STEP 2 – LOAD DATA (CORRECTED FOR COLAB)
# ============================================================

FILE_PATH <-"C:/Users/PC/Documents/PFA/GSE46602_series_matrix.txt.gz"

cat("[WAIT] Loading GEO series matrix file...\n")
BiocManager::install("GEOquery", ask = FALSE, update = FALSE)
library(GEOquery)

# getGEO() returns a LIST — must extract element [[1]]
gse_raw <- getGEO(filename = FILE_PATH, GSEMatrix = TRUE)

# KEY FIX: extract the ExpressionSet from the list
if (is.list(gse_raw)) {
  gse <- gse_raw[[1]]
} else {
  gse <- gse_raw
}

# Now exprs() works correctly on an ExpressionSet object
expr_matrix <- exprs(gse)
pheno_data <- pData(gse)

cat(sprintf(
  "[OK] Data loaded: %d probes x %d samples\n",
  nrow(expr_matrix),
  ncol(expr_matrix)
))


# ============================================================
# STEP 3 – PREPROCESSING
# ============================================================

# Remove probes with any missing values
expr_matrix <- expr_matrix[complete.cases(expr_matrix), ]

cat(sprintf(
  "[OK] After removing NAs: %d probes x %d samples\n",
  nrow(expr_matrix),
  ncol(expr_matrix)
))

# Verify values are numeric (log2-transformed by Affymetrix RMA)
cat(sprintf(
  "Expression range: [%.3f, %.3f] (log2 scale)\n",
  min(expr_matrix),
  max(expr_matrix)
))


# ============================================================
# STEP 4 – PROBE-TO-GENE ANNOTATION
# ============================================================

cat("[WAIT] Mapping probe IDs to HGNC gene symbols...\n")
library(AnnotationDbi)
library(hgu133a.db)

probe_ids <- rownames(expr_matrix)

gene_symbols <- mapIds(
  hgu133a.db,
  keys = probe_ids,
  column = "SYMBOL",     # Return official HGNC gene symbols
  keytype = "PROBEID",   # Input type: Affymetrix probe ID
  multiVals = "first"    # If multiple genes per probe, take first
)

map_df <- data.frame(
  probe = probe_ids,
  symbol = gene_symbols,
  stringsAsFactors = FALSE
)

map_df <- map_df[!is.na(map_df$symbol), ]
map_df <- map_df[map_df$symbol != "", ]

mapped_count <- nrow(map_df)

cat(sprintf("[OK] %d probes successfully mapped to gene symbols.\n", mapped_count))
# ============================================================
# STEP 5 – FILTER GENES OF INTEREST
# ============================================================

GENES_OF_INTEREST <- c("CD4", "CD8A", "PDCD1", "CTLA4")

cat(sprintf(
  "\n[SEARCH] Searching for genes: %s\n",
  paste(GENES_OF_INTEREST, collapse = ", ")
))

# Filter mapping to genes of interest only
map_interest <- map_df %>%
  filter(symbol %in% GENES_OF_INTEREST)

# Extract expression values for probes of interest
expr_interest <- expr_matrix[map_interest$probe, , drop = FALSE]

# Add gene symbol column
expr_interest_df <- as.data.frame(expr_interest)
expr_interest_df$symbol <- map_interest$symbol

# Average expression across multiple probes mapping to same gene
final_table <- expr_interest_df %>%
  group_by(symbol) %>%
  summarise(across(everything(), mean), .groups = "drop") %>%
  tibble::column_to_rownames("symbol")

cat("\n[OK] Final expression table (genes of interest):\n")
cat(sprintf(
  "Dimensions: %d genes x %d samples\n",
  nrow(final_table),
  ncol(final_table)
))


# ============================================================
# STEP 6 – SAMPLE GROUP DEFINITION (TUMOR vs. BENIGN)
# ============================================================

tumor_samples <- c(
  "GSM1133136", "GSM1133137", "GSM1133138", "GSM1133139", "GSM1133140",
  "GSM1133141", "GSM1133142", "GSM1133143", "GSM1133144", "GSM1133145",
  "GSM1133146", "GSM1133147", "GSM1133148", "GSM1133149", "GSM1133152",
  "GSM1133153", "GSM1133154", "GSM1133155", "GSM1133156", "GSM1133157",
  "GSM1133158", "GSM1133159", "GSM1133160", "GSM1133161", "GSM1133162",
  "GSM1133164", "GSM1133165", "GSM1133167", "GSM1133168", "GSM1133169",
  "GSM1133170", "GSM1133171", "GSM1133172", "GSM1133173", "GSM1133174",
  "GSM1133175"
)

benign_samples <- c(
  "GSM1133150", "GSM1133151", "GSM1133163", "GSM1133166",
  "GSM1133176", "GSM1133177", "GSM1133178", "GSM1133179",
  "GSM1133180", "GSM1133181", "GSM1133182", "GSM1133183",
  "GSM1133184", "GSM1133185"
)

# Intersect with actual column names
tumor_cols <- intersect(tumor_samples, colnames(final_table))
benign_cols <- intersect(benign_samples, colnames(final_table))

cat(sprintf("\n[OK] TUMOR group: %d samples\n", length(tumor_cols)))
cat(sprintf("[OK] BENIGN group: %d samples\n", length(benign_cols)))


# ============================================================
# STEP 7 – STATISTICAL ANALYSIS (Student's t-test)
# ============================================================

cat("\n[WAIT] Running Student's t-test for each gene...\n")

results_list <- lapply(GENES_OF_INTEREST, function(gene) {
  if (!(gene %in% rownames(final_table))) {
    return(NULL)
  }
  
  vals_tumor <- as.numeric(final_table[gene, tumor_cols])
  vals_benign <- as.numeric(final_table[gene, benign_cols])
  
  ttest_result <- t.test(vals_tumor, vals_benign, var.equal = FALSE)
  
  mean_t <- mean(vals_tumor, na.rm = TRUE)
  mean_b <- mean(vals_benign, na.rm = TRUE)
  t_stat <- ttest_result$statistic
  p_val <- ttest_result$p.value
  delta <- mean_t - mean_b
  
  sig <- ifelse(
    p_val < 0.001, "***",
    ifelse(
      p_val < 0.01, "**",
      ifelse(p_val < 0.05, "*", "ns")
    )
  )
  
  data.frame(
    Gene = gene,
    Mean_Tumor = round(mean_t, 4),
    Mean_Benign = round(mean_b, 4),
    Delta = round(delta, 4),
    t_statistic = round(t_stat, 4),
    p_value = round(p_val, 4),
    Significance = sig,
    stringsAsFactors = FALSE
  )
})

stats_df <- do.call(rbind, results_list)
rownames(stats_df) <- NULL


# ============================================================
# STEP 8 – VISUALIZATIONS
# ============================================================

# Color palette
COL_TUMOR <- "#E63946"   # Red – Tumor (Cancer)
COL_BENIGN <- "#457B9D"  # Blue – Benign
PANEL_BG <- "#FAFAFA"

# Prepare long-format data for ggplot
tumor_long <- final_table[, tumor_cols] %>%
  tibble::rownames_to_column("Gene") %>%
  pivot_longer(-Gene, names_to = "Sample", values_to = "Expression") %>%
  mutate(Group = "Tumor (Cancer)")

benign_long <- final_table[, benign_cols] %>%
  tibble::rownames_to_column("Gene") %>%
  pivot_longer(-Gene, names_to = "Sample", values_to = "Expression") %>%
  mutate(Group = "Benign")

long_data <- bind_rows(tumor_long, benign_long) %>%
  mutate(
    Group = factor(Group, levels = c("Tumor (Cancer)", "Benign")),
    Gene = factor(Gene, levels = GENES_OF_INTEREST)
  )

summary_data <- long_data %>%
  group_by(Gene, Group) %>%
  summarise(
    Mean = mean(Expression),
    SD = sd(Expression),
    .groups = "drop"
  )

sig_labels <- stats_df %>%
  mutate(
    Gene = factor(Gene, levels = GENES_OF_INTEREST),
    y_pos = pmax(Mean_Tumor, Mean_Benign) + 0.15
  )

# Panel 1: Grouped Bar Chart
p1 <- ggplot(summary_data, aes(x = Gene, y = Mean, fill = Group)) +
  geom_bar(
    stat = "identity",
    position = position_dodge(width = 0.7),
    width = 0.6,
    alpha = 0.88
  ) +
  geom_errorbar(
    aes(ymin = Mean - SD, ymax = Mean + SD),
    position = position_dodge(width = 0.7),
    width = 0.2,
    linewidth = 0.5,
    color = "#333333"
  ) +
  geom_text(
    data = sig_labels,
    aes(x = Gene, y = y_pos, label = Significance),
    inherit.aes = FALSE,
    size = 5,
    fontface = "bold",
    color = "#222222"
  ) +
  scale_fill_manual(
    values = c(
      "Tumor (Cancer)" = COL_TUMOR,
      "Benign" = COL_BENIGN
    )
  ) +
  labs(
    title = "Mean Expression: Tumor vs. Benign",
    x = NULL,
    y = "Mean log2 Expression",
    fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.background = element_rect(fill = PANEL_BG, color = NA),
    panel.background = element_rect(fill = PANEL_BG, color = NA),
    legend.position = "top",
    legend.text = element_text(size = 10),
    plot.title = element_text(face = "bold", size = 12),
    axis.text.x = element_text(face = "bold", size = 11)
  )

# Panel 2: Boxplot
p2 <- ggplot(long_data, aes(x = Gene, y = Expression, fill = Group)) +
  geom_boxplot(
    alpha = 0.8,
    outlier.shape = 21,
    outlier.size = 1.5,
    position = position_dodge(width = 0.75)
  ) +
  scale_fill_manual(
    values = c(
      "Tumor (Cancer)" = COL_TUMOR,
      "Benign" = COL_BENIGN
    )
  ) +
  labs(
    title = "Expression Distribution by Gene",
    x = NULL,
    y = "log2 Expression",
    fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.background = element_rect(fill = PANEL_BG, color = NA),
    panel.background = element_rect(fill = PANEL_BG, color = NA),
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 12),
    axis.text.x = element_text(face = "bold", size = 11)
  )

# Panel 3: Z-score Heatmap
all_cols <- c(tumor_cols, benign_cols)

heatmap_data <- final_table[GENES_OF_INTEREST, all_cols]
zscore_matrix <- t(scale(t(as.matrix(heatmap_data))))

col_annotation <- data.frame(
  Group = c(
    rep("Tumor (Cancer)", length(tumor_cols)),
    rep("Benign", length(benign_cols))
  )
)
rownames(col_annotation) <- all_cols

ann_colors <- list(
  Group = c(
    "Tumor (Cancer)" = COL_TUMOR,
    "Benign" = COL_BENIGN
  )
)

png("heatmap_zscore.png", width = 800, height = 350, res = 100)

pheatmap(
  zscore_matrix,
  annotation_col = col_annotation,
  annotation_colors = ann_colors,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_colnames = FALSE,
  fontsize_row = 12,
  fontsize = 10,
  border_color = NA,
  main = "Z-Score Heatmap – <- Tumor | Benign ->",
  gaps_col = length(tumor_cols),
  angle_col = 0,
  cellwidth = 12,
  cellheight = 40
)

dev.off()

cat("[OK] Heatmap saved: heatmap_zscore.png\n")

# Panel 4: Statistical Summary Table
row_colors <- ifelse(
  stats_df$Significance %in% c("**", "***"), "#FDECEA",
  ifelse(stats_df$Significance == "*", "#FEF9E7", "#FFFFFF")
)

table_grob <- gridExtra::tableGrob(
  stats_df,
  rows = NULL,
  theme = gridExtra::ttheme_minimal(
    core = list(
      bg_params = list(fill = row_colors, col = "grey80"),
      fg_params = list(fontsize = 9)
    ),
    colhead = list(
      bg_params = list(fill = "#1F3864", col = "grey30"),
      fg_params = list(col = "white", fontsize = 9, fontface = "bold")
    )
  )
)

sig_note <- grid::textGrob(
  "*** p < 0.001   ** p < 0.01   * p < 0.05   ns = not significant",
  gp = grid::gpar(fontsize = 7.5, col = "grey50", fontface = "italic")
)

title_note <- grid::textGrob(
  "Statistical Summary (Student's t-test)",
  gp = grid::gpar(fontsize = 11, fontface = "bold", col = "#1F3864")
)

panel4 <- gridExtra::arrangeGrob(
  title_note,
  table_grob,
  sig_note,
  nrow = 3,
  heights = c(1, 10, 1)
)
exists("panel4")
exists("stats_df")
stats_df

# Panel 5: Volcano Plot
volcano_data <- stats_df

volcano_data$logP <- -log10(volcano_data$p_value)

volcano_data$Status <- ifelse(
  volcano_data$p_value < 0.05 & volcano_data$Delta > 0,
  "Surexprime (Tumeur)",
  ifelse(
    volcano_data$p_value < 0.05 & volcano_data$Delta < 0,
    "Sous-exprime (Tumeur)",
    "Non significatif"
  )
)

p_volcano <- ggplot(volcano_data, aes(x = Delta, y = logP, color = Status)) +
  geom_point(size = 5, alpha = 0.9) +
  ggrepel::geom_text_repel(
    aes(label = Gene),
    size = 5,
    fontface = "bold",
    box.padding = 0.5,
    point.padding = 0.4,
    max.overlaps = 20,
    show.legend = FALSE
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "grey40"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey40"
  ) +
  scale_color_manual(
    values = c(
      "Surexprime (Tumeur)" = "#E63946",
      "Sous-exprime (Tumeur)" = "#457B9D",
      "Non significatif" = "grey60"
    )
  ) +
  labs(
    title = "Volcano Plot - Expression différentielle",
    subtitle = "Tous les gènes sont annotés",
    x = "Différence d'expression (Delta log2)",
    y = "-log10(p-value)",
    color = "Statut"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 14),
    axis.text = element_text(size = 12),
    legend.position = "bottom",
    legend.title = element_text(face = "bold")
  )

print(p_volcano)

# Panel 7: Correlation Matrix
cor_matrix <- cor(t(final_table[GENES_OF_INTEREST, all_cols]))

cor_melted <- reshape2::melt(cor_matrix)

p_corr <- ggplot(cor_melted, aes(x = Var1, y = Var2, fill = value)) +
  geom_tile(color = "white", size = 1) +
  geom_text(aes(label = round(value, 2)), color = "black", size = 5, fontface = "bold") +
  scale_fill_gradient2(
    low = "#E63946",
    high = "#457B9D",
    mid = "white",
    midpoint = 0,
    limit = c(-1, 1),
    space = "Lab",
    name = "Correlation\n(Pearson)"
  ) +
  labs(
    title = "Correlation d'Expression entre les Genes",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.background = element_rect(fill = PANEL_BG, color = NA),
    panel.background = element_rect(fill = PANEL_BG, color = NA),
    axis.text.x = element_text(face = "bold", size = 11, angle = 45, hjust = 1),
    axis.text.y = element_text(face = "bold", size = 11),
    plot.title = element_text(face = "bold", size = 12)
  )

ggsave(
  "correlation_plot_GSE46602.png",
  plot = p_corr,
  width = 6,
  height = 5,
  dpi = 300
)

cat("[OK] Graphique ajoute: correlation_plot_GSE46602.png\n")

# Panel 8: PCA (Principal Component Analysis)
pca_res <- prcomp(
  t(final_table[GENES_OF_INTEREST, all_cols]),
  scale. = TRUE
)

pca_df <- data.frame(
  Sample = all_cols,
  PC1 = pca_res$x[, 1],
  PC2 = pca_res$x[, 2],
  Group = col_annotation$Group
)

var_explained <- round(
  100 * pca_res$sdev^2 / sum(pca_res$sdev^2),
  1
)

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 4, alpha = 0.8) +
  stat_ellipse(aes(fill = Group), geom = "polygon", alpha = 0.1, show.legend = FALSE) +
  scale_color_manual(
    values = c(
      "Tumor (Cancer)" = COL_TUMOR,
      "Benign" = COL_BENIGN
    )
  ) +
  scale_fill_manual(
    values = c(
      "Tumor (Cancer)" = COL_TUMOR,
      "Benign" = COL_BENIGN
    )
  ) +
  labs(
    title = "Analyse en Composantes Principales (PCA)",
    subtitle = "Separation des echantillons basee sur CD4, CD8A, PDCD1, CTLA4",
    x = sprintf("PC1 (%s%% de la variance)", var_explained[1]),
    y = sprintf("PC2 (%s%% de la variance)", var_explained[2]),
    color = "Groupe"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.background = element_rect(fill = PANEL_BG, color = NA),
    panel.background = element_rect(fill = PANEL_BG, color = NA),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 12)
  )

ggsave(
  "pca_plot_GSE46602.png",
  plot = p_pca,
  width = 7,
  height = 5,
  dpi = 300
)

cat("[OK] Graphique ajoute: pca_plot_GSE46602.png\n")


# ============================================================
# STEP 9 – EXPORT CSV RESULTS
# ============================================================

write.csv(
  stats_df,
  file = "resultats_statistiques_R.csv",
  row.names = FALSE
)

cat("[OK] Statistical results saved: resultats_statistiques_R.csv\n")

write.csv(
  as.data.frame(final_table),
  file = "expression_genes_interet_R.csv",
  row.names = TRUE
)

cat("[OK] Expression table saved: expression_genes_interet_R.csv\n")

comparison_df <- data.frame(
  Gene = GENES_OF_INTEREST,
  Mean_Tumor = stats_df$Mean_Tumor,
  Mean_Benign = stats_df$Mean_Benign,
  Difference = stats_df$Delta
)

write.csv(
  comparison_df,
  file = "comparaison_tumor_benign_R.csv",
  row.names = FALSE
)

cat("[OK] Comparison table saved: comparaison_tumor_benign_R.csv\n")


# ============================================================
# STEP 10 – FINAL INTERPRETATION (console output)
# ============================================================

cat("\n", strrep("=", 60), "\n")
cat("RESULTS INTERPRETATION\n")
cat(strrep("=", 60), "\n\n")

for (i in seq_len(nrow(stats_df))) {
  gene <- stats_df$Gene[i]
  sig <- stats_df$Significance[i]
  d <- stats_df$Delta[i]
  p <- stats_df$p_value[i]
  direction <- ifelse(
    d > 0,
    "UP Overexpressed in tumor",
    "DOWN Underexpressed in tumor"
  )
  
  cat(sprintf(
    "[GENE] %s | %s (Delta = %+0.4f) | p = %.4f %s\n",
    gene,
    direction,
    d,
    p,
    sig
  ))
}

cat(strrep("=", 60), "\n")

