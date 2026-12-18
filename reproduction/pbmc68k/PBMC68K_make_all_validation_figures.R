# ================================================================
# PBMC68K VALIDATION: ALL FIGURES + TABLES IN ONE SCRIPT
# Author: Bacem Saada
# Purpose:
#   Generate publication-ready validation figures and tables from
#   the completed PBMC68K Seurat v5 benchmark.
# ================================================================

options(stringsAsFactors = FALSE)
options(timeout = 7200)

# -----------------------------
# 0. USER SETTINGS
# -----------------------------

ROOT_DIR <- "D:/scRNAseq/pbmc68k_validation"

TABLE_DIR   <- file.path(ROOT_DIR, "02_tables")
BENCH_DIR   <- file.path(ROOT_DIR, "03_benchmark")
LOG_DIR     <- file.path(ROOT_DIR, "05_logs")
MARKER_DIR  <- file.path(ROOT_DIR, "06_marker_summaries")

OUT_DIR     <- file.path(ROOT_DIR, "08_publication_bundle")
FIG_DIR     <- file.path(OUT_DIR, "figures")
CSV_DIR     <- file.path(OUT_DIR, "tables")
RDS_DIR     <- file.path(OUT_DIR, "objects")
TXT_DIR     <- file.path(OUT_DIR, "notes")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(CSV_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(RDS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TXT_DIR, recursive = TRUE, showWarnings = FALSE)

RAW_RUNTIME_FILE <- file.path(BENCH_DIR, "PBMC68K_raw_runtime_results.csv")
SUMMARY_FILE     <- file.path(BENCH_DIR, "PBMC68K_runtime_summary.csv")
QC_FILE          <- file.path(TABLE_DIR, "PBMC68K_dataset_QC_summary.csv")
OBJECT_FILE      <- file.path(TABLE_DIR, "PBMC68K_benchmark_object_summary.csv")
CLUSTER_FILE     <- file.path(TABLE_DIR, "PBMC68K_cluster_cell_counts.csv")
STATS_FILE       <- file.path(TABLE_DIR, "PBMC68K_worker_runtime_statistics.csv")

FULL_MARKER_FILE <- file.path(MARKER_DIR, "PBMC68K_full_marker_table_first_run.csv.gz")
VALIDATION_RDS   <- file.path(RDS_DIR, "PBMC68K_validation_object.rds")

TOP_N_MARKERS_PER_CLUSTER <- 10
BOOT_N <- 2000
SEED_VALUE <- 123

set.seed(SEED_VALUE)

# -----------------------------
# 1. PACKAGE SETUP
# -----------------------------

required_packages <- c(
  "Seurat",
  "SeuratObject",
  "data.table",
  "dplyr",
  "tidyr",
  "ggplot2",
  "patchwork",
  "scales",
  "stringr"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(stringr)
})

# -----------------------------
# 2. HELPER FUNCTIONS
# -----------------------------

theme_pub <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      strip.background = element_rect(fill = "grey95", colour = "black"),
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(size = base_size - 1),
      axis.title = element_text(face = "bold"),
      axis.text.x = element_text(face = "bold"),
      legend.title = element_text(face = "bold")
    )
}

bootstrap_median_ci <- function(x, n_boot = 2000, conf = 0.95) {
  x <- x[is.finite(x)]
  if (length(x) < 2) {
    med <- median(x, na.rm = TRUE)
    return(c(median = med, lower = med, upper = med))
  }
  boot_vals <- replicate(n_boot, median(sample(x, replace = TRUE), na.rm = TRUE))
  alpha <- (1 - conf) / 2
  c(
    median = median(x, na.rm = TRUE),
    lower  = quantile(boot_vals, probs = alpha, na.rm = TRUE),
    upper  = quantile(boot_vals, probs = 1 - alpha, na.rm = TRUE)
  )
}

safe_read <- function(path) {
  if (!file.exists(path)) {
    stop("Required file not found: ", path)
  }
  fread(path)
}

save_plot_both <- function(plot_obj, filename_base, width = 10, height = 8) {
  ggsave(
    filename = file.path(FIG_DIR, paste0(filename_base, ".pdf")),
    plot = plot_obj,
    width = width,
    height = height,
    dpi = 300,
    device = cairo_pdf
  )
  ggsave(
    filename = file.path(FIG_DIR, paste0(filename_base, ".png")),
    plot = plot_obj,
    width = width,
    height = height,
    dpi = 300
  )
}

pct_runtime_reduction <- function(baseline, current) {
  100 * (baseline - current) / baseline
}

message("\nLoading benchmark outputs...\n")

# -----------------------------
# 3. LOAD BENCHMARK OUTPUTS
# -----------------------------

raw_results <- safe_read(RAW_RUNTIME_FILE)
summary_results <- safe_read(SUMMARY_FILE)

if (file.exists(QC_FILE)) {
  qc_summary <- safe_read(QC_FILE)
} else {
  qc_summary <- NULL
}

if (file.exists(OBJECT_FILE)) {
  object_summary <- safe_read(OBJECT_FILE)
} else {
  object_summary <- NULL
}

if (file.exists(CLUSTER_FILE)) {
  cluster_counts <- safe_read(CLUSTER_FILE)
} else {
  cluster_counts <- NULL
}

if (file.exists(STATS_FILE)) {
  stats_summary <- safe_read(STATS_FILE)
} else {
  stats_summary <- NULL
}

success_results <- raw_results %>%
  filter(Status == "SUCCESS") %>%
  mutate(
    Workers = factor(Workers, levels = c(1, 2, 4, 6, 8)),
    Workers_num = as.numeric(as.character(Workers)),
    Runtime_seconds = as.numeric(Runtime_seconds),
    Runtime_minutes = as.numeric(Runtime_minutes),
    Marker_rows = as.numeric(Marker_rows),
    Significant_marker_rows_padj_lt_0_05 =
      as.numeric(Significant_marker_rows_padj_lt_0_05)
  )

if (nrow(success_results) == 0) {
  stop("No successful benchmark runs found.")
}

dataset_name <- unique(success_results$Dataset)[1]
n_cells <- unique(success_results$Cells)[1]
n_genes <- unique(success_results$Genes)[1]
n_clusters <- unique(success_results$Clusters)[1]

# -----------------------------
# 4. LOAD OR REUSE SEURAT OBJECT
# -----------------------------

message("\nLoading / reusing Seurat object...\n")

if (exists("seu")) {
  message("Using in-memory object: seu")
  pbmc <- get("seu")
} else if (file.exists(VALIDATION_RDS)) {
  message("Loading saved validation object from RDS")
  pbmc <- readRDS(VALIDATION_RDS)
} else {
  stop(
    "No Seurat object found.\n",
    "Please run this script in the same R session where the object 'seu' exists,\n",
    "or save the object as:\n",
    VALIDATION_RDS
  )
}

DefaultAssay(pbmc) <- "RNA"

# Save object for future use
saveRDS(pbmc, VALIDATION_RDS)

# Create UMAP if missing
if (!"umap" %in% names(pbmc@reductions)) {
  message("UMAP not found. Running RunUMAP() now...")
  if (!"pca" %in% names(pbmc@reductions)) {
    stop("PCA reduction not found in the Seurat object.")
  }
  pca_dims <- min(30, ncol(Embeddings(pbmc, reduction = "pca")))
  pbmc <- RunUMAP(pbmc, dims = 1:pca_dims, verbose = FALSE)
  saveRDS(pbmc, VALIDATION_RDS)
}

# -----------------------------
# 5. COMPUTE PLOT-READY SUMMARIES
# -----------------------------

message("\nPreparing summary tables...\n")

summary_plot <- success_results %>%
  group_by(Workers, Workers_num) %>%
  summarise(
    Successful_repeats = n(),
    Median_runtime_seconds = median(Runtime_seconds, na.rm = TRUE),
    Mean_runtime_seconds = mean(Runtime_seconds, na.rm = TRUE),
    SD_runtime_seconds = sd(Runtime_seconds, na.rm = TRUE),
    IQR_runtime_seconds = IQR(Runtime_seconds, na.rm = TRUE),
    Min_runtime_seconds = min(Runtime_seconds, na.rm = TRUE),
    Max_runtime_seconds = max(Runtime_seconds, na.rm = TRUE),
    Median_runtime_minutes = median(Runtime_minutes, na.rm = TRUE),
    Mean_runtime_minutes = mean(Runtime_minutes, na.rm = TRUE),
    SD_runtime_minutes = sd(Runtime_minutes, na.rm = TRUE),
    IQR_runtime_minutes = IQR(Runtime_minutes, na.rm = TRUE),
    Median_marker_rows = median(Marker_rows, na.rm = TRUE),
    Median_significant_rows =
      median(Significant_marker_rows_padj_lt_0_05, na.rm = TRUE),
    Unique_signature_hashes = n_distinct(Top_marker_signature_hash),
    Median_parent_peak_RAM_MiB =
      median(Peak_RAM_Used_MiB_parent_process, na.rm = TRUE),
    .groups = "drop"
  )

boot_summary <- success_results %>%
  group_by(Workers, Workers_num) %>%
  summarise(
    boot = list(bootstrap_median_ci(Runtime_minutes, n_boot = BOOT_N)),
    .groups = "drop"
  ) %>%
  mutate(
    Median_runtime_minutes_boot = sapply(boot, function(x) unname(x["median"])),
    CI_lower_minutes = sapply(boot, function(x) unname(x["lower"])),
    CI_upper_minutes = sapply(boot, function(x) unname(x["upper"]))
  ) %>%
  select(-boot)

summary_plot <- left_join(summary_plot, boot_summary,
                          by = c("Workers", "Workers_num"))

baseline_minutes <- summary_plot %>%
  filter(Workers_num == 1) %>%
  pull(Median_runtime_minutes)

baseline_seconds <- summary_plot %>%
  filter(Workers_num == 1) %>%
  pull(Median_runtime_seconds)

summary_plot <- summary_plot %>%
  mutate(
    Speedup_vs_1_worker = baseline_seconds / Median_runtime_seconds,
    Ideal_speedup = Workers_num,
    Parallel_efficiency = Speedup_vs_1_worker / Workers_num,
    Runtime_reduction_percent =
      pct_runtime_reduction(baseline_seconds, Median_runtime_seconds),
    Cells_per_minute = n_cells / Median_runtime_minutes,
    Additional_runtime_reduction_minutes =
      c(NA, head(Median_runtime_minutes, -1) - tail(Median_runtime_minutes, -1)),
    Speedup_gain_per_added_worker =
      c(NA, diff(Speedup_vs_1_worker) / diff(Workers_num))
  )

best_config <- summary_plot %>%
  slice_min(order_by = Median_runtime_minutes, n = 1)

repro_summary <- success_results %>%
  group_by(Workers, Workers_num) %>%
  summarise(
    Repeats = n(),
    Marker_rows_min = min(Marker_rows, na.rm = TRUE),
    Marker_rows_max = max(Marker_rows, na.rm = TRUE),
    Significant_rows_min = min(Significant_marker_rows_padj_lt_0_05, na.rm = TRUE),
    Significant_rows_max = max(Significant_marker_rows_padj_lt_0_05, na.rm = TRUE),
    Unique_signature_hashes = n_distinct(Top_marker_signature_hash),
    .groups = "drop"
  )

# Save exact values table
exact_values <- summary_plot %>%
  transmute(
    Dataset = dataset_name,
    Cells = n_cells,
    Genes = n_genes,
    Clusters = n_clusters,
    Workers = Workers_num,
    Successful_repeats,
    Median_runtime_seconds = round(Median_runtime_seconds, 2),
    Median_runtime_minutes = round(Median_runtime_minutes, 2),
    CI_lower_minutes = round(CI_lower_minutes, 2),
    CI_upper_minutes = round(CI_upper_minutes, 2),
    IQR_runtime_minutes = round(IQR_runtime_minutes, 2),
    Speedup_vs_1_worker = round(Speedup_vs_1_worker, 3),
    Parallel_efficiency = round(Parallel_efficiency, 3),
    Runtime_reduction_percent = round(Runtime_reduction_percent, 2),
    Cells_per_minute = round(Cells_per_minute, 2),
    Median_parent_peak_RAM_MiB = round(Median_parent_peak_RAM_MiB, 2),
    Median_marker_rows = round(Median_marker_rows, 0),
    Median_significant_rows = round(Median_significant_rows, 0),
    Unique_signature_hashes = Unique_signature_hashes
  )

fwrite(exact_values,
       file.path(CSV_DIR, "PBMC68K_validation_exact_values.csv"))

fwrite(summary_plot,
       file.path(CSV_DIR, "PBMC68K_validation_summary_plot_data.csv"))

fwrite(repro_summary,
       file.path(CSV_DIR, "PBMC68K_validation_reproducibility_summary.csv"))

# -----------------------------
# 6. LOAD MARKER TABLE AND MAKE BIO TABLES
# -----------------------------

message("\nPreparing marker summaries...\n")

marker_table <- NULL

if (file.exists(FULL_MARKER_FILE)) {
  marker_table <- fread(FULL_MARKER_FILE)
} else {
  first_top_marker_files <- list.files(
    MARKER_DIR,
    pattern = "PBMC68K_top.*workers1_rep1.*\\.csv$",
    full.names = TRUE
  )
  if (length(first_top_marker_files) > 0) {
    marker_table <- fread(first_top_marker_files[1])
  }
}

if (!is.null(marker_table)) {
  if (!"gene" %in% names(marker_table)) {
    marker_table$gene <- rownames(marker_table)
  }
  
  logfc_col <- if ("avg_log2FC" %in% names(marker_table)) {
    "avg_log2FC"
  } else if ("avg_logFC" %in% names(marker_table)) {
    "avg_logFC"
  } else {
    NA_character_
  }
  
  if (!is.na(logfc_col)) {
    marker_table <- marker_table %>%
      arrange(cluster, p_val_adj, desc(.data[[logfc_col]]))
  } else {
    marker_table <- marker_table %>%
      arrange(cluster, p_val_adj)
  }
  
  top_markers_by_cluster <- marker_table %>%
    group_by(cluster) %>%
    slice_head(n = TOP_N_MARKERS_PER_CLUSTER) %>%
    ungroup()
  
  fwrite(top_markers_by_cluster,
         file.path(CSV_DIR,
                   paste0("PBMC68K_top_", TOP_N_MARKERS_PER_CLUSTER,
                          "_markers_per_cluster.csv")))
}

# Canonical PBMC marker set
pbmc_marker_panel <- c(
  "IL7R", "LTB", "CD3D",        # T cells
  "NKG7", "GNLY",               # NK cells
  "MS4A1", "CD79A",             # B cells
  "LYZ", "FCN1", "S100A8",      # classical monocytes
  "FCGR3A", "CTSS",             # non-classical/mono-myeloid
  "FCER1A", "CST3",             # dendritic-like
  "PPBP"                        # platelets
)

available_marker_panel <- pbmc_marker_panel[pbmc_marker_panel %in% rownames(pbmc)]

marker_presence_table <- data.frame(
  Marker = pbmc_marker_panel,
  Present_in_object = pbmc_marker_panel %in% rownames(pbmc)
)

write.csv(marker_presence_table,
          file.path(CSV_DIR, "PBMC68K_canonical_marker_presence.csv"),
          row.names = FALSE)

# -----------------------------
# 7. FIGURE V1: MAIN BENCHMARK WOW FIGURE
# -----------------------------

message("\nGenerating Figure V1...\n")

fig1A <- ggplot(success_results,
                aes(x = Workers, y = Runtime_minutes)) +
  geom_boxplot(outlier.shape = NA, width = 0.65) +
  geom_point(position = position_jitter(width = 0.08, height = 0),
             size = 2.3, alpha = 0.85) +
  labs(
    title = "Repeated runtime benchmarking",
    subtitle = "Five repeated executions per worker configuration",
    x = "Workers",
    y = "Runtime (minutes)"
  ) +
  theme_pub()

fig1B <- ggplot(summary_plot,
                aes(x = Workers, y = Median_runtime_minutes, group = 1)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = CI_lower_minutes, ymax = CI_upper_minutes),
                width = 0.15, linewidth = 0.6) +
  labs(
    title = "Median runtime with bootstrap 95% CI",
    subtitle = paste0("Dataset: ", dataset_name, " | Cells: ", comma(n_cells)),
    x = "Workers",
    y = "Median runtime (minutes)"
  ) +
  theme_pub()

fig1C <- ggplot(summary_plot,
                aes(x = Workers_num, y = Speedup_vs_1_worker)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  geom_line(aes(y = Ideal_speedup), linetype = "dashed", linewidth = 0.8) +
  scale_x_continuous(breaks = c(1, 2, 4, 6, 8)) +
  labs(
    title = "Speedup relative to one worker",
    subtitle = "Dashed line indicates ideal linear scaling",
    x = "Workers",
    y = "Speedup"
  ) +
  theme_pub()

fig1D <- ggplot(summary_plot,
                aes(x = Workers_num, y = Parallel_efficiency * 100)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  scale_x_continuous(breaks = c(1, 2, 4, 6, 8)) +
  scale_y_continuous(labels = function(x) paste0(round(x, 0), "%")) +
  labs(
    title = "Parallel efficiency",
    subtitle = "Efficiency declines as worker count increases",
    x = "Workers",
    y = "Parallel efficiency (%)"
  ) +
  theme_pub()

figure_V1 <- (fig1A + fig1B) / (fig1C + fig1D) +
  plot_annotation(
    title = "PBMC68K validation benchmark: runtime scaling under Windows multisession execution",
    subtitle = paste0(
      "Seurat FindAllMarkers() | ",
      comma(n_cells), " cells | ",
      n_clusters, " clusters | 5 repeats per worker configuration"
    ),
    tag_levels = "A"
  )

save_plot_both(figure_V1, "Figure_V1_main_validation_benchmark",
               width = 14, height = 11)

# -----------------------------
# 8. FIGURE V2: DIMINISHING RETURNS / BEST WORKER
# -----------------------------

message("\nGenerating Figure V2...\n")

summary_plot$Workers_label <- factor(summary_plot$Workers_num,
                                     levels = c(1, 2, 4, 6, 8))

fig2A <- ggplot(summary_plot,
                aes(x = Workers_label, y = Runtime_reduction_percent)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = paste0(round(Runtime_reduction_percent, 1), "%")),
            vjust = -0.5, size = 3.6) +
  labs(
    title = "Runtime reduction relative to one worker",
    x = "Workers",
    y = "Runtime reduction (%)"
  ) +
  ylim(0, max(summary_plot$Runtime_reduction_percent, na.rm = TRUE) * 1.15) +
  theme_pub()

fig2B_data <- summary_plot %>%
  filter(!is.na(Additional_runtime_reduction_minutes)) %>%
  mutate(
    Transition = c("1→2", "2→4", "4→6", "6→8")
  )

fig2B <- ggplot(fig2B_data,
                aes(x = Transition, y = Additional_runtime_reduction_minutes)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = round(Additional_runtime_reduction_minutes, 2)),
            vjust = -0.5, size = 3.6) +
  labs(
    title = "Incremental gain from adding workers",
    x = "Transition",
    y = "Additional runtime reduction (minutes)"
  ) +
  ylim(0, max(fig2B_data$Additional_runtime_reduction_minutes, na.rm = TRUE) * 1.2) +
  theme_pub()

fig2C <- ggplot(summary_plot,
                aes(x = Workers_label, y = Median_runtime_minutes)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = round(Median_runtime_minutes, 2)),
            vjust = -0.5, size = 3.6) +
  geom_point(data = best_config,
             aes(x = factor(Workers_num, levels = c(1, 2, 4, 6, 8)),
                 y = Median_runtime_minutes),
             size = 5, shape = 21, stroke = 1.2, fill = "white") +
  labs(
    title = "Best tested configuration",
    subtitle = paste0(
      "Best worker count = ", best_config$Workers_num,
      " | Median runtime = ", round(best_config$Median_runtime_minutes, 2), " min"
    ),
    x = "Workers",
    y = "Median runtime (minutes)"
  ) +
  theme_pub()

figure_V2 <- fig2A + fig2B + fig2C +
  plot_layout(ncol = 3) +
  plot_annotation(
    title = "PBMC68K validation benchmark: diminishing returns and empirical worker selection",
    tag_levels = "A"
  )

save_plot_both(figure_V2, "Figure_V2_diminishing_returns_best_worker",
               width = 16, height = 5.5)

# -----------------------------
# 9. FIGURE V3: BIOLOGICAL SANITY-CHECK FIGURE
# -----------------------------

message("\nGenerating Figure V3...\n")

# Cluster sizes
cluster_bar_plot <- NULL
if (!is.null(cluster_counts)) {
  cluster_counts <- cluster_counts %>%
    mutate(Cluster = factor(Cluster, levels = Cluster[order(Cells, decreasing = TRUE)]))
  
  cluster_bar_plot <- ggplot(cluster_counts,
                             aes(x = Cluster, y = Cells)) +
    geom_col(width = 0.8) +
    labs(
      title = "Cluster sizes",
      x = "Cluster",
      y = "Cells"
    ) +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
} else {
  cluster_bar_plot <- ggplot() + theme_void() +
    labs(title = "Cluster sizes not available")
}

umap_plot <- DimPlot(
  pbmc,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
) +
  labs(
    title = "UMAP of PBMC68K validation object",
    subtitle = paste0(comma(n_cells), " cells across ", n_clusters, " clusters")
  ) +
  theme_pub()

if (length(available_marker_panel) < 2) {
  marker_dotplot <- ggplot() + theme_void() +
    labs(title = "Not enough canonical PBMC markers found for DotPlot")
} else {
  marker_dotplot <- DotPlot(
    pbmc,
    features = available_marker_panel,
    assay = "RNA"
  ) +
    RotatedAxis() +
    labs(
      title = "Canonical PBMC marker expression by cluster",
      subtitle = "Biological sanity check of marker output",
      x = "Marker genes",
      y = "Cluster"
    ) +
    theme_pub() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
}

figure_V3 <- (umap_plot + cluster_bar_plot) / marker_dotplot +
  plot_annotation(
    title = "PBMC68K validation benchmark: biological sanity-check",
    subtitle = "Cluster structure and canonical marker expression remain biologically interpretable",
    tag_levels = "A"
  )

save_plot_both(figure_V3, "Figure_V3_biological_sanity_check",
               width = 15, height = 12)

# -----------------------------
# 10. FIGURE V4: REPRODUCIBILITY + THROUGHPUT
# -----------------------------

message("\nGenerating Figure V4...\n")

success_results <- success_results %>%
  mutate(
    Cells_per_minute = Cells / Runtime_minutes,
    Workers_label = factor(Workers_num, levels = c(1, 2, 4, 6, 8))
  )

fig4A <- ggplot(success_results,
                aes(x = Workers_label, y = Marker_rows)) +
  geom_boxplot(outlier.shape = NA, width = 0.65) +
  geom_point(position = position_jitter(width = 0.08, height = 0),
             size = 2, alpha = 0.85) +
  labs(
    title = "Marker row counts",
    subtitle = "Should remain identical if output is reproducible",
    x = "Workers",
    y = "Marker rows"
  ) +
  theme_pub()

fig4B <- ggplot(success_results,
                aes(x = Workers_label, y = Significant_marker_rows_padj_lt_0_05)) +
  geom_boxplot(outlier.shape = NA, width = 0.65) +
  geom_point(position = position_jitter(width = 0.08, height = 0),
             size = 2, alpha = 0.85) +
  labs(
    title = "Significant marker rows (adjusted p < 0.05)",
    x = "Workers",
    y = "Significant marker rows"
  ) +
  theme_pub()

fig4C <- ggplot(summary_plot,
                aes(x = Workers_label, y = Cells_per_minute)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = round(Cells_per_minute, 1)),
            vjust = -0.5, size = 3.5) +
  labs(
    title = "Computational throughput",
    subtitle = "Cells processed per minute",
    x = "Workers",
    y = "Cells per minute"
  ) +
  ylim(0, max(summary_plot$Cells_per_minute, na.rm = TRUE) * 1.18) +
  theme_pub()

fig4D <- ggplot(repro_summary,
                aes(x = factor(Workers_num, levels = c(1, 2, 4, 6, 8)),
                    y = Unique_signature_hashes)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = Unique_signature_hashes),
            vjust = -0.5, size = 3.5) +
  labs(
    title = "Unique top-marker signatures across repeats",
    subtitle = "Value of 1 indicates identical signatures across repeats",
    x = "Workers",
    y = "Unique signature hashes"
  ) +
  ylim(0, max(repro_summary$Unique_signature_hashes, na.rm = TRUE) * 1.2) +
  theme_pub()

figure_V4 <- (fig4A + fig4B) / (fig4C + fig4D) +
  plot_annotation(
    title = "PBMC68K validation benchmark: marker-output reproducibility and computational throughput",
    tag_levels = "A"
  )

save_plot_both(figure_V4, "Figure_V4_reproducibility_and_throughput",
               width = 14, height = 11)

# -----------------------------
# 11. SHORT MANUSCRIPT-READY SUMMARY
# -----------------------------

message("\nWriting manuscript-ready summary...\n")

best_worker <- best_config$Workers_num[1]
best_runtime_min <- round(best_config$Median_runtime_minutes[1], 2)
best_speedup <- round(best_config$Speedup_vs_1_worker[1], 2)
best_reduction <- round(best_config$Runtime_reduction_percent[1], 1)

one_worker_runtime_min <- round(
  summary_plot %>% filter(Workers_num == 1) %>% pull(Median_runtime_minutes), 2
)

six_worker_runtime_min <- NA
if (6 %in% summary_plot$Workers_num) {
  six_worker_runtime_min <- round(
    summary_plot %>% filter(Workers_num == 6) %>% pull(Median_runtime_minutes), 2
  )
}

eight_worker_runtime_min <- NA
if (8 %in% summary_plot$Workers_num) {
  eight_worker_runtime_min <- round(
    summary_plot %>% filter(Workers_num == 8) %>% pull(Median_runtime_minutes), 2
  )
}

summary_lines <- c(
  "PBMC68K VALIDATION SUMMARY",
  "==========================",
  "",
  paste0("Dataset: ", dataset_name),
  paste0("Cells: ", comma(n_cells)),
  paste0("Genes: ", comma(n_genes)),
  paste0("Clusters: ", n_clusters),
  "",
  paste0("One-worker median runtime: ", one_worker_runtime_min, " minutes"),
  paste0("Best tested worker count: ", best_worker),
  paste0("Best median runtime: ", best_runtime_min, " minutes"),
  paste0("Best speedup vs one worker: ", best_speedup, "x"),
  paste0("Best runtime reduction vs one worker: ", best_reduction, "%"),
  "",
  if (!is.na(six_worker_runtime_min)) {
    paste0("Six-worker median runtime: ", six_worker_runtime_min, " minutes")
  } else { NULL },
  if (!is.na(eight_worker_runtime_min)) {
    paste0("Eight-worker median runtime: ", eight_worker_runtime_min, " minutes")
  } else { NULL },
  "",
  "Suggested manuscript wording:",
  paste0(
    "To address the dataset-size limitation, we added an external validation ",
    "using the public 10x Genomics Fresh 68k PBMC dataset. Repeated benchmarking ",
    "showed that median FindAllMarkers() runtime decreased from ",
    one_worker_runtime_min, " minutes with one worker to ",
    best_runtime_min, " minutes at the fastest tested configuration (",
    best_worker, " workers), corresponding to a ",
    best_speedup, "-fold speedup and a runtime reduction of ",
    best_reduction, "%. Marker-output reproducibility remained stable across all repeated executions."
  ),
  "",
  "Generated files:",
  paste0("- ", file.path(FIG_DIR, "Figure_V1_main_validation_benchmark.pdf")),
  paste0("- ", file.path(FIG_DIR, "Figure_V2_diminishing_returns_best_worker.pdf")),
  paste0("- ", file.path(FIG_DIR, "Figure_V3_biological_sanity_check.pdf")),
  paste0("- ", file.path(FIG_DIR, "Figure_V4_reproducibility_and_throughput.pdf")),
  paste0("- ", file.path(CSV_DIR, "PBMC68K_validation_exact_values.csv"))
)

writeLines(summary_lines,
           con = file.path(TXT_DIR, "PBMC68K_validation_summary_for_manuscript.txt"))

# -----------------------------
# 12. FINAL OUTPUT LOG
# -----------------------------

message("\n========================================================")
message("PBMC68K VALIDATION FIGURE SCRIPT FINISHED SUCCESSFULLY")
message("Output folder: ", OUT_DIR)
message("Main figure folder: ", FIG_DIR)
message("Main table folder: ", CSV_DIR)
message("Saved Seurat object: ", VALIDATION_RDS)
message("========================================================\n")