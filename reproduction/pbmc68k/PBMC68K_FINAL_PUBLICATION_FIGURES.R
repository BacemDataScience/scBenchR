# ============================================================================
# PBMC68K FINAL PUBLICATION FIGURES + BIOLOGICAL SANITY CHECKS
# ============================================================================
# Purpose
#   Post-process the COMPLETED PBMC68K benchmark. This script DOES NOT rerun
#   FindAllMarkers() benchmarking. It reads the existing 25 successful runs
#   and the saved Seurat object, fixes the bootstrap-CI issue, and generates:
#     1) runtime / speedup / efficiency figure
#     2) diminishing-returns / best-worker / RAM figure
#     3) biological overview: cluster UMAP, marker-score lineage UMAP,
#        canonical-marker DotPlot, lineage composition
#     4) biological evidence: lineage-score heatmap + top-marker heatmap
#     5) reproducibility dashboard: 25-run signature matrix, invariant marker
#        counts, throughput, runtime CV
#   It also exports source-data CSVs, annotation evidence, captions, manuscript-
#   ready Methods/Results text, sessionInfo(), and stage timings.
#
# IMPORTANT
#   - This is a post-processing script only. It will NOT repeat the ~12-hour
#     worker benchmark.
#   - Broad cell labels are marker-score annotations used as a biological
#     sanity check, not a substitute for reference-based cell annotation.
#   - Parent-process peak RAM is NOT aggregate RAM across multisession workers.
# ============================================================================

options(stringsAsFactors = FALSE)
options(timeout = 7200)
set.seed(12345)

# ----------------------------------------------------------------------------
# 0. PATHS
# ----------------------------------------------------------------------------
ROOT_DIR <- "D:/scRNAseq/pbmc68k_validation"

RAW_RUNTIME_FILE <- file.path(
  ROOT_DIR, "03_benchmark", "PBMC68K_raw_runtime_results.csv"
)
STATS_FILE <- file.path(
  ROOT_DIR, "02_tables", "PBMC68K_worker_runtime_statistics.csv"
)
FULL_MARKER_FILE <- file.path(
  ROOT_DIR, "06_marker_summaries", "PBMC68K_full_marker_table_first_run.csv.gz"
)
TOP10_MARKER_FILE <- file.path(
  ROOT_DIR, "08_publication_bundle", "tables",
  "PBMC68K_top_10_markers_per_cluster.csv"
)
OBJECT_RDS <- file.path(
  ROOT_DIR, "08_publication_bundle", "objects",
  "PBMC68K_validation_object.rds"
)

FINAL_DIR  <- file.path(ROOT_DIR, "09_FINAL_PBMC68K_VALIDATION")
FIG_DIR    <- file.path(FINAL_DIR, "figures")
DATA_DIR   <- file.path(FINAL_DIR, "source_data")
TABLE_DIR  <- file.path(FINAL_DIR, "tables")
TEXT_DIR   <- file.path(FINAL_DIR, "manuscript_text")
LOG_DIR    <- file.path(FINAL_DIR, "logs")

for (d in c(FINAL_DIR, FIG_DIR, DATA_DIR, TABLE_DIR, TEXT_DIR, LOG_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# ----------------------------------------------------------------------------
# 1. PACKAGES
# ----------------------------------------------------------------------------
cran_packages <- c(
  "Seurat", "SeuratObject", "data.table", "dplyr", "tidyr",
  "ggplot2", "patchwork", "scales", "viridisLite", "ggrepel"
)

for (pkg in cran_packages) {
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
  library(viridisLite)
  library(ggrepel)
})

# ----------------------------------------------------------------------------
# 2. TIMING + HELPERS
# ----------------------------------------------------------------------------
script_start <- Sys.time()
stage_log <- data.frame(
  Stage = character(),
  Start = character(),
  End = character(),
  Seconds = numeric(),
  Minutes = numeric(),
  stringsAsFactors = FALSE
)

run_stage <- function(stage_name, expr) {
  t0 <- Sys.time()
  message("\n========== ", stage_name, " ==========")
  result <- eval.parent(substitute(expr))
  t1 <- Sys.time()

  row <- data.frame(
    Stage = stage_name,
    Start = as.character(t0),
    End = as.character(t1),
    Seconds = as.numeric(difftime(t1, t0, units = "secs")),
    Minutes = as.numeric(difftime(t1, t0, units = "mins")),
    stringsAsFactors = FALSE
  )
  stage_log <<- rbind(stage_log, row)
  data.table::fwrite(stage_log, file.path(LOG_DIR, "postprocessing_stage_times.csv"))
  message("Finished in ", round(row$Minutes, 2), " min")
  result
}

require_file <- function(path) {
  if (!file.exists(path)) stop("Required file not found: ", path)
  invisible(TRUE)
}

safe_worker_factor <- function(x) {
  factor(as.character(x), levels = c("1", "2", "4", "6", "8"))
}

sort_cluster_levels <- function(x) {
  x <- unique(as.character(x))
  if (all(grepl("^[0-9]+$", x))) {
    as.character(sort(as.integer(x)))
  } else {
    sort(x)
  }
}

bootstrap_median_ci <- function(x, B = 5000, conf = 0.95) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(c(median = NA, lower = NA, upper = NA))
  if (length(x) == 1) return(c(median = x, lower = x, upper = x))

  b <- replicate(B, median(sample(x, size = length(x), replace = TRUE)))
  alpha <- (1 - conf) / 2
  q <- unname(stats::quantile(
    b,
    probs = c(alpha, 1 - alpha),
    na.rm = TRUE,
    names = FALSE
  ))
  c(median = median(x), lower = q[1], upper = q[2])
}

p_label <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 0.001) return(paste0("p = ", format(p, scientific = TRUE, digits = 3)))
  paste0("p = ", format(round(p, 4), nsmall = 4))
}

publication_theme <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1),
      plot.subtitle = element_text(size = base_size - 1, colour = "grey30"),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(colour = "grey15"),
      legend.title = element_text(face = "bold"),
      legend.key = element_blank(),
      strip.background = element_rect(fill = "grey95", colour = "grey60"),
      strip.text = element_text(face = "bold"),
      plot.margin = margin(8, 8, 8, 8)
    )
}

save_plot <- function(plot_obj, filename, width, height, dpi = 600) {
  ggsave(
    filename = file.path(FIG_DIR, paste0(filename, ".pdf")),
    plot = plot_obj,
    width = width,
    height = height,
    units = "in",
    device = "pdf"
  )
  ggsave(
    filename = file.path(FIG_DIR, paste0(filename, ".png")),
    plot = plot_obj,
    width = width,
    height = height,
    units = "in",
    dpi = dpi
  )
}

zscore_rows <- function(mat) {
  mat <- as.matrix(mat)
  out <- t(apply(mat, 1, function(v) {
    s <- stats::sd(v, na.rm = TRUE)
    if (!is.finite(s) || s == 0) return(rep(0, length(v)))
    (v - mean(v, na.rm = TRUE)) / s
  }))
  rownames(out) <- rownames(mat)
  colnames(out) <- colnames(mat)
  out[!is.finite(out)] <- 0
  out
}

# ----------------------------------------------------------------------------
# 3. LOAD COMPLETED BENCHMARK RESULTS
# ----------------------------------------------------------------------------
run_stage("Load completed benchmark outputs", {
  require_file(RAW_RUNTIME_FILE)
  raw <- data.table::fread(RAW_RUNTIME_FILE)

  required_cols <- c(
    "Dataset", "Cells", "Genes", "Clusters", "Workers", "Replicate",
    "Status", "Runtime_seconds", "Runtime_minutes",
    "Peak_RAM_Used_MiB_parent_process", "Marker_rows",
    "Significant_marker_rows_padj_lt_0_05", "Top_marker_signature_hash"
  )
  missing_cols <- setdiff(required_cols, names(raw))
  if (length(missing_cols) > 0) {
    stop("Missing columns in raw benchmark CSV: ", paste(missing_cols, collapse = ", "))
  }

  success <- raw %>%
    filter(Status == "SUCCESS") %>%
    mutate(
      Workers_num = as.integer(Workers),
      Workers_f = safe_worker_factor(Workers),
      Replicate = as.integer(Replicate)
    )

  if (nrow(success) != 25) {
    warning("Expected 25 successful PBMC68K runs; found ", nrow(success), ".")
  }

  if (!all(c(1, 2, 4, 6, 8) %in% unique(success$Workers_num))) {
    stop("Expected worker settings 1, 2, 4, 6, 8 were not all found.")
  }
})

DATASET_NAME <- unique(success$Dataset)[1]
N_CELLS      <- unique(success$Cells)[1]
N_GENES      <- unique(success$Genes)[1]
N_CLUSTERS   <- unique(success$Clusters)[1]

worker_palette <- setNames(
  viridisLite::viridis(5, option = "D", begin = 0.08, end = 0.90),
  c("1", "2", "4", "6", "8")
)

# ----------------------------------------------------------------------------
# 4. CORRECT RUNTIME SUMMARY + BOOTSTRAP 95% CI
# ----------------------------------------------------------------------------
summary_perf <- run_stage("Recalculate performance summary and bootstrap CI", {
  base_summary <- success %>%
    group_by(Workers_num, Workers_f) %>%
    summarise(
      N = n(),
      Median_runtime_seconds = median(Runtime_seconds),
      Mean_runtime_seconds = mean(Runtime_seconds),
      SD_runtime_seconds = sd(Runtime_seconds),
      IQR_runtime_seconds = IQR(Runtime_seconds),
      Min_runtime_seconds = min(Runtime_seconds),
      Max_runtime_seconds = max(Runtime_seconds),
      Median_runtime_minutes = median(Runtime_minutes),
      Mean_runtime_minutes = mean(Runtime_minutes),
      SD_runtime_minutes = sd(Runtime_minutes),
      IQR_runtime_minutes = IQR(Runtime_minutes),
      CV_percent = 100 * sd(Runtime_seconds) / mean(Runtime_seconds),
      Median_parent_peak_RAM_MiB = median(Peak_RAM_Used_MiB_parent_process),
      Median_marker_rows = median(Marker_rows),
      Median_significant_rows = median(Significant_marker_rows_padj_lt_0_05),
      Unique_signature_hashes_within_worker = n_distinct(Top_marker_signature_hash),
      .groups = "drop"
    )

  ci_summary <- success %>%
    group_by(Workers_num) %>%
    group_modify(~ {
      ci <- bootstrap_median_ci(.x$Runtime_minutes, B = 5000)
      tibble(
        CI_lower_minutes = unname(ci["lower"]),
        CI_upper_minutes = unname(ci["upper"])
      )
    }) %>%
    ungroup()

  out <- left_join(base_summary, ci_summary, by = "Workers_num") %>%
    arrange(Workers_num)

  baseline <- out$Median_runtime_seconds[out$Workers_num == 1][1]

  out <- out %>%
    mutate(
      Speedup_vs_1_worker = baseline / Median_runtime_seconds,
      Ideal_speedup = Workers_num,
      Parallel_efficiency = Speedup_vs_1_worker / Workers_num,
      Parallel_efficiency_percent = 100 * Parallel_efficiency,
      Runtime_reduction_percent = 100 * (1 - Median_runtime_seconds / baseline),
      Cells_per_minute = N_CELLS / Median_runtime_minutes,
      Incremental_time_saved_minutes = c(
        NA,
        head(Median_runtime_minutes, -1) - tail(Median_runtime_minutes, -1)
      )
    )

  data.table::fwrite(out, file.path(DATA_DIR, "SourceData_runtime_summary_FIXED.csv"))
  out
})

best_row <- summary_perf %>% slice_min(Median_runtime_minutes, n = 1, with_ties = FALSE)
best_worker <- best_row$Workers_num[1]
best_runtime <- best_row$Median_runtime_minutes[1]
best_speedup <- best_row$Speedup_vs_1_worker[1]
best_reduction <- best_row$Runtime_reduction_percent[1]
one_runtime <- summary_perf$Median_runtime_minutes[summary_perf$Workers_num == 1][1]
eight_runtime <- summary_perf$Median_runtime_minutes[summary_perf$Workers_num == 8][1]

# Statistics: recompute from raw successful runs to keep everything traceable.
kw <- stats::kruskal.test(Runtime_seconds ~ factor(Workers_num), data = success)

pairwise_stats <- do.call(rbind, lapply(combn(c(1, 2, 4, 6, 8), 2, simplify = FALSE), function(z) {
  w1 <- z[1]
  w2 <- z[2]
  wt <- stats::wilcox.test(
    success$Runtime_seconds[success$Workers_num == w1],
    success$Runtime_seconds[success$Workers_num == w2],
    exact = FALSE
  )
  data.frame(
    Worker_1 = w1,
    Worker_2 = w2,
    W = unname(wt$statistic),
    P_value = wt$p.value
  )
}))
pairwise_stats$P_adjusted_BH <- p.adjust(pairwise_stats$P_value, method = "BH")

overall_stats <- data.frame(
  Test = "Kruskal-Wallis",
  Statistic = unname(kw$statistic),
  DF = unname(kw$parameter),
  P_value = kw$p.value
)

data.table::fwrite(overall_stats, file.path(TABLE_DIR, "PBMC68K_Kruskal_Wallis_FINAL.csv"))
data.table::fwrite(pairwise_stats, file.path(TABLE_DIR, "PBMC68K_pairwise_Wilcoxon_BH_FINAL.csv"))

# ----------------------------------------------------------------------------
# 5. FIGURE 1 - MAIN COMPUTATIONAL VALIDATION
# ----------------------------------------------------------------------------
run_stage("Generate Figure 1 - main computational validation", {
  p1a <- ggplot(success, aes(x = Workers_f, y = Runtime_minutes, fill = Workers_f)) +
    geom_boxplot(width = 0.62, alpha = 0.75, outlier.shape = NA, colour = "grey15") +
    geom_jitter(width = 0.08, size = 2.2, alpha = 0.85, colour = "black") +
    scale_fill_manual(values = worker_palette) +
    labs(
      title = "Repeated marker-detection runtime",
      subtitle = paste0("5 executions per configuration; Kruskal-Wallis ", p_label(kw$p.value)),
      x = "Workers", y = "Runtime (minutes)"
    ) +
    guides(fill = "none") +
    publication_theme()

  p1b <- ggplot(summary_perf,
                aes(x = Workers_num, y = Median_runtime_minutes,
                    colour = Workers_f, group = 1)) +
    geom_line(colour = "grey35", linewidth = 0.9) +
    geom_errorbar(
      aes(ymin = CI_lower_minutes, ymax = CI_upper_minutes),
      width = 0.22, linewidth = 0.8, colour = "grey25"
    ) +
    geom_point(size = 4) +
    geom_text(
      aes(label = sprintf("%.2f", Median_runtime_minutes)),
      nudge_y = 2.1, size = 3.5, fontface = "bold", colour = "grey15"
    ) +
    scale_colour_manual(values = worker_palette) +
    scale_x_continuous(breaks = c(1, 2, 4, 6, 8)) +
    expand_limits(y = 0) +
    labs(
      title = "Median runtime with bootstrap 95% CI",
      subtitle = "Confidence intervals recalculated from the five repeated runs",
      x = "Workers", y = "Median runtime (minutes)"
    ) +
    guides(colour = "none") +
    publication_theme()

  p1c <- ggplot(summary_perf, aes(x = Workers_num, y = Speedup_vs_1_worker)) +
    geom_line(aes(y = Ideal_speedup), linetype = "dashed", colour = "grey55", linewidth = 0.9) +
    geom_line(colour = "grey20", linewidth = 1.0) +
    geom_point(aes(colour = Workers_f), size = 4) +
    geom_text(
      aes(label = sprintf("%.2fx", Speedup_vs_1_worker)),
      nudge_y = 0.35, size = 3.4, fontface = "bold"
    ) +
    scale_colour_manual(values = worker_palette) +
    scale_x_continuous(breaks = c(1, 2, 4, 6, 8)) +
    labs(
      title = "Observed speedup",
      subtitle = "Dashed line = ideal linear scaling",
      x = "Workers", y = "Speedup relative to 1 worker"
    ) +
    guides(colour = "none") +
    publication_theme()

  p1d <- ggplot(summary_perf,
                aes(x = Workers_num, y = Parallel_efficiency_percent)) +
    geom_hline(yintercept = 100, linetype = "dashed", colour = "grey60") +
    geom_line(colour = "grey20", linewidth = 1.0) +
    geom_point(aes(colour = Workers_f), size = 4) +
    geom_text(
      aes(label = paste0(round(Parallel_efficiency_percent, 1), "%")),
      nudge_y = 5, size = 3.4, fontface = "bold"
    ) +
    scale_colour_manual(values = worker_palette) +
    scale_x_continuous(breaks = c(1, 2, 4, 6, 8)) +
    scale_y_continuous(labels = function(x) paste0(x, "%")) +
    labs(
      title = "Parallel efficiency",
      subtitle = "Efficiency peaks at 2 workers and declines at higher worker counts",
      x = "Workers", y = "Parallel efficiency"
    ) +
    guides(colour = "none") +
    publication_theme()

  fig1 <- (p1a + p1b) / (p1c + p1d) +
    plot_annotation(
      title = "PBMC68K external validation: runtime scaling under Windows multisession execution",
      subtitle = paste0(
        "Seurat FindAllMarkers() | ", scales::comma(N_CELLS), " cells | ",
        scales::comma(N_GENES), " genes | ", N_CLUSTERS,
        " clusters | 25 successful executions"
      ),
      tag_levels = "A",
      theme = theme(
        plot.title = element_text(face = "bold", size = 17),
        plot.subtitle = element_text(size = 11, colour = "grey30")
      )
    )

  save_plot(fig1, "Figure_1_PBMC68K_main_computational_validation_FINAL", 14, 10.5)
})

# ----------------------------------------------------------------------------
# 6. FIGURE 2 - DIMINISHING RETURNS + OPTIMUM + PARENT RAM
# ----------------------------------------------------------------------------
run_stage("Generate Figure 2 - diminishing returns and optimum", {
  gain_data <- summary_perf %>%
    filter(Workers_num != 1) %>%
    mutate(
      Transition = factor(c("1→2", "2→4", "4→6", "6→8"),
                          levels = c("1→2", "2→4", "4→6", "6→8")),
      Gain_type = ifelse(Incremental_time_saved_minutes >= 0, "Time saved", "Slower")
    )

  p2a <- ggplot(summary_perf,
                aes(x = Workers_f, y = Runtime_reduction_percent, fill = Workers_f)) +
    geom_col(width = 0.68) +
    geom_text(
      aes(label = paste0(round(Runtime_reduction_percent, 1), "%")),
      vjust = -0.45, size = 3.6, fontface = "bold"
    ) +
    scale_fill_manual(values = worker_palette) +
    expand_limits(y = max(summary_perf$Runtime_reduction_percent) * 1.13) +
    labs(
      title = "Runtime reduction relative to one worker",
      x = "Workers", y = "Runtime reduction (%)"
    ) +
    guides(fill = "none") +
    publication_theme()

  p2b <- ggplot(gain_data,
                aes(x = Transition, y = Incremental_time_saved_minutes, fill = Gain_type)) +
    geom_hline(yintercept = 0, linewidth = 0.8, colour = "grey25") +
    geom_col(width = 0.67) +
    geom_text(
      aes(
        label = sprintf("%+.2f min", Incremental_time_saved_minutes),
        vjust = ifelse(Incremental_time_saved_minutes >= 0, -0.45, 1.35)
      ),
      size = 3.6, fontface = "bold"
    ) +
    scale_fill_manual(values = c("Time saved" = "#2A9D8F", "Slower" = "#D55E00")) +
    expand_limits(
      y = c(
        min(-2, min(gain_data$Incremental_time_saved_minutes) * 2),
        max(gain_data$Incremental_time_saved_minutes) * 1.15
      )
    ) +
    labs(
      title = "Incremental gain from additional workers",
      subtitle = "Negative values indicate that the next worker setting was slower",
      x = "Worker transition", y = "Additional time saved (minutes)", fill = NULL
    ) +
    publication_theme()

  best_col <- ifelse(summary_perf$Workers_num == best_worker, "Best", "Other")
  best_palette <- c("Best" = "#2A9D8F", "Other" = "#B8B8B8")

  best_plot_data <- summary_perf %>% mutate(Config = best_col)
  p2c <- ggplot(best_plot_data,
                aes(x = Workers_f, y = Median_runtime_minutes, fill = Config)) +
    geom_col(width = 0.68) +
    geom_text(
      aes(label = sprintf("%.2f", Median_runtime_minutes)),
      vjust = -0.45, size = 3.6, fontface = "bold"
    ) +
    scale_fill_manual(values = best_palette) +
    expand_limits(y = max(summary_perf$Median_runtime_minutes) * 1.12) +
    labs(
      title = "Empirically fastest configuration",
      subtitle = paste0(
        best_worker, " workers: ", sprintf("%.2f", best_runtime),
        " min | ", sprintf("%.2f", best_speedup), "× speedup"
      ),
      x = "Workers", y = "Median runtime (minutes)"
    ) +
    guides(fill = "none") +
    publication_theme()

  p2d <- ggplot(summary_perf,
                aes(x = Workers_f, y = Median_parent_peak_RAM_MiB, colour = Workers_f)) +
    geom_point(size = 4) +
    geom_line(aes(group = 1), colour = "grey40", linewidth = 0.8) +
    geom_text(
      aes(label = round(Median_parent_peak_RAM_MiB, 1)),
      nudge_y = 0.35, size = 3.2
    ) +
    scale_colour_manual(values = worker_palette) +
    labs(
      title = "Measured parent-process peak RAM",
      subtitle = "peakRAM measurement; not aggregate memory across multisession workers",
      x = "Workers", y = "Parent-process peak RAM (MiB)"
    ) +
    guides(colour = "none") +
    publication_theme()

  fig2 <- (p2a + p2b) / (p2c + p2d) +
    plot_annotation(
      title = "PBMC68K external validation: diminishing returns and empirical worker selection",
      tag_levels = "A",
      theme = theme(plot.title = element_text(face = "bold", size = 17))
    )

  save_plot(fig2, "Figure_2_PBMC68K_diminishing_returns_FINAL", 14, 10)
  data.table::fwrite(gain_data, file.path(DATA_DIR, "SourceData_incremental_worker_gains.csv"))
})

# ----------------------------------------------------------------------------
# 7. LOAD SAVED SEURAT OBJECT - NO BENCHMARK RERUN
# ----------------------------------------------------------------------------
pbmc <- run_stage("Load saved PBMC68K Seurat object", {
  require_file(OBJECT_RDS)
  readRDS(OBJECT_RDS)
})

if (!"seurat_clusters" %in% colnames(pbmc[[]])) {
  pbmc$seurat_clusters <- as.character(Idents(pbmc))
}
cluster_levels <- sort_cluster_levels(pbmc$seurat_clusters)
pbmc$seurat_clusters <- factor(as.character(pbmc$seurat_clusters), levels = cluster_levels)
Idents(pbmc) <- "seurat_clusters"
DefaultAssay(pbmc) <- "RNA"

if (!"umap" %in% names(pbmc@reductions)) {
  message("UMAP not present in saved object. Computing UMAP from existing PCA only...")
  if (!"pca" %in% names(pbmc@reductions)) {
    stop("Neither UMAP nor PCA is present in the saved object.")
  }
  n_dims <- min(30, ncol(Embeddings(pbmc, reduction = "pca")))
  pbmc <- RunUMAP(pbmc, dims = 1:n_dims, verbose = FALSE)
  saveRDS(pbmc, OBJECT_RDS)  # overwrite same checkpoint; no extra large object
}











































































# ----------------------------------------------------------------------------
# 8. BROAD MARKER-SCORE ANNOTATION
# ----------------------------------------------------------------------------

marker_sets <- list(
  "T cells" = c(
    "CD3D", "CD3E", "CD3G", "TRBC1", "TRBC2",
    "IL7R", "LTB", "CCR7", "MAL"
  ),
  
  "Regulatory T" = c(
    "FOXP3", "IL2RA", "CTLA4", "TNFRSF4",
    "TIGIT", "IKZF2"
  ),
  
  "NK / cytotoxic" = c(
    "NKG7", "GNLY", "PRF1", "GZMB", "GZMH",
    "CTSW", "CCL5", "KLRD1"
  ),
  
  "B cells" = c(
    "MS4A1", "CD79A", "CD79B", "CD19", "CD37",
    "CD74", "CD22", "PAX5", "FCER2"
  ),
  
  "Classical monocytes" = c(
    "LYZ", "S100A8", "S100A9", "FCN1",
    "CTSS", "VCAN", "S100A12", "TYMP"
  ),
  
  "FCGR3A+ monocytes" = c(
    "FCGR3A", "LST1", "MS4A7", "LILRB1",
    "IFITM3", "CTSS", "CFD"
  ),
  
  "Dendritic cells" = c(
    "FCER1A", "CD1C", "CLEC10A",
    "HLA-DRA", "CLEC9A", "XCR1", "BATF3"
  ),
  
  "Platelets" = c(
    "PPBP", "PF4", "NRGN", "GNG11", "RGS18"
  ),
  
  "Cycling cells" = c(
    "MKI67", "STMN1", "TOP2A",
    "BIRC5", "UBE2C", "TYMS", "TUBB"
  ),
  
  "Erythroid" = c(
    "HBB", "HBA1", "HBA2",
    "HBG1", "ALAS2", "AHSP"
  ),
  
  "CD34+ progenitor-like" = c(
    "CD34", "MS4A3", "GATA2",
    "KIT", "SOX4", "PRG2"
  )
)


# Helper used in Sections 8 and 9.
# Extracts the trailing cluster number from labels such as:
# C0, C12, cl-0, cl_0, g0, etc.
restore_numeric_cluster_names <- function(x) {
  
  x <- as.character(x)
  
  cleaned <- sub(
    "^.*?([0-9]+)$",
    "\\1",
    x,
    perl = TRUE
  )
  
  if (any(!grepl("^[0-9]+$", cleaned))) {
    stop(
      "Could not recover numeric cluster labels from: ",
      paste(x, collapse = ", ")
    )
  }
  
  cleaned
}


annotation_result <- run_stage(
  "Calculate broad marker-score annotations",
  {
    
    # ------------------------------------------------------------------------
    # 8A. Determine which canonical markers are available
    # ------------------------------------------------------------------------
    
    available_sets <- lapply(
      marker_sets,
      function(x) intersect(x, rownames(pbmc))
    )
    
    all_marker_genes <- unique(
      unlist(available_sets)
    )
    
    if (length(all_marker_genes) < 5) {
      stop(
        "Too few canonical marker genes are present in the PBMC68K RNA assay."
      )
    }
    
    
    # ------------------------------------------------------------------------
    # 8B. Save marker-panel availability
    # ------------------------------------------------------------------------
    
    marker_availability <- do.call(
      rbind,
      lapply(names(marker_sets), function(ct) {
        
        requested <- marker_sets[[ct]]
        
        present <- intersect(
          requested,
          rownames(pbmc)
        )
        
        missing <- setdiff(
          requested,
          rownames(pbmc)
        )
        
        data.frame(
          Marker_signature = ct,
          Requested_markers = length(requested),
          Present_markers = length(present),
          Present_genes = paste(
            present,
            collapse = "; "
          ),
          Missing_genes = paste(
            missing,
            collapse = "; "
          ),
          stringsAsFactors = FALSE
        )
      })
    )
    
    data.table::fwrite(
      marker_availability,
      file.path(
        TABLE_DIR,
        "PBMC68K_marker_signature_gene_availability.csv"
      )
    )
    
    
    # ------------------------------------------------------------------------
    # 8C. Make a safe temporary grouping variable
    #
    # Instead of grouping directly by numeric clusters,
    # use C0, C1, C2 ... C15.
    # ------------------------------------------------------------------------
    
    pbmc$cluster_average_group <- paste0(
      "C",
      as.character(pbmc$seurat_clusters)
    )
    
    
    # ------------------------------------------------------------------------
    # 8D. Average expression of canonical markers by cluster
    # ------------------------------------------------------------------------
    
    avg_list <- suppressMessages(
      suppressWarnings(
        Seurat::AverageExpression(
          object = pbmc,
          assays = "RNA",
          features = all_marker_genes,
          group.by = "cluster_average_group",
          layer = "data",
          verbose = FALSE
        )
      )
    )
    
    if (!"RNA" %in% names(avg_list)) {
      stop(
        "AverageExpression() did not return an RNA matrix."
      )
    }
    
    avg_marker_expr <- as.matrix(
      avg_list$RNA
    )
    
    
    # ------------------------------------------------------------------------
    # 8E. Restore real cluster labels
    # ------------------------------------------------------------------------
    
    original_average_names <- colnames(
      avg_marker_expr
    )
    
    cleaned_average_names <- restore_numeric_cluster_names(
      original_average_names
    )
    
    colnames(avg_marker_expr) <- cleaned_average_names
    
    message(
      "\nAverageExpression cluster mapping:\n",
      paste(
        original_average_names,
        " -> ",
        cleaned_average_names,
        collapse = "\n"
      )
    )
    
    
    # ------------------------------------------------------------------------
    # 8F. Check expected clusters
    # ------------------------------------------------------------------------
    
    missing_clusters <- setdiff(
      cluster_levels,
      colnames(avg_marker_expr)
    )
    
    if (length(missing_clusters) > 0) {
      
      stop(
        "Clusters still missing after name restoration: ",
        paste(
          missing_clusters,
          collapse = ", "
        ),
        "\nAvailable clusters: ",
        paste(
          colnames(avg_marker_expr),
          collapse = ", "
        )
      )
    }
    
    avg_marker_expr <- avg_marker_expr[
      ,
      cluster_levels,
      drop = FALSE
    ]
    
    
    # ------------------------------------------------------------------------
    # 8G. Gene-wise Z scores across clusters
    # ------------------------------------------------------------------------
    
    gene_z <- zscore_rows(
      avg_marker_expr
    )
    
    
    # ------------------------------------------------------------------------
    # 8H. Broad cell-lineage signature scores
    # ------------------------------------------------------------------------
    
    score_mat <- matrix(
      NA_real_,
      nrow = length(available_sets),
      ncol = length(cluster_levels),
      dimnames = list(
        names(available_sets),
        cluster_levels
      )
    )
    
    for (ct in names(available_sets)) {
      
      gs <- intersect(
        available_sets[[ct]],
        rownames(gene_z)
      )
      
      if (length(gs) > 0) {
        
        score_mat[ct, ] <- colMeans(
          gene_z[
            gs,
            ,
            drop = FALSE
          ],
          na.rm = TRUE
        )
      }
    }
    
    
    # ------------------------------------------------------------------------
    # 8I. Determine highest-scoring signature for every cluster
    # ------------------------------------------------------------------------
    
    annotation <- do.call(
      rbind,
      lapply(cluster_levels, function(cl) {
        
        s <- score_mat[, cl]
        
        s[
          !is.finite(s)
        ] <- -Inf
        
        if (all(s == -Inf)) {
          
          return(
            data.frame(
              Cluster = cl,
              Marker_score_label = "Unresolved",
              Top_score = NA_real_,
              Second_best_label = NA_character_,
              Second_score = NA_real_,
              Score_margin = NA_real_,
              Marker_evidence = "",
              stringsAsFactors = FALSE
            )
          )
        }
        
        ord <- order(
          s,
          decreasing = TRUE
        )
        
        top_type <- names(s)[
          ord[1]
        ]
        
        top_score <- unname(
          s[
            ord[1]
          ]
        )
        
        if (length(ord) >= 2) {
          
          second_type <- names(s)[
            ord[2]
          ]
          
          second_score <- unname(
            s[
              ord[2]
            ]
          )
          
        } else {
          
          second_type <- NA_character_
          second_score <- NA_real_
        }
        
        
        # --------------------------------------------------------------------
        # Strongest canonical markers supporting the winning signature
        # --------------------------------------------------------------------
        
        evidence_genes <- available_sets[[top_type]]
        
        evidence_present <- intersect(
          evidence_genes,
          rownames(avg_marker_expr)
        )
        
        if (length(evidence_present) > 0) {
          
          ev <- avg_marker_expr[
            evidence_present,
            cl,
            drop = TRUE
          ]
          
          ev <- sort(
            ev,
            decreasing = TRUE
          )
          
          evidence_present <- names(ev)[
            seq_len(
              min(
                4,
                length(ev)
              )
            )
          ]
          
        } else {
          
          evidence_present <- character(0)
        }
        
        
        data.frame(
          Cluster = as.character(cl),
          Marker_score_label = top_type,
          Top_score = top_score,
          Second_best_label = second_type,
          Second_score = second_score,
          Score_margin = ifelse(
            is.finite(second_score),
            top_score - second_score,
            NA_real_
          ),
          Marker_evidence = paste(
            evidence_present,
            collapse = "; "
          ),
          stringsAsFactors = FALSE
        )
      })
    )
    
    
    # ------------------------------------------------------------------------
    # Return all objects needed later
    # ------------------------------------------------------------------------
    
    list(
      annotation = annotation,
      score_mat = score_mat,
      avg_marker_expr = avg_marker_expr,
      available_sets = available_sets,
      marker_availability = marker_availability
    )
  }
)


# ----------------------------------------------------------------------------
# 8J. Extract results
# ----------------------------------------------------------------------------

cluster_annotation <- annotation_result$annotation

score_mat <- annotation_result$score_mat

avg_marker_expr <- annotation_result$avg_marker_expr

available_sets <- annotation_result$available_sets


# ----------------------------------------------------------------------------
# 8K. ADD BROAD MARKER-SCORE LINEAGE TO EVERY CELL
# ----------------------------------------------------------------------------

# Cluster -> lineage lookup
lineage_map <- setNames(
  as.character(cluster_annotation$Marker_score_label),
  as.character(cluster_annotation$Cluster)
)

# Generate exactly one lineage label per cell
cell_clusters <- as.character(pbmc$seurat_clusters)

cell_lineage <- unname(
  lineage_map[cell_clusters]
)

# Safety checks
if (length(cell_lineage) != ncol(pbmc)) {
  stop(
    "Lineage-vector length mismatch: ",
    length(cell_lineage),
    " labels for ",
    ncol(pbmc),
    " cells."
  )
}

if (anyNA(cell_lineage)) {
  bad_clusters <- unique(
    cell_clusters[is.na(cell_lineage)]
  )
  
  stop(
    "These clusters have no lineage assignment: ",
    paste(bad_clusters, collapse = ", ")
  )
}

# Add metadata in exact cell order
pbmc$marker_score_lineage <- cell_lineage

message(
  "Successfully assigned lineage labels to ",
  format(ncol(pbmc), big.mark = ","),
  " cells."
)


# ----------------------------------------------------------------------------
# 8L. DEFINE LINEAGE ORDER + FACTOR LEVELS
# ----------------------------------------------------------------------------

# Order lineages by abundance
lineage_counts <- sort(
  table(pbmc$marker_score_lineage),
  decreasing = TRUE
)

lineage_order <- names(lineage_counts)

# Convert metadata to factor
pbmc$marker_score_lineage <- factor(
  as.character(pbmc$marker_score_lineage),
  levels = lineage_order
)

# THIS was the missing object
lineage_levels <- levels(
  pbmc$marker_score_lineage
)

if (length(lineage_levels) == 0) {
  stop("No lineage levels were generated.")
}

message(
  "Lineage levels: ",
  paste(lineage_levels, collapse = " | ")
)


# ----------------------------------------------------------------------------
# 8M. LINEAGE PLOTTING PALETTE
# ----------------------------------------------------------------------------

lineage_palette <- setNames(
  viridisLite::turbo(
    n = length(lineage_levels),
    begin = 0.05,
    end = 0.95
  ),
  lineage_levels
)

# Verify palette
if (
  length(lineage_palette) !=
  length(lineage_levels)
) {
  stop("Lineage palette generation failed.")
}


# ----------------------------------------------------------------------------
# 8N. CELL-LINEAGE COMPOSITION TABLE
# ----------------------------------------------------------------------------

composition <- pbmc[[]] %>%
  dplyr::count(
    marker_score_lineage,
    name = "Cells",
    .drop = FALSE
  ) %>%
  dplyr::mutate(
    Percent = 100 * Cells / sum(Cells)
  ) %>%
  dplyr::arrange(
    dplyr::desc(Cells)
  )

# Remove unused zero-count categories if any
composition <- composition %>%
  dplyr::filter(Cells > 0)

data.table::fwrite(
  cluster_annotation,
  file.path(
    TABLE_DIR,
    "PBMC68K_cluster_marker_score_annotations.csv"
  )
)

data.table::fwrite(
  composition,
  file.path(
    TABLE_DIR,
    "PBMC68K_marker_score_lineage_composition.csv"
  )
)

message("\nCluster × lineage assignment:")
print(
  table(
    Cluster = pbmc$seurat_clusters,
    Lineage = pbmc$marker_score_lineage
  )
)

message("\nLineage composition:")
print(composition)

message("\nSECTION 8K-8N COMPLETED SUCCESSFULLY")

# ----------------------------------------------------------------------------
# 8O. Prepare signature-score heatmap source data
# ----------------------------------------------------------------------------

score_df <- as.data.frame(
  as.table(score_mat),
  stringsAsFactors = FALSE
)

names(score_df) <- c(
  "Marker_signature",
  "Cluster",
  "Score"
)

score_df$Cluster <- factor(
  score_df$Cluster,
  levels = cluster_levels
)

data.table::fwrite(
  score_df,
  file.path(
    DATA_DIR,
    "SourceData_marker_score_heatmap.csv"
  )
)


# ----------------------------------------------------------------------------
# 8P. Remove temporary grouping column
# ----------------------------------------------------------------------------

pbmc$cluster_average_group <- NULL


message(
  "\n========================================================"
)

message(
  "SECTION 8 COMPLETED SUCCESSFULLY"
)

message(
  "========================================================\n"
)

print(
  cluster_annotation
)

message(
  "\nBroad marker-score lineage composition:"
)

print(
  composition
)



























# ================================================================
# SECTION 9 REPAIR PREAMBLE
# Run this ONCE before continuing Section 9
# ================================================================

if (file.exists(FULL_MARKER_FILE)) {
  
  message("Loading full marker table...")
  
  markers <- as.data.frame(
    data.table::fread(FULL_MARKER_FILE)
  )
  
} else if (file.exists(TOP10_MARKER_FILE)) {
  
  message("Full marker table not found; loading top-10 marker table...")
  
  markers <- as.data.frame(
    data.table::fread(TOP10_MARKER_FILE)
  )
  
} else {
  
  stop(
    "Neither FULL_MARKER_FILE nor TOP10_MARKER_FILE exists."
  )
}

# Check gene column
if (!"gene" %in% names(markers)) {
  stop("Marker table does not contain a 'gene' column.")
}

# Detect fold-change column
if ("avg_log2FC" %in% names(markers)) {
  
  lfc_col <- "avg_log2FC"
  
} else if ("avg_logFC" %in% names(markers)) {
  
  lfc_col <- "avg_logFC"
  
} else {
  
  stop(
    "Marker table contains neither avg_log2FC nor avg_logFC."
  )
}

markers$cluster <- as.character(markers$cluster)
markers$gene <- as.character(markers$gene)

# Flag genes that are useful for the pretty heatmap
markers$informative_name <- !grepl(
  paste0(
    "^(MT-|RPL|RPS|RP[0-9]|RP11-|",
    "AC[0-9]|AL[0-9]|CTD-|",
    "LINC[0-9]|MIR[0-9]|LOC[0-9])"
  ),
  markers$gene,
  ignore.case = FALSE
)

message(
  "Marker table loaded successfully: ",
  format(nrow(markers), big.mark = ","),
  " rows"
)

message("Fold-change column: ", lfc_col)
message(
  "Clusters: ",
  paste(sort(unique(markers$cluster)), collapse = ", ")
)

# ----------------------------------------------------------------------------
# 9. MARKER TABLE + TOP INFORMATIVE MARKERS FOR HEATMAP
# ----------------------------------------------------------------------------

marker_info <- run_stage(
  "Prepare top-marker evidence and heatmap genes",
  {
    
    # ------------------------------------------------------------------------
    # 9A. Load marker table
    # ------------------------------------------------------------------------
    
    if (file.exists(FULL_MARKER_FILE)) {
      
      message(
        "Loading full marker table."
      )
      
      markers <- as.data.frame(
        data.table::fread(
          FULL_MARKER_FILE
        )
      )
      
    } else if (file.exists(TOP10_MARKER_FILE)) {
      
      warning(
        paste0(
          "Full marker table was not found. ",
          "Using top-10 marker table as fallback."
        )
      )
      
      markers <- as.data.frame(
        data.table::fread(
          TOP10_MARKER_FILE
        )
      )
      
    } else {
      
      stop(
        "Neither the full marker table nor top-10 marker table was found."
      )
    }
    
    
    # ------------------------------------------------------------------------
    # 9B. Verify required columns
    # ------------------------------------------------------------------------
    
    if (!"gene" %in% names(markers)) {
      
      stop(
        "Marker table has no 'gene' column."
      )
    }
    
    
    lfc_col <- if (
      "avg_log2FC" %in% names(markers)
    ) {
      
      "avg_log2FC"
      
    } else if (
      "avg_logFC" %in% names(markers)
    ) {
      
      "avg_logFC"
      
    } else {
      
      stop(
        paste0(
          "Marker table has neither ",
          "'avg_log2FC' nor 'avg_logFC'."
        )
      )
    }
    
    
    markers$cluster <- as.character(
      markers$cluster
    )
    
    markers$gene <- as.character(
      markers$gene
    )
    
    
    # ------------------------------------------------------------------------
    # 9C. Flag common uninformative genes for visualization
    #
    # Important:
    # they remain in the source marker table.
    # We exclude them only when choosing genes for the pretty heatmap.
    # ------------------------------------------------------------------------
    
    markers$informative_name <- !grepl(
      paste0(
        "^(MT-|RPL|RPS|RP[0-9]|RP11-|",
        "AC[0-9]|AL[0-9]|CTD-|",
        "LINC[0-9]|MIR[0-9]|LOC[0-9])"
      ),
      markers$gene,
      ignore.case = FALSE
    )
    
    
    # ------------------------------------------------------------------------
    # 9D. Select top 3 informative markers from every cluster
    # ------------------------------------------------------------------------
    
    top_list <- lapply(
      cluster_levels,
      function(cl) {
        
        x <- markers[
          markers$cluster == cl &
            markers$informative_name,
          ,
          drop = FALSE
        ]
        
        
        # If filtering removed everything, fall back to all markers
        if (nrow(x) == 0) {
          
          x <- markers[
            markers$cluster == cl,
            ,
            drop = FALSE
          ]
        }
        
        
        x_pref <- x
        
        
        # Prefer statistically significant markers
        if (
          "p_val_adj" %in% names(x_pref)
        ) {
          
          y <- x_pref[
            is.na(x_pref$p_val_adj) |
              x_pref$p_val_adj < 0.05,
            ,
            drop = FALSE
          ]
          
          if (nrow(y) >= 3) {
            x_pref <- y
          }
        }
        
        
        # Prefer genes detected in >=10% of target cluster
        if (
          "pct.1" %in% names(x_pref)
        ) {
          
          y <- x_pref[
            is.na(x_pref$pct.1) |
              x_pref$pct.1 >= 0.10,
            ,
            drop = FALSE
          ]
          
          if (nrow(y) >= 3) {
            x_pref <- y
          }
        }
        
        
        if (nrow(x_pref) < 3) {
          x_pref <- x
        }
        
        
        
        # Highest log-fold-change first
        x_pref <- x_pref[
          order(
            -x_pref[[lfc_col]]
          ),
          ,
          drop = FALSE
        ]
        
        
        head(
          x_pref,
          3
        )
      }
    )
    
    
    top_markers <- data.table::rbindlist(
      top_list,
      fill = TRUE
    )
    
    top_markers <- as.data.frame(
      top_markers
    )
    
    top_markers$cluster <- as.character(
      top_markers$cluster
    )
    
    
    # ------------------------------------------------------------------------
    # 9E. Create cluster-level marker evidence
    # ------------------------------------------------------------------------
    
    top_evidence <- top_markers %>%
      
      dplyr::group_by(
        cluster
      ) %>%
      
      dplyr::summarise(
        Top_marker_evidence = paste(
          head(
            gene,
            5
          ),
          collapse = "; "
        ),
        .groups = "drop"
      )
    
    
    annotation2 <- dplyr::left_join(
      cluster_annotation,
      top_evidence,
      by = c(
        "Cluster" = "cluster"
      )
    )
    
    
    data.table::fwrite(
      annotation2,
      file.path(
        TABLE_DIR,
        "PBMC68K_cluster_annotation_WITH_EVIDENCE.csv"
      )
    )
    
    
    # ------------------------------------------------------------------------
    # 9F. Genes to include in top-marker heatmap
    # ------------------------------------------------------------------------
    
    heat_genes <- unique(
      top_markers$gene
    )
    
    heat_genes <- heat_genes[
      heat_genes %in% rownames(pbmc)
    ]
    
    if (length(heat_genes) == 0) {
      
      stop(
        "No selected heatmap genes are present in the Seurat object."
      )
    }
    
    
    # ------------------------------------------------------------------------
    # 9G. Safe grouping variable for AverageExpression
    # ------------------------------------------------------------------------
    
    pbmc$cluster_average_group <- paste0(
      "C",
      as.character(
        pbmc$seurat_clusters
      )
    )
    
    
    # ------------------------------------------------------------------------
    # 9H. Average expression of top marker genes
    # ------------------------------------------------------------------------
    
    avg_top_list <- suppressMessages(
      suppressWarnings(
        Seurat::AverageExpression(
          object = pbmc,
          assays = "RNA",
          features = heat_genes,
          group.by = "cluster_average_group",
          layer = "data",
          verbose = FALSE
        )
      )
    )
    
    
    if (!"RNA" %in% names(avg_top_list)) {
      
      stop(
        "AverageExpression() did not return an RNA matrix for the top markers."
      )
    }
    
    
    avg_top <- as.matrix(
      avg_top_list$RNA
    )
    
    
    # ------------------------------------------------------------------------
    # 9I. Robust restoration of actual numeric cluster labels
    # ------------------------------------------------------------------------
    
    original_top_names <- colnames(
      avg_top
    )
    
    cleaned_top_names <- restore_numeric_cluster_names(
      original_top_names
    )
    
    colnames(avg_top) <- cleaned_top_names
    
    
    message(
      "\nTop-marker AverageExpression cluster mapping:\n",
      paste(
        original_top_names,
        " -> ",
        cleaned_top_names,
        collapse = "\n"
      )
    )
    
    
    # ------------------------------------------------------------------------
    # 9J. Verify all clusters are present
    # ------------------------------------------------------------------------
    
    missing_clusters_top <- setdiff(
      cluster_levels,
      colnames(avg_top)
    )
    
    
    if (length(missing_clusters_top) > 0) {
      
      stop(
        "Clusters missing from top-marker AverageExpression: ",
        paste(
          missing_clusters_top,
          collapse = ", "
        ),
        "\nAvailable columns: ",
        paste(
          colnames(avg_top),
          collapse = ", "
        )
      )
    }
    
    
    # ------------------------------------------------------------------------
    # 9K. Restrict to available genes and correct cluster order
    # ------------------------------------------------------------------------
    
    heat_genes_present <- intersect(
      heat_genes,
      rownames(avg_top)
    )
    
    
    avg_top <- avg_top[
      heat_genes_present,
      cluster_levels,
      drop = FALSE
    ]
    
    
    # ------------------------------------------------------------------------
    # 9L. Standardize expression for visualization
    # ------------------------------------------------------------------------
    
    top_z <- zscore_rows(
      avg_top
    )
    
    
    # Clip extreme Z-scores so one gene cannot dominate colour scaling
    top_z[
      top_z > 2.5
    ] <- 2.5
    
    top_z[
      top_z < -2.5
    ] <- -2.5
    
    
    # ------------------------------------------------------------------------
    # 9M. Preserve gene order according to source cluster + fold change
    # ------------------------------------------------------------------------
    
    gene_order_df <- top_markers %>%
      dplyr::select(
        cluster,
        gene,
        dplyr::all_of(lfc_col)
      ) %>%
      dplyr::arrange(
        factor(
          cluster,
          levels = cluster_levels
        ),
        dplyr::desc(.data[[lfc_col]])
      ) %>%
      dplyr::distinct(
        gene,
        .keep_all = TRUE
      )
    
    
    heat_gene_order <- gene_order_df$gene[
      gene_order_df$gene %in%
        rownames(top_z)
    ]
    
    
    # ------------------------------------------------------------------------
    # 9N. Long-form heatmap source data
    # ------------------------------------------------------------------------
    
    heat_df <- as.data.frame(
      as.table(top_z),
      stringsAsFactors = FALSE
    )
    
    
    names(heat_df) <- c(
      "Gene",
      "Cluster",
      "Z_score"
    )
    
    
    heat_df$Cluster <- factor(
      heat_df$Cluster,
      levels = cluster_levels
    )
    
    
    heat_df$Gene <- factor(
      heat_df$Gene,
      levels = rev(
        heat_gene_order
      )
    )
    
    
    # ------------------------------------------------------------------------
    # 9O. Save raw cluster-average top-marker expression too
    # ------------------------------------------------------------------------
    
    avg_top_df <- as.data.frame(
      avg_top
    )
    
    avg_top_df$Gene <- rownames(
      avg_top_df
    )
    
    avg_top_df <- avg_top_df[
      ,
      c(
        "Gene",
        cluster_levels
      ),
      drop = FALSE
    ]
    
    
    data.table::fwrite(
      avg_top_df,
      file.path(
        DATA_DIR,
        "SourceData_top_marker_average_expression.csv"
      )
    )
    
    
    # ------------------------------------------------------------------------
    # Remove temporary grouping field
    # ------------------------------------------------------------------------
    
    pbmc$cluster_average_group <- NULL
    
    
    # ------------------------------------------------------------------------
    # Return everything needed by downstream figure sections
    # ------------------------------------------------------------------------
    
    list(
      markers = markers,
      top_markers = top_markers,
      heat_df = heat_df,
      annotation2 = annotation2,
      avg_top = avg_top,
      top_z = top_z
    )
  }
)


# ----------------------------------------------------------------------------
# 9P. Save Section 9 outputs
# ----------------------------------------------------------------------------

data.table::fwrite(
  marker_info$top_markers,
  file.path(
    TABLE_DIR,
    "PBMC68K_top3_informative_markers_per_cluster.csv"
  )
)


data.table::fwrite(
  marker_info$heat_df,
  file.path(
    DATA_DIR,
    "SourceData_top_marker_heatmap.csv"
  )
)


message(
  "\n========================================================"
)

message(
  "SECTION 9 COMPLETED SUCCESSFULLY"
)

message(
  "========================================================\n"
)


message(
  "Top informative markers per cluster:"
)

print(
  marker_info$top_markers[
    ,
    c(
      "cluster",
      "gene",
      lfc_col
    )
  ]
)


message(
  "\nCluster annotations with marker evidence:"
)

print(
  marker_info$annotation2
)










# ============================================================================
# FINAL CONSERVATIVE BIOLOGICAL LABEL CORRECTION
# Place AFTER Section 9 and BEFORE figure-generation sections
# ============================================================================

manual_label_overrides <- c(
  "1"  = "T cells with regulatory-associated signature",
  "9"  = "T-like / unresolved",
  "11" = "Unresolved rare cluster"
)

# Update cluster annotation table
cluster_annotation$Final_label <- cluster_annotation$Marker_score_label

for (cl in names(manual_label_overrides)) {
  cluster_annotation$Final_label[
    as.character(cluster_annotation$Cluster) == cl
  ] <- manual_label_overrides[[cl]]
}

# Update annotation-with-evidence table if Section 9 created it
if (exists("marker_info") && !is.null(marker_info$annotation2)) {
  
  marker_info$annotation2$Final_label <-
    marker_info$annotation2$Marker_score_label
  
  for (cl in names(manual_label_overrides)) {
    marker_info$annotation2$Final_label[
      as.character(marker_info$annotation2$Cluster) == cl
    ] <- manual_label_overrides[[cl]]
  }
  
  data.table::fwrite(
    marker_info$annotation2,
    file.path(
      TABLE_DIR,
      "PBMC68K_cluster_annotation_WITH_EVIDENCE_FINAL.csv"
    )
  )
}

# Map final conservative labels to every cell
final_lineage_map <- setNames(
  cluster_annotation$Final_label,
  as.character(cluster_annotation$Cluster)
)

final_cell_labels <- unname(
  final_lineage_map[
    as.character(pbmc$seurat_clusters)
  ]
)

if (anyNA(final_cell_labels)) {
  stop("Some cells could not be assigned a final conservative label.")
}

pbmc$final_broad_lineage <- final_cell_labels

# Order by abundance
final_lineage_order <- names(
  sort(
    table(pbmc$final_broad_lineage),
    decreasing = TRUE
  )
)

pbmc$final_broad_lineage <- factor(
  pbmc$final_broad_lineage,
  levels = final_lineage_order
)

# Recalculate composition
final_composition <- pbmc[[]] %>%
  dplyr::count(
    final_broad_lineage,
    name = "Cells"
  ) %>%
  dplyr::mutate(
    Percent = 100 * Cells / sum(Cells)
  ) %>%
  dplyr::arrange(
    dplyr::desc(Cells)
  )

# Save final tables
data.table::fwrite(
  cluster_annotation,
  file.path(
    TABLE_DIR,
    "PBMC68K_cluster_annotations_CONSERVATIVE_FINAL.csv"
  )
)

data.table::fwrite(
  final_composition,
  file.path(
    TABLE_DIR,
    "PBMC68K_lineage_composition_CONSERVATIVE_FINAL.csv"
  )
)

message("\nFINAL CONSERVATIVE LABELS:")
print(
  cluster_annotation[
    ,
    c(
      "Cluster",
      "Marker_score_label",
      "Final_label",
      "Marker_evidence"
    )
  ]
)

message("\nFINAL COMPOSITION:")
print(final_composition)

message(
  "\nConservative biological annotation correction completed successfully."
)





# ----------------------------------------------------------------------------
# 10. FIGURE 3 - BIOLOGICAL OVERVIEW (CONSERVATIVE FINAL VERSION)
# ----------------------------------------------------------------------------
run_stage("Generate Figure 3 - biological overview", {
  
  # --------------------------------------------------------------------------
  # Safety checks
  # --------------------------------------------------------------------------
  if (!"final_broad_lineage" %in% colnames(pbmc[[]])) {
    stop("Metadata column 'final_broad_lineage' is missing. Please run the conservative label-correction block first.")
  }
  
  if (!exists("final_composition")) {
    stop("Object 'final_composition' is missing. Please run the conservative label-correction block first.")
  }
  
  # --------------------------------------------------------------------------
  # Cluster colours
  # --------------------------------------------------------------------------
  cluster_cols <- setNames(
    viridisLite::turbo(
      length(cluster_levels),
      begin = 0.05,
      end = 0.95
    ),
    cluster_levels
  )
  
  # --------------------------------------------------------------------------
  # Final lineage levels and palette
  # --------------------------------------------------------------------------
  lineage_levels <- levels(pbmc$final_broad_lineage)
  
  if (is.null(lineage_levels)) {
    lineage_levels <- unique(as.character(pbmc$final_broad_lineage))
    pbmc$final_broad_lineage <- factor(
      as.character(pbmc$final_broad_lineage),
      levels = lineage_levels
    )
  }
  
  lineage_palette <- setNames(
    viridisLite::turbo(
      length(lineage_levels),
      begin = 0.05,
      end = 0.95
    ),
    lineage_levels
  )
  
  # --------------------------------------------------------------------------
  # Panel A - UMAP by cluster
  # --------------------------------------------------------------------------
  p3a <- DimPlot(
    pbmc,
    reduction = "umap",
    group.by = "seurat_clusters",
    label = TRUE,
    repel = TRUE,
    cols = unname(cluster_cols),
    pt.size = 0.12,
    raster = TRUE
  ) +
    labs(
      title = "PBMC68K cluster structure",
      subtitle = paste0(
        scales::comma(ncol(pbmc)),
        " cells across ",
        length(cluster_levels),
        " clusters"
      )
    ) +
    publication_theme() +
    theme(
      legend.position = "none"
    )
  
  # --------------------------------------------------------------------------
  # Panel B - UMAP by conservative broad lineage
  # --------------------------------------------------------------------------
  p3b <- DimPlot(
    pbmc,
    reduction = "umap",
    group.by = "final_broad_lineage",
    label = TRUE,
    repel = TRUE,
    cols = lineage_palette,
    pt.size = 0.12,
    raster = TRUE
  ) +
    labs(
      title = "Broad marker-score lineage map",
      subtitle = "Conservative lineage labels derived from canonical marker signatures"
    ) +
    publication_theme() +
    theme(
      legend.position = "right"
    )
  
  # --------------------------------------------------------------------------
  # Panel C - Canonical marker heatmap (better than crowded dot plot)
  # --------------------------------------------------------------------------
  canonical_markers <- c(
    "CD3D",   # pan T
    "IL7R",   # CD4 / naive-memory T
    "FOXP3",  # regulatory-associated T
    "NKG7",   # NK / cytotoxic
    "GZMK",   # cytotoxic / activated T
    "MS4A1",  # B cells
    "CD79A",  # B cells
    "LYZ",    # myeloid
    "FCN1",   # classical monocytes
    "FCGR3A", # FCGR3A+ monocytes
    "FCER1A", # dendritic cells
    "CLEC9A", # cDC1-like
    "PPBP",   # platelets
    "MKI67",  # cycling
    "CD34"    # progenitor-like
  )
  
  canonical_markers <- canonical_markers[
    canonical_markers %in% rownames(pbmc)
  ]
  
  if (length(canonical_markers) < 5) {
    stop("Too few canonical markers found for heatmap generation.")
  }
  
  avg_expr_list <- suppressWarnings(
    Seurat::AverageExpression(
      pbmc,
      assays = "RNA",
      features = canonical_markers,
      group.by = "seurat_clusters",
      layer = "data",
      verbose = FALSE
    )
  )
  
  avg_expr_mat <- as.matrix(avg_expr_list$RNA)
  
  # Handle Seurat's column naming sometimes becoming g0, g1, etc.
  current_cols <- colnames(avg_expr_mat)
  cleaned_cols <- gsub("^g", "", current_cols)
  cleaned_cols <- gsub("^cl[-_]", "", cleaned_cols)
  colnames(avg_expr_mat) <- cleaned_cols
  
  missing_clusters <- setdiff(cluster_levels, colnames(avg_expr_mat))
  if (length(missing_clusters) > 0) {
    stop(
      paste(
        "Missing clusters in average-expression matrix:",
        paste(missing_clusters, collapse = ", ")
      )
    )
  }
  
  avg_expr_mat <- avg_expr_mat[
    canonical_markers,
    cluster_levels,
    drop = FALSE
  ]
  
  # Row-wise z-score
  zscore_rows <- function(mat) {
    t(scale(t(mat)))
  }
  
  heat_mat <- zscore_rows(avg_expr_mat)
  heat_mat[is.na(heat_mat)] <- 0
  
  heat_df <- as.data.frame(as.table(heat_mat))
  colnames(heat_df) <- c("Gene", "Cluster", "ScaledExpression")
  
  heat_df$Gene <- factor(
    heat_df$Gene,
    levels = rev(canonical_markers)
  )
  
  heat_df$Cluster <- factor(
    heat_df$Cluster,
    levels = cluster_levels
  )
  
  p3c <- ggplot(
    heat_df,
    aes(
      x = Cluster,
      y = Gene,
      fill = ScaledExpression
    )
  ) +
    geom_tile(color = "white", linewidth = 0.25) +
    scale_fill_viridis_c(
      option = "D",
      end = 0.95
    ) +
    labs(
      title = "Canonical PBMC marker expression",
      subtitle = "Cluster-level average expression (row-scaled z-scores)",
      x = "Cluster",
      y = "Marker genes",
      fill = "Scaled\nexpression"
    ) +
    publication_theme() +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      panel.grid = element_blank()
    )
  
  # --------------------------------------------------------------------------
  # Panel D - Conservative lineage composition
  # --------------------------------------------------------------------------
  comp_plot <- final_composition %>%
    dplyr::mutate(
      final_broad_lineage = factor(
        final_broad_lineage,
        levels = rev(as.character(final_broad_lineage))
      )
    )
  
  p3d <- ggplot(
    comp_plot,
    aes(
      x = Percent,
      y = final_broad_lineage,
      fill = final_broad_lineage
    )
  ) +
    geom_col(width = 0.72) +
    geom_text(
      aes(
        label = paste0(
          scales::comma(Cells),
          "  (",
          sprintf("%.1f", Percent),
          "%)"
        )
      ),
      hjust = -0.08,
      size = 3.1
    ) +
    scale_fill_manual(
      values = lineage_palette
    ) +
    expand_limits(
      x = max(comp_plot$Percent) * 1.34
    ) +
    labs(
      title = "Marker-score lineage composition",
      subtitle = "Cell counts and percentages",
      x = "Cells (%)",
      y = NULL
    ) +
    guides(fill = "none") +
    publication_theme()
  
  # --------------------------------------------------------------------------
  # Assemble figure
  # --------------------------------------------------------------------------
  top_row <- p3a + p3b +
    patchwork::plot_layout(widths = c(1, 1.08))
  
  bottom_row <- p3c + p3d +
    patchwork::plot_layout(widths = c(1.55, 1))
  
  fig3 <- top_row / bottom_row +
    patchwork::plot_annotation(
      title = "PBMC68K external validation: biological sanity checks",
      subtitle = "Cluster structure, canonical PBMC markers, broad marker-score lineages, and composition",
      tag_levels = "A",
      theme = theme(
        plot.title = element_text(
          face = "bold",
          size = 17
        ),
        plot.subtitle = element_text(
          size = 11,
          colour = "grey30"
        )
      )
    )
  
  save_plot(
    fig3,
    "Figure_3_PBMC68K_biological_overview_FINAL",
    16,
    12
  )
})

# ----------------------------------------------------------------------------
# 11. FIGURE 4 - BIOLOGICAL EVIDENCE HEATMAPS
# ----------------------------------------------------------------------------
run_stage("Generate Figure 4 - biological evidence heatmaps", {
  score_df_plot <- score_df
  score_df_plot$Marker_signature <- factor(
    score_df_plot$Marker_signature,
    levels = rev(names(marker_sets))
  )

  p4a <- ggplot(score_df_plot,
                aes(x = Cluster, y = Marker_signature, fill = Score)) +
    geom_tile(colour = "white", linewidth = 0.35) +
    geom_text(
      aes(label = sprintf("%.1f", Score)),
      size = 2.3,
      colour = ifelse(abs(score_df_plot$Score) > 1.2, "white", "black")
    ) +
    scale_fill_gradient2(
      low = "#3B4CC0", mid = "white", high = "#B40426", midpoint = 0,
      name = "Marker\nscore"
    ) +
    labs(
      title = "Canonical lineage-signature scores",
      subtitle = "Gene-wise standardized cluster-average expression",
      x = "Cluster", y = "Marker signature"
    ) +
    publication_theme() +
    theme(axis.text.x = element_text(face = "bold"))

  p4b <- ggplot(marker_info$heat_df,
                aes(x = Cluster, y = Gene, fill = Z_score)) +
    geom_tile(colour = "white", linewidth = 0.15) +
    scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
      limits = c(-2.5, 2.5), oob = scales::squish,
      name = "Expression\nZ-score"
    ) +
    labs(
      title = "Top informative markers across clusters",
      subtitle = "Up to three informative markers selected per cluster; RNA average expression standardized by gene",
      x = "Cluster", y = "Marker gene"
    ) +
    publication_theme(base_size = 10) +
    theme(
      axis.text.y = element_text(size = 6.8),
      axis.text.x = element_text(face = "bold")
    )

  fig4 <- p4a / p4b +
    plot_layout(heights = c(0.75, 1.6)) +
    plot_annotation(
      title = "PBMC68K external validation: traceable biological annotation evidence",
      subtitle = "Marker-score assignments are supported by canonical signatures and cluster-level marker expression",
      tag_levels = "A",
      theme = theme(
        plot.title = element_text(face = "bold", size = 17),
        plot.subtitle = element_text(size = 11, colour = "grey30")
      )
    )

  save_plot(fig4, "Figure_4_PBMC68K_annotation_evidence_FINAL", 15, 14)
})

# ----------------------------------------------------------------------------
# 12. FIGURE 5 - REPRODUCIBILITY DASHBOARD
# ----------------------------------------------------------------------------
run_stage("Generate Figure 5 - reproducibility dashboard", {
  # Global signature reproducibility, not merely within each worker group.
  baseline_hash <- success$Top_marker_signature_hash[1]
  success <- success %>%
    mutate(
      Same_signature_as_baseline = Top_marker_signature_hash == baseline_hash,
      Repro_status = ifelse(Same_signature_as_baseline, "Identical", "Different"),
      Replicate_f = factor(Replicate, levels = 1:5)
    )

  global_unique_hashes <- n_distinct(success$Top_marker_signature_hash)
  identical_run_count <- sum(success$Same_signature_as_baseline, na.rm = TRUE)

  p5a <- ggplot(success,
                aes(x = Replicate_f, y = Workers_f, fill = Repro_status)) +
    geom_tile(colour = "white", linewidth = 1.2) +
    geom_text(
      aes(label = ifelse(Same_signature_as_baseline, "✓", "×")),
      size = 7, fontface = "bold", colour = "white"
    ) +
    scale_fill_manual(values = c("Identical" = "#2A9D8F", "Different" = "#D55E00")) +
    labs(
      title = "Top-marker signature reproducibility",
      subtitle = paste0(
        identical_run_count, "/", nrow(success),
        " runs match the baseline signature; global unique hashes = ", global_unique_hashes
      ),
      x = "Replicate", y = "Workers", fill = NULL
    ) +
    publication_theme() +
    theme(legend.position = "bottom")

  invariant_counts <- summary_perf %>%
    select(Workers_num, Workers_f, Median_marker_rows, Median_significant_rows) %>%
    pivot_longer(
      cols = c(Median_marker_rows, Median_significant_rows),
      names_to = "Metric", values_to = "Count"
    ) %>%
    mutate(
      Metric = recode(
        Metric,
        "Median_marker_rows" = "Positive marker rows",
        "Median_significant_rows" = "Adjusted p < 0.05 rows"
      )
    )

  p5b <- ggplot(invariant_counts,
                aes(x = Workers_f, y = Metric, fill = Metric)) +
    geom_tile(colour = "white", linewidth = 1.0) +
    geom_text(aes(label = scales::comma(round(Count))), size = 4.2, fontface = "bold") +
    scale_fill_manual(values = c(
      "Positive marker rows" = "#90CAF9",
      "Adjusted p < 0.05 rows" = "#FFCC80"
    )) +
    labs(
      title = "Invariant marker-output counts",
      subtitle = "Counts are identical across worker settings",
      x = "Workers", y = NULL
    ) +
    guides(fill = "none") +
    publication_theme()

  throughput_data <- summary_perf %>%
    mutate(Best = ifelse(Workers_num == best_worker, "Best", "Other"))
  p5c <- ggplot(throughput_data,
                aes(x = Workers_f, y = Cells_per_minute, fill = Best)) +
    geom_col(width = 0.68) +
    geom_text(
      aes(label = scales::comma(round(Cells_per_minute))),
      vjust = -0.45, size = 3.4, fontface = "bold"
    ) +
    scale_fill_manual(values = c("Best" = "#2A9D8F", "Other" = "#B8B8B8")) +
    expand_limits(y = max(throughput_data$Cells_per_minute) * 1.13) +
    labs(
      title = "Computational throughput",
      subtitle = "Cells processed per minute of marker detection",
      x = "Workers", y = "Cells per minute"
    ) +
    guides(fill = "none") +
    publication_theme()

  p5d <- ggplot(summary_perf,
                aes(x = Workers_f, y = CV_percent, fill = Workers_f)) +
    geom_col(width = 0.68) +
    geom_text(
      aes(label = paste0(sprintf("%.2f", CV_percent), "%")),
      vjust = -0.45, size = 3.4, fontface = "bold"
    ) +
    scale_fill_manual(values = worker_palette) +
    expand_limits(y = max(summary_perf$CV_percent) * 1.18) +
    labs(
      title = "Runtime variability across repeats",
      subtitle = "Coefficient of variation from five executions",
      x = "Workers", y = "Runtime CV (%)"
    ) +
    guides(fill = "none") +
    publication_theme()

  fig5 <- (p5a + p5b) / (p5c + p5d) +
    plot_annotation(
      title = "PBMC68K external validation: marker-output reproducibility and computational throughput",
      tag_levels = "A",
      theme = theme(plot.title = element_text(face = "bold", size = 17))
    )

  save_plot(fig5, "Figure_5_PBMC68K_reproducibility_dashboard_FINAL", 14, 10)

  data.table::fwrite(
    success %>% select(
      Workers_num, Replicate, Runtime_seconds, Runtime_minutes,
      Marker_rows, Significant_marker_rows_padj_lt_0_05,
      Top_marker_signature_hash, Same_signature_as_baseline
    ),
    file.path(DATA_DIR, "SourceData_25run_reproducibility_matrix.csv")
  )
})

# ----------------------------------------------------------------------------
# 13. FIGURE CAPTIONS
# ----------------------------------------------------------------------------
captions <- c(
  paste0(
    "Figure 1. PBMC68K external validation of runtime scaling under Windows multisession execution. ",
    "(A) FindAllMarkers() runtime distributions across five independent executions at 1, 2, 4, 6, and 8 workers. ",
    "(B) Median runtime with bootstrap 95% confidence intervals calculated from the repeated executions. ",
    "(C) Observed speedup relative to the one-worker baseline, with the dashed line indicating ideal linear scaling. ",
    "(D) Parallel efficiency, calculated as speedup divided by worker count. The 68,512-cell validation object ",
    "showed the fastest median runtime at six workers, while eight workers provided no additional improvement."
  ),
  paste0(
    "Figure 2. Diminishing returns and empirical worker selection in the PBMC68K validation. ",
    "(A) Percentage runtime reduction relative to the one-worker baseline. (B) Incremental time saved when moving ",
    "between successive worker settings; a negative value for the 6-to-8-worker transition indicates slight runtime ",
    "degradation. (C) Median runtime across tested configurations, highlighting the empirically fastest configuration. ",
    "(D) Parent-process peak RAM measured with peakRAM; these values do not represent aggregate memory consumption ",
    "across multisession worker processes."
  ),
  paste0(
    "Figure 3. Biological sanity checks for the PBMC68K external validation object. (A) UMAP representation of ",
    "Seurat clusters. (B) UMAP coloured by broad marker-score lineage assignments derived from canonical PBMC marker ",
    "signatures. (C) DotPlot of representative PBMC lineage markers across clusters. (D) Cell composition according ",
    "to the broad marker-score assignments. These analyses are intended as biological sanity checks of the validation ",
    "object rather than definitive reference-based cell-type annotation."
  ),
  paste0(
    "Figure 4. Traceable marker evidence supporting broad lineage interpretation of the PBMC68K validation object. ",
    "(A) Cluster-level canonical lineage-signature scores computed from gene-wise standardized average RNA expression. ",
    "(B) Heatmap of up to three informative positive markers per cluster, with cluster-average expression standardized ",
    "within each gene."
  ),
  paste0(
    "Figure 5. Marker-output reproducibility and computational throughput in the PBMC68K validation. ",
    "(A) Reproducibility matrix comparing each of the 25 successful executions with the baseline top-marker signature. ",
    "(B) Positive-marker and adjusted-p<0.05 marker-row counts across worker settings. (C) Computational throughput, ",
    "expressed as cells processed per minute of marker detection. (D) Runtime coefficient of variation across five ",
    "executions at each worker configuration."
  )
)
writeLines(captions, file.path(TEXT_DIR, "PBMC68K_FINAL_FIGURE_CAPTIONS.txt"))

# ----------------------------------------------------------------------------
# 14. MANUSCRIPT-READY METHODS + RESULTS + DISCUSSION/LIMITATION
# ----------------------------------------------------------------------------
global_unique_hashes <- n_distinct(success$Top_marker_signature_hash)
identical_outputs <- (
  length(unique(success$Marker_rows)) == 1 &&
    length(unique(success$Significant_marker_rows_padj_lt_0_05)) == 1 &&
    global_unique_hashes == 1
)

methods_text <- paste0(
  "External validation was performed using the PBMC68K validation object containing ",
  scales::comma(N_CELLS), " cells and ", scales::comma(N_GENES), " RNA features after quality-control filtering. ",
  "Marker detection was benchmarked using Seurat FindAllMarkers(object = object, assay = 'RNA', only.pos = TRUE, ",
  "test.use = 'wilcox', verbose = FALSE). One-worker execution used future::plan(sequential), whereas configurations ",
  "of 2, 4, 6, and 8 workers used future::plan(multisession). Each worker configuration was independently executed ",
  "five times. Runtime was measured immediately before FindAllMarkers() and ended after the complete marker table ",
  "returned to the main R session. Median runtime, bootstrap 95% confidence intervals, speedup, parallel efficiency, ",
  "runtime reduction, throughput, and runtime coefficient of variation were calculated from the repeated runs. ",
  "Differences among worker configurations were assessed using a Kruskal-Wallis test followed by pairwise Wilcoxon ",
  "rank-sum tests with Benjamini-Hochberg adjustment. Broad PBMC lineage assignments were generated only as a ",
  "biological sanity check using cluster-average expression of canonical marker signatures."
)

results_text <- paste0(
  "External validation on the ", scales::comma(N_CELLS), "-cell PBMC68K object confirmed substantial and reproducible ",
  "worker-dependent changes in marker-detection runtime. Median FindAllMarkers() runtime decreased from ",
  sprintf("%.2f", one_runtime), " min with one worker to ", sprintf("%.2f", best_runtime), " min with ",
  best_worker, " workers, corresponding to a ", sprintf("%.2f", best_speedup), "-fold speedup and a ",
  sprintf("%.1f", best_reduction), "% runtime reduction. Increasing the worker count from six to eight did not ",
  "provide further acceleration; the eight-worker median was ", sprintf("%.2f", eight_runtime), " min. The overall ",
  "worker effect was significant (Kruskal-Wallis H = ", sprintf("%.2f", unname(kw$statistic)), ", df = ",
  unname(kw$parameter), ", p = ", format(kw$p.value, scientific = TRUE, digits = 3), "). ",
  if (identical_outputs) {
    paste0(
      "Marker output remained identical across all 25 successful executions: each run produced ",
      scales::comma(unique(success$Marker_rows)), " positive marker rows and ",
      scales::comma(unique(success$Significant_marker_rows_padj_lt_0_05)),
      " rows with adjusted p < 0.05, with a single top-marker signature observed across all worker settings and repeats."
    )
  } else {
    "Marker-output summaries were compared across all successful executions; complete reproducibility metrics are provided in the accompanying source-data tables."
  }
)

limitation_text <- paste0(
  "The PBMC68K analysis provides an independent 68k-cell external validation rather than an atlas-scale benchmark. ",
  "Accordingly, the observed runtimes should not be interpreted as evidence that Seurat differential-expression ",
  "analysis is universally slow. Instead, they quantify the reproducible performance behaviour of Seurat v5 marker ",
  "detection under the evaluated Windows workstation, package versions, worker configurations, and analytical workflow. ",
  "The broad PBMC lineage labels shown for biological context are marker-score sanity checks and are not intended as ",
  "definitive reference-based cell-type annotations."
)

writeLines(methods_text, file.path(TEXT_DIR, "PBMC68K_METHODS_INSERT_FINAL.txt"))
writeLines(results_text, file.path(TEXT_DIR, "PBMC68K_RESULTS_INSERT_FINAL.txt"))
writeLines(limitation_text, file.path(TEXT_DIR, "PBMC68K_LIMITATION_INSERT_FINAL.txt"))

# ----------------------------------------------------------------------------
# 15. FINAL SUMMARY TABLE
# ----------------------------------------------------------------------------
final_table <- summary_perf %>%
  transmute(
    Dataset = DATASET_NAME,
    Cells = N_CELLS,
    Genes = N_GENES,
    Clusters = N_CLUSTERS,
    Workers = Workers_num,
    Repeats = N,
    Median_runtime_seconds = round(Median_runtime_seconds, 2),
    Median_runtime_minutes = round(Median_runtime_minutes, 2),
    Bootstrap_95CI_lower_min = round(CI_lower_minutes, 2),
    Bootstrap_95CI_upper_min = round(CI_upper_minutes, 2),
    IQR_runtime_minutes = round(IQR_runtime_minutes, 3),
    CV_percent = round(CV_percent, 3),
    Speedup_vs_1_worker = round(Speedup_vs_1_worker, 3),
    Parallel_efficiency_percent = round(Parallel_efficiency_percent, 2),
    Runtime_reduction_percent = round(Runtime_reduction_percent, 2),
    Cells_per_minute = round(Cells_per_minute, 2),
    Parent_peak_RAM_MiB = round(Median_parent_peak_RAM_MiB, 2),
    Positive_marker_rows = round(Median_marker_rows),
    Significant_marker_rows = round(Median_significant_rows)
  )

data.table::fwrite(final_table, file.path(TABLE_DIR, "PBMC68K_FINAL_VALIDATION_TABLE.csv"))

# ----------------------------------------------------------------------------
# 16. SESSION INFO + FINAL REPORT
# ----------------------------------------------------------------------------
sink(file.path(LOG_DIR, "sessionInfo_postprocessing.txt"))
print(sessionInfo())
sink()

script_end <- Sys.time()
total_minutes <- as.numeric(difftime(script_end, script_start, units = "mins"))

final_report <- c(
  "PBMC68K FINAL VALIDATION POST-PROCESSING REPORT",
  "===============================================",
  "",
  paste0("Dataset: ", DATASET_NAME),
  paste0("Cells: ", scales::comma(N_CELLS)),
  paste0("Genes: ", scales::comma(N_GENES)),
  paste0("Clusters: ", N_CLUSTERS),
  paste0("Successful benchmark executions read: ", nrow(success)),
  "",
  paste0("1-worker median runtime: ", sprintf("%.2f", one_runtime), " min"),
  paste0("Best tested configuration: ", best_worker, " workers"),
  paste0("Best median runtime: ", sprintf("%.2f", best_runtime), " min"),
  paste0("Best speedup: ", sprintf("%.2f", best_speedup), "x"),
  paste0("Best runtime reduction: ", sprintf("%.1f", best_reduction), "%"),
  paste0("8-worker median runtime: ", sprintf("%.2f", eight_runtime), " min"),
  paste0("Kruskal-Wallis p-value: ", format(kw$p.value, scientific = TRUE, digits = 4)),
  paste0("Global unique top-marker hashes: ", global_unique_hashes),
  paste0("All marker outputs identical across 25 runs: ", identical_outputs),
  "",
  "Final figures:",
  "  Figure_1_PBMC68K_main_computational_validation_FINAL",
  "  Figure_2_PBMC68K_diminishing_returns_FINAL",
  "  Figure_3_PBMC68K_biological_overview_FINAL",
  "  Figure_4_PBMC68K_annotation_evidence_FINAL",
  "  Figure_5_PBMC68K_reproducibility_dashboard_FINAL",
  "",
  paste0("Post-processing runtime: ", round(total_minutes, 2), " min"),
  paste0("Output directory: ", FINAL_DIR),
  "",
  "IMPORTANT INTERPRETATION NOTES:",
  "- This script did NOT rerun FindAllMarkers benchmarking.",
  "- Biological lineage labels are marker-score sanity checks, not definitive annotation.",
  "- Parent-process peak RAM is not aggregate memory across multisession workers."
)

writeLines(final_report, file.path(FINAL_DIR, "PBMC68K_FINAL_VALIDATION_REPORT.txt"))

message("\n============================================================")
message("PBMC68K FINAL PUBLICATION POST-PROCESSING COMPLETE")
message("NO BENCHMARK WAS RERUN.")
message("Figures:      ", FIG_DIR)
message("Tables:       ", TABLE_DIR)
message("Source data:  ", DATA_DIR)
message("Manuscript:   ", TEXT_DIR)
message("Logs:         ", LOG_DIR)
message("Total post-processing time: ", round(total_minutes, 2), " min")
message("============================================================\n")
