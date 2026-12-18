###############################################################
# REVISED SEURAT v5 BENCHMARK
# Statistics, manuscript figures, supplementary figures,
# exact source-data tables, captions, and results summaries
#
# Inputs:
#   Corrected 75-run benchmark:
#   SMALL + LARGE + corrected MERGED RNA assay
#
# Outputs:
#   - Main publication figures
#   - Supplementary figures
#   - Exact numerical CSV tables
#   - Statistical tests
#   - Figure source data
#   - Draft captions
#   - Draft Results text
#
# IMPORTANT:
# Current peakRAM results mainly represent the parent R process.
# They should not be described as total multisession system RAM.
###############################################################


###############################################################
# 1. PACKAGE MANAGEMENT
###############################################################

required_packages <- c(
  "ggplot2",
  "dplyr",
  "tidyr",
  "readr",
  "stringr",
  "purrr",
  "patchwork",
  "scales",
  "viridis",
  "rstatix",
  "broom",
  "Seurat",
  "lobstr"
)

install_if_missing <- function(package_name) {
  
  if (!requireNamespace(package_name, quietly = TRUE)) {
    
    install.packages(
      package_name,
      dependencies = TRUE
    )
  }
}

for (package_name in required_packages) {
  
  install_if_missing(
    package_name
  )
}

library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(purrr)
library(patchwork)
library(scales)
library(viridis)
library(rstatix)
library(broom)
library(Seurat)
library(lobstr)


###############################################################
# 2. PROJECT PATHS
###############################################################

project_dir <- "D:/scRNAseq"

input_dir <- file.path(
  project_dir,
  "revision_benchmark",
  "02_raw_results_REVISED"
)

statistics_dir <- file.path(
  project_dir,
  "revision_benchmark",
  "03_statistics_REVISED"
)

main_figures_dir <- file.path(
  project_dir,
  "revision_benchmark",
  "04_main_figures_REVISED"
)

supplementary_figures_dir <- file.path(
  project_dir,
  "revision_benchmark",
  "05_supplementary_figures_REVISED"
)

tables_dir <- file.path(
  project_dir,
  "revision_benchmark",
  "06_tables_REVISED"
)

manuscript_dir <- file.path(
  project_dir,
  "revision_benchmark",
  "08_manuscript_ready_REVISED"
)

source_data_dir <- file.path(
  project_dir,
  "revision_benchmark",
  "09_figure_source_data_REVISED"
)

logs_dir <- file.path(
  project_dir,
  "revision_benchmark",
  "07_logs"
)

output_directories <- c(
  statistics_dir,
  main_figures_dir,
  supplementary_figures_dir,
  tables_dir,
  manuscript_dir,
  source_data_dir,
  logs_dir
)

for (directory_path in output_directories) {
  
  dir.create(
    directory_path,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


###############################################################
# 3. INPUT FILES
###############################################################

runtime_file <- file.path(
  input_dir,
  "marker_runtime_final_REVISED.csv"
)

memory_file <- file.path(
  input_dir,
  "memory_final_REVISED.csv"
)

errors_file <- file.path(
  input_dir,
  "errors_final_REVISED.csv"
)

validation_file <- file.path(
  input_dir,
  "benchmark_validation_REVISED.csv"
)

required_input_files <- c(
  runtime_file,
  memory_file
)

missing_input_files <- required_input_files[
  !file.exists(required_input_files)
]

if (length(missing_input_files) > 0) {
  
  stop(
    paste(
      "Missing required files:\n",
      paste(
        missing_input_files,
        collapse = "\n"
      )
    )
  )
}


###############################################################
# 4. LOGGING
###############################################################

log_file <- file.path(
  logs_dir,
  "revised_statistics_figures.log"
)

write_log <- function(message) {
  
  timestamp <- format(
    Sys.time(),
    "%Y-%m-%d %H:%M:%S"
  )
  
  log_line <- paste0(
    "[",
    timestamp,
    "] ",
    message
  )
  
  cat(
    log_line,
    "\n"
  )
  
  cat(
    log_line,
    "\n",
    file = log_file,
    append = TRUE
  )
}

write_log(
  "Starting revised statistics and figure generation"
)


###############################################################
# 5. READ CORRECTED BENCHMARK RESULTS
###############################################################

runtime_data <- read.csv(
  runtime_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

memory_data <- read.csv(
  memory_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (file.exists(errors_file) &&
    file.info(errors_file)$size > 0) {
  
  errors_data <- tryCatch(
    read.csv(
      errors_file,
      stringsAsFactors = FALSE
    ),
    error = function(e) data.frame()
  )
  
} else {
  
  errors_data <- data.frame()
}


###############################################################
# 6. VALIDATE INPUT DATA
###############################################################

required_runtime_columns <- c(
  "Dataset",
  "Workers",
  "Replicate",
  "Runtime_seconds",
  "Peak_RAM_MB",
  "Markers_detected",
  "Status"
)

missing_runtime_columns <- setdiff(
  required_runtime_columns,
  colnames(runtime_data)
)

if (length(missing_runtime_columns) > 0) {
  
  stop(
    paste(
      "Runtime file is missing columns:",
      paste(
        missing_runtime_columns,
        collapse = ", "
      )
    )
  )
}

runtime_data <- runtime_data %>%
  
  mutate(
    Dataset = as.character(Dataset),
    Workers = as.numeric(Workers),
    Replicate = as.numeric(Replicate),
    Runtime_seconds = as.numeric(Runtime_seconds),
    Peak_RAM_MB = as.numeric(Peak_RAM_MB),
    Markers_detected = as.numeric(Markers_detected),
    Status = as.character(Status)
  ) %>%
  
  filter(
    Status == "SUCCESS"
  )

expected_dataset_order <- c(
  "SMALL",
  "LARGE",
  "MERGED"
)

runtime_data$Dataset <- factor(
  runtime_data$Dataset,
  levels = expected_dataset_order
)

runtime_data <- runtime_data %>%
  
  arrange(
    Dataset,
    Workers,
    Replicate
  )

if (nrow(runtime_data) != 75) {
  
  stop(
    paste(
      "Expected 75 successful benchmark runs; found",
      nrow(runtime_data)
    )
  )
}

write_log(
  "Validated 75 successful corrected benchmark runs"
)


###############################################################
# 7. DATASET CHARACTERISTICS
#
# Objects are loaded one at a time to avoid unnecessary
# simultaneous memory use.
###############################################################

object_paths <- c(
  SMALL = file.path(
    project_dir,
    "output",
    "seu_small_step3.rds"
  ),
  
  LARGE = file.path(
    project_dir,
    "output",
    "seu_large_step3.rds"
  ),
  
  MERGED = file.path(
    project_dir,
    "output",
    "integrated",
    "seu_merged_integrated_step3_RNA_joined.rds"
  )
)

extract_object_characteristics <- function(
    dataset_name,
    object_path
) {
  
  write_log(
    paste(
      "Loading object characteristics for",
      dataset_name
    )
  )
  
  object <- readRDS(
    object_path
  )
  
  default_assay <- DefaultAssay(
    object
  )
  
  characteristics <- data.frame(
    
    Dataset = dataset_name,
    
    Cells = ncol(
      object
    ),
    
    Features = nrow(
      object[[default_assay]]
    ),
    
    Clusters = length(
      levels(
        Idents(object)
      )
    ),
    
    Smallest_cluster = min(
      table(
        Idents(object)
      )
    ),
    
    Largest_cluster = max(
      table(
        Idents(object)
      )
    ),
    
    Median_cluster_size = median(
      as.numeric(
        table(
          Idents(object)
        )
      )
    ),
    
    Default_assay = default_assay,
    
    Available_assays = paste(
      Assays(object),
      collapse = ", "
    ),
    
    Object_size_MB = round(
      as.numeric(
        lobstr::obj_size(object)
      ) / 1024^2,
      2
    ),
    
    stringsAsFactors = FALSE
  )
  
  rm(object)
  gc()
  
  characteristics
}

dataset_characteristics <- map2_dfr(
  
  names(object_paths),
  
  object_paths,
  
  extract_object_characteristics
)

dataset_characteristics$Dataset <- factor(
  dataset_characteristics$Dataset,
  levels = expected_dataset_order
)

dataset_characteristics <- dataset_characteristics %>%
  
  arrange(
    Dataset
  ) %>%
  
  mutate(
    Dataset = as.character(Dataset)
  )

write.csv(
  dataset_characteristics,
  file.path(
    tables_dir,
    "Table_S1_dataset_characteristics_REVISED.csv"
  ),
  row.names = FALSE
)


###############################################################
# 8. BOOTSTRAP CONFIDENCE INTERVAL FUNCTION
###############################################################

bootstrap_median_ci <- function(
    values,
    bootstrap_repetitions = 2000,
    confidence_level = 0.95
) {
  
  values <- values[
    is.finite(values)
  ]
  
  if (length(values) < 2) {
    
    return(
      c(
        lower = NA_real_,
        upper = NA_real_
      )
    )
  }
  
  bootstrapped_medians <- replicate(
    
    bootstrap_repetitions,
    
    median(
      sample(
        values,
        size = length(values),
        replace = TRUE
      )
    )
  )
  
  alpha <- 1 - confidence_level
  
  quantile(
    bootstrapped_medians,
    probabilities = c(
      alpha / 2,
      1 - alpha / 2
    ),
    names = FALSE
  )
}

set.seed(123)


###############################################################
# 9. COMPLETE RUNTIME SUMMARY
###############################################################

runtime_summary_basic <- runtime_data %>%
  
  group_by(
    Dataset,
    Workers
  ) %>%
  
  summarise(
    
    N = n(),
    
    Mean_runtime_seconds = mean(
      Runtime_seconds
    ),
    
    Median_runtime_seconds = median(
      Runtime_seconds
    ),
    
    SD_runtime_seconds = sd(
      Runtime_seconds
    ),
    
    IQR_runtime_seconds = IQR(
      Runtime_seconds
    ),
    
    Minimum_runtime_seconds = min(
      Runtime_seconds
    ),
    
    Maximum_runtime_seconds = max(
      Runtime_seconds
    ),
    
    Range_runtime_seconds =
      max(Runtime_seconds) -
      min(Runtime_seconds),
    
    CV_percent =
      100 *
      sd(Runtime_seconds) /
      mean(Runtime_seconds),
    
    Mean_runtime_minutes =
      mean(Runtime_seconds) / 60,
    
    Median_runtime_minutes =
      median(Runtime_seconds) / 60,
    
    .groups = "drop"
  )

runtime_ci <- runtime_data %>%
  
  group_by(
    Dataset,
    Workers
  ) %>%
  
  summarise(
    
    CI_values = list(
      bootstrap_median_ci(
        Runtime_seconds
      )
    ),
    
    .groups = "drop"
  ) %>%
  
  mutate(
    
    Median_CI_lower_seconds = map_dbl(
      CI_values,
      1
    ),
    
    Median_CI_upper_seconds = map_dbl(
      CI_values,
      2
    )
  ) %>%
  
  select(
    -CI_values
  )

runtime_summary <- runtime_summary_basic %>%
  
  left_join(
    runtime_ci,
    by = c(
      "Dataset",
      "Workers"
    )
  )

serial_baseline <- runtime_summary %>%
  
  filter(
    Workers == 1
  ) %>%
  
  select(
    Dataset,
    Serial_median_seconds =
      Median_runtime_seconds
  )

runtime_summary <- runtime_summary %>%
  
  left_join(
    serial_baseline,
    by = "Dataset"
  ) %>%
  
  mutate(
    
    Speedup =
      Serial_median_seconds /
      Median_runtime_seconds,
    
    Parallel_efficiency_percent =
      100 *
      Speedup /
      Workers,
    
    Runtime_reduction_percent =
      100 *
      (
        Serial_median_seconds -
          Median_runtime_seconds
      ) /
      Serial_median_seconds
  ) %>%
  
  group_by(
    Dataset
  ) %>%
  
  arrange(
    Workers,
    .by_group = TRUE
  ) %>%
  
  mutate(
    
    Previous_worker =
      lag(Workers),
    
    Previous_median_seconds =
      lag(Median_runtime_seconds),
    
    Incremental_runtime_reduction_percent =
      100 *
      (
        Previous_median_seconds -
          Median_runtime_seconds
      ) /
      Previous_median_seconds,
    
    Incremental_speedup_gain =
      Speedup -
      lag(Speedup),
    
    Additional_workers =
      Workers -
      lag(Workers),
    
    Speedup_gain_per_added_worker =
      Incremental_speedup_gain /
      Additional_workers
  ) %>%
  
  ungroup()

write.csv(
  runtime_summary,
  file.path(
    statistics_dir,
    "runtime_summary_complete_REVISED.csv"
  ),
  row.names = FALSE
)

write.csv(
  runtime_summary,
  file.path(
    tables_dir,
    "Table_S3_runtime_summary_REVISED.csv"
  ),
  row.names = FALSE
)


###############################################################
# 10. MARKER REPRODUCIBILITY AND THROUGHPUT
###############################################################

marker_summary <- runtime_data %>%
  
  group_by(
    Dataset,
    Workers
  ) %>%
  
  summarise(
    
    Runs = n(),
    
    Unique_marker_counts =
      n_distinct(
        Markers_detected
      ),
    
    Marker_count =
      first(
        Markers_detected
      ),
    
    Median_runtime_seconds =
      median(
        Runtime_seconds
      ),
    
    Markers_per_second =
      Marker_count /
      Median_runtime_seconds,
    
    Markers_per_minute =
      60 *
      Marker_count /
      Median_runtime_seconds,
    
    .groups = "drop"
  )

write.csv(
  marker_summary,
  file.path(
    tables_dir,
    "Table_S7_marker_reproducibility_throughput_REVISED.csv"
  ),
  row.names = FALSE
)


###############################################################
# 11. OPTIMAL WORKER CONFIGURATION
###############################################################

optimal_workers <- runtime_summary %>%
  
  group_by(
    Dataset
  ) %>%
  
  slice_min(
    Median_runtime_seconds,
    n = 1,
    with_ties = FALSE
  ) %>%
  
  ungroup() %>%
  
  select(
    Dataset,
    Optimal_workers = Workers,
    Optimal_median_runtime_seconds =
      Median_runtime_seconds,
    Optimal_median_runtime_minutes =
      Median_runtime_minutes,
    Maximum_speedup = Speedup,
    Runtime_reduction_percent,
    Parallel_efficiency_percent
  )

write.csv(
  optimal_workers,
  file.path(
    tables_dir,
    "Table_S6_optimal_worker_configuration_REVISED.csv"
  ),
  row.names = FALSE
)


###############################################################
# 12. STATISTICAL TESTS
###############################################################

statistics_input <- runtime_data %>%
  
  mutate(
    Worker_factor = factor(
      Workers,
      levels = c(
        1,
        2,
        4,
        6,
        8
      )
    )
  )

kruskal_results <- statistics_input %>%
  
  group_by(
    Dataset
  ) %>%
  
  kruskal_test(
    Runtime_seconds ~ Worker_factor
  ) %>%
  
  ungroup()

pairwise_results <- statistics_input %>%
  
  group_by(
    Dataset
  ) %>%
  
  pairwise_wilcox_test(
    
    Runtime_seconds ~ Worker_factor,
    
    p.adjust.method = "BH",
    
    exact = FALSE
  ) %>%
  
  ungroup()

write.csv(
  kruskal_results,
  file.path(
    statistics_dir,
    "kruskal_wallis_worker_effect_REVISED.csv"
  ),
  row.names = FALSE
)

write.csv(
  pairwise_results,
  file.path(
    statistics_dir,
    "pairwise_wilcoxon_worker_comparisons_REVISED.csv"
  ),
  row.names = FALSE
)

write.csv(
  pairwise_results,
  file.path(
    tables_dir,
    "Table_S5_pairwise_worker_tests_REVISED.csv"
  ),
  row.names = FALSE
)


###############################################################
# 13. PARENT-PROCESS MEMORY SUMMARY
#
# Do not interpret as total memory across all multisession
# child processes.
###############################################################

parent_memory_summary <- runtime_data %>%
  
  group_by(
    Dataset,
    Workers
  ) %>%
  
  summarise(
    
    N = n(),
    
    Median_parent_peak_RAM_MB =
      median(
        Peak_RAM_MB,
        na.rm = TRUE
      ),
    
    Mean_parent_peak_RAM_MB =
      mean(
        Peak_RAM_MB,
        na.rm = TRUE
      ),
    
    SD_parent_peak_RAM_MB =
      sd(
        Peak_RAM_MB,
        na.rm = TRUE
      ),
    
    IQR_parent_peak_RAM_MB =
      IQR(
        Peak_RAM_MB,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )

write.csv(
  parent_memory_summary,
  file.path(
    tables_dir,
    "Table_S8_parent_process_memory_REVISED.csv"
  ),
  row.names = FALSE
)


###############################################################
# 14. SAVE RAW SOURCE DATA TABLES
###############################################################

write.csv(
  runtime_data,
  file.path(
    tables_dir,
    "Table_S2_raw_runtime_benchmark_REVISED.csv"
  ),
  row.names = FALSE
)

write.csv(
  runtime_summary %>%
    
    select(
      Dataset,
      Workers,
      Median_runtime_seconds,
      Speedup,
      Parallel_efficiency_percent,
      Runtime_reduction_percent,
      Incremental_runtime_reduction_percent
    ),
  
  file.path(
    tables_dir,
    "Table_S4_parallel_performance_REVISED.csv"
  ),
  
  row.names = FALSE
)


###############################################################
# 15. PUBLICATION THEME
###############################################################

publication_theme <- function(
    base_size = 12
) {
  
  theme_minimal(
    base_size = base_size
  ) +
    
    theme(
      
      plot.title = element_text(
        face = "bold",
        size = base_size + 2,
        hjust = 0
      ),
      
      plot.subtitle = element_text(
        size = base_size,
        margin = margin(
          b = 10
        )
      ),
      
      axis.title = element_text(
        face = "bold"
      ),
      
      axis.text = element_text(
        colour = "black"
      ),
      
      strip.text = element_text(
        face = "bold"
      ),
      
      strip.background = element_rect(
        fill = "grey95",
        colour = NA
      ),
      
      panel.grid.minor = element_blank(),
      
      legend.position = "bottom",
      
      legend.title = element_text(
        face = "bold"
      ),
      
      plot.margin = margin(
        10,
        15,
        10,
        10
      )
    )
}


###############################################################
# 16. FIGURE SAVING FUNCTION
###############################################################

save_publication_figure <- function(
    plot_object,
    filename,
    directory,
    width,
    height
) {
  
  png_file <- file.path(
    directory,
    paste0(
      filename,
      ".png"
    )
  )
  
  pdf_file <- file.path(
    directory,
    paste0(
      filename,
      ".pdf"
    )
  )
  
  tiff_file <- file.path(
    directory,
    paste0(
      filename,
      ".tiff"
    )
  )
  
  ggsave(
    png_file,
    plot_object,
    width = width,
    height = height,
    dpi = 600,
    bg = "white"
  )
  
  ggsave(
    pdf_file,
    plot_object,
    width = width,
    height = height,
    bg = "white"
  )
  
  ggsave(
    tiff_file,
    plot_object,
    width = width,
    height = height,
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )
}


###############################################################
# 17. FIGURE 1A: BENCHMARK WORKFLOW
###############################################################

workflow_nodes <- data.frame(
  
  Node = c(
    "Public PDAC\nscRNA-seq datasets",
    "QC and\npreprocessing",
    "RPCA integration\nand clustering",
    "RNA-based\nmarker detection",
    "Worker grid\n1, 2, 4, 6, 8",
    "Five independent\nreplicates",
    "Runtime, speedup,\nefficiency and stability"
  ),
  
  X = c(
    1,
    2.5,
    4,
    5.5,
    7,
    8.5,
    10
  ),
  
  Y = rep(
    1,
    7
  )
)

workflow_arrows <- data.frame(
  
  X_start = workflow_nodes$X[-7] + 0.45,
  
  X_end = workflow_nodes$X[-1] - 0.45,
  
  Y_start = rep(
    1,
    6
  ),
  
  Y_end = rep(
    1,
    6
  )
)

figure_1a <- ggplot() +
  
  geom_segment(
    
    data = workflow_arrows,
    
    aes(
      x = X_start,
      xend = X_end,
      y = Y_start,
      yend = Y_end
    ),
    
    arrow = grid::arrow(
      length = grid::unit(
        0.15,
        "inches"
      )
    ),
    
    linewidth = 0.7
  ) +
  
  geom_label(
    
    data = workflow_nodes,
    
    aes(
      x = X,
      y = Y,
      label = Node
    ),
    
    size = 3.2,
    
    label.size = 0.4,
    
    label.padding = grid::unit(
      0.25,
      "lines"
    )
  ) +
  
  annotate(
    "text",
    x = 0.6,
    y = 1.75,
    label = "A",
    fontface = "bold",
    size = 6
  ) +
  
  coord_cartesian(
    xlim = c(
      0.4,
      10.7
    ),
    ylim = c(
      0.4,
      1.8
    )
  ) +
  
  theme_void() +
  
  labs(
    title = "System-aware Seurat v5 benchmarking workflow"
  )


###############################################################
# 18. FIGURE 1B: CELL COUNTS
###############################################################

figure_1b <- dataset_characteristics %>%
  
  mutate(
    Dataset = factor(
      Dataset,
      levels = expected_dataset_order
    )
  ) %>%
  
  ggplot(
    aes(
      x = Dataset,
      y = Cells,
      fill = Dataset
    )
  ) +
  
  geom_col(
    width = 0.68,
    show.legend = FALSE
  ) +
  
  geom_text(
    aes(
      label = comma(Cells)
    ),
    vjust = -0.4,
    fontface = "bold"
  ) +
  
  scale_fill_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_y_continuous(
    labels = comma,
    expand = expansion(
      mult = c(
        0,
        0.15
      )
    )
  ) +
  
  labs(
    title = "B  Cell counts",
    x = NULL,
    y = "Cells"
  ) +
  
  publication_theme()


###############################################################
# 19. FIGURE 1C: CLUSTER COUNTS
###############################################################

figure_1c <- dataset_characteristics %>%
  
  mutate(
    Dataset = factor(
      Dataset,
      levels = expected_dataset_order
    )
  ) %>%
  
  ggplot(
    aes(
      x = Dataset,
      y = Clusters,
      fill = Dataset
    )
  ) +
  
  geom_col(
    width = 0.68,
    show.legend = FALSE
  ) +
  
  geom_text(
    aes(
      label = Clusters
    ),
    vjust = -0.4,
    fontface = "bold"
  ) +
  
  scale_fill_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_y_continuous(
    breaks = pretty_breaks(),
    expand = expansion(
      mult = c(
        0,
        0.15
      )
    )
  ) +
  
  labs(
    title = "C  Cluster counts",
    x = NULL,
    y = "Clusters"
  ) +
  
  publication_theme()


###############################################################
# 20. COMBINE FIGURE 1
###############################################################

figure_1 <- figure_1a /
  
  (
    figure_1b |
      figure_1c
  ) +
  
  plot_layout(
    heights = c(
      1,
      1.2
    )
  ) +
  
  plot_annotation(
    title = "Figure 1. Benchmark design and dataset overview"
  )

save_publication_figure(
  figure_1,
  "Fig1_benchmark_design_dataset_overview_REVISED",
  main_figures_dir,
  width = 14,
  height = 8
)


###############################################################
# 21. FIGURE 2A: RUNTIME DISTRIBUTIONS
###############################################################

figure_2a <- runtime_data %>%
  
  mutate(
    Workers = factor(
      Workers,
      levels = c(
        1,
        2,
        4,
        6,
        8
      )
    )
  ) %>%
  
  ggplot(
    aes(
      x = Workers,
      y = Runtime_seconds / 60,
      fill = Workers
    )
  ) +
  
  geom_boxplot(
    width = 0.65,
    outlier.shape = NA,
    alpha = 0.8
  ) +
  
  geom_jitter(
    width = 0.10,
    height = 0,
    size = 1.8,
    alpha = 0.8
  ) +
  
  facet_wrap(
    ~Dataset,
    scales = "free_y",
    nrow = 1
  ) +
  
  scale_fill_viridis_d(
    option = "C",
    end = 0.9
  ) +
  
  labs(
    title = "A  Replicate-level runtime distributions",
    subtitle = "Five independent runs per worker configuration",
    x = "Workers",
    y = "Runtime (minutes)"
  ) +
  
  publication_theme() +
  
  theme(
    legend.position = "none"
  )


###############################################################
# 22. FIGURE 2B: MEDIAN WITH BOOTSTRAP CI
###############################################################

figure_2b <- runtime_summary %>%
  
  ggplot(
    aes(
      x = Workers,
      y = Median_runtime_seconds / 60,
      colour = Dataset,
      group = Dataset
    )
  ) +
  
  geom_ribbon(
    aes(
      ymin = Median_CI_lower_seconds / 60,
      ymax = Median_CI_upper_seconds / 60,
      fill = Dataset
    ),
    alpha = 0.15,
    colour = NA
  ) +
  
  geom_line(
    linewidth = 1
  ) +
  
  geom_point(
    size = 3
  ) +
  
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_fill_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_x_continuous(
    breaks = c(
      1,
      2,
      4,
      6,
      8
    )
  ) +
  
  labs(
    title = "B  Median runtime and bootstrap confidence intervals",
    x = "Workers",
    y = "Median runtime (minutes)",
    colour = "Dataset",
    fill = "Dataset"
  ) +
  
  publication_theme()


###############################################################
# 23. COMBINE FIGURE 2
###############################################################

figure_2 <- figure_2a / figure_2b +
  
  plot_annotation(
    title = "Figure 2. Runtime scaling across datasets and worker configurations"
  )

save_publication_figure(
  figure_2,
  "Fig2_runtime_scaling_distributions_REVISED",
  main_figures_dir,
  width = 13,
  height = 10
)


###############################################################
# 24. FIGURE 3A: SPEEDUP
###############################################################

figure_3a <- runtime_summary %>%
  
  ggplot(
    aes(
      x = Workers,
      y = Speedup,
      colour = Dataset,
      group = Dataset
    )
  ) +
  
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    linewidth = 0.7
  ) +
  
  geom_line(
    linewidth = 1.1
  ) +
  
  geom_point(
    size = 3
  ) +
  
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_x_continuous(
    breaks = c(
      1,
      2,
      4,
      6,
      8
    )
  ) +
  
  labs(
    title = "A  Observed speedup",
    subtitle = "Dashed line represents ideal linear scaling",
    x = "Workers",
    y = "Speedup relative to one worker",
    colour = "Dataset"
  ) +
  
  publication_theme()


###############################################################
# 25. FIGURE 3B: PARALLEL EFFICIENCY
###############################################################

figure_3b <- runtime_summary %>%
  
  ggplot(
    aes(
      x = Workers,
      y = Parallel_efficiency_percent,
      colour = Dataset,
      group = Dataset
    )
  ) +
  
  geom_hline(
    yintercept = 100,
    linetype = "dashed",
    linewidth = 0.7
  ) +
  
  geom_line(
    linewidth = 1.1
  ) +
  
  geom_point(
    size = 3
  ) +
  
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_x_continuous(
    breaks = c(
      1,
      2,
      4,
      6,
      8
    )
  ) +
  
  scale_y_continuous(
    labels = label_percent(
      scale = 1
    )
  ) +
  
  labs(
    title = "B  Parallel efficiency",
    subtitle = "Efficiency declines when additional workers yield proportionally smaller gains",
    x = "Workers",
    y = "Parallel efficiency",
    colour = "Dataset"
  ) +
  
  publication_theme()


###############################################################
# 26. FIGURE 3C: RUNTIME REDUCTION
###############################################################

figure_3c <- runtime_summary %>%
  
  filter(
    Workers > 1
  ) %>%
  
  mutate(
    Workers = factor(
      Workers,
      levels = c(
        2,
        4,
        6,
        8
      )
    )
  ) %>%
  
  ggplot(
    aes(
      x = Workers,
      y = Runtime_reduction_percent,
      fill = Dataset
    )
  ) +
  
  geom_col(
    position = position_dodge(
      width = 0.8
    ),
    width = 0.7
  ) +
  
  scale_fill_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_y_continuous(
    labels = label_percent(
      scale = 1
    )
  ) +
  
  labs(
    title = "C  Runtime reduction relative to serial execution",
    x = "Workers",
    y = "Runtime reduction",
    fill = "Dataset"
  ) +
  
  publication_theme()


###############################################################
# 27. COMBINE FIGURE 3
###############################################################

figure_3 <- (
  
  figure_3a |
    figure_3b
  
) / figure_3c +
  
  plot_annotation(
    title = "Figure 3. Speedup, efficiency, and runtime reduction"
  )

save_publication_figure(
  figure_3,
  "Fig3_speedup_parallel_efficiency_REVISED",
  main_figures_dir,
  width = 13,
  height = 10
)


###############################################################
# 28. FIGURE 4A: INCREMENTAL BENEFIT
###############################################################

figure_4a <- runtime_summary %>%
  
  filter(
    Workers > 1
  ) %>%
  
  ggplot(
    aes(
      x = Workers,
      y = Incremental_runtime_reduction_percent,
      colour = Dataset,
      group = Dataset
    )
  ) +
  
  geom_line(
    linewidth = 1.1
  ) +
  
  geom_point(
    size = 3
  ) +
  
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_x_continuous(
    breaks = c(
      2,
      4,
      6,
      8
    )
  ) +
  
  scale_y_continuous(
    labels = label_percent(
      scale = 1
    )
  ) +
  
  labs(
    title = "A  Incremental runtime benefit",
    subtitle = "Improvement relative to the preceding worker configuration",
    x = "Workers",
    y = "Additional runtime reduction",
    colour = "Dataset"
  ) +
  
  publication_theme()


###############################################################
# 29. FIGURE 4B: SPEEDUP GAIN PER ADDED WORKER
###############################################################

figure_4b <- runtime_summary %>%
  
  filter(
    Workers > 1
  ) %>%
  
  ggplot(
    aes(
      x = Workers,
      y = Speedup_gain_per_added_worker,
      colour = Dataset,
      group = Dataset
    )
  ) +
  
  geom_line(
    linewidth = 1.1
  ) +
  
  geom_point(
    size = 3
  ) +
  
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_x_continuous(
    breaks = c(
      2,
      4,
      6,
      8
    )
  ) +
  
  labs(
    title = "B  Speedup gained per additional worker",
    x = "Workers",
    y = "Incremental speedup per added worker",
    colour = "Dataset"
  ) +
  
  publication_theme()


###############################################################
# 30. FIGURE 4C: OPTIMAL CONFIGURATION
###############################################################

figure_4c <- optimal_workers %>%
  
  mutate(
    Dataset = factor(
      Dataset,
      levels = expected_dataset_order
    )
  ) %>%
  
  ggplot(
    aes(
      x = Dataset,
      y = Optimal_workers,
      fill = Dataset
    )
  ) +
  
  geom_col(
    width = 0.65,
    show.legend = FALSE
  ) +
  
  geom_text(
    aes(
      label = paste0(
        Optimal_workers,
        " workers\n",
        round(
          Optimal_median_runtime_minutes,
          1
        ),
        " min"
      )
    ),
    vjust = -0.4,
    fontface = "bold"
  ) +
  
  scale_fill_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_y_continuous(
    breaks = c(
      1,
      2,
      4,
      6,
      8
    ),
    limits = c(
      0,
      9.5
    )
  ) +
  
  labs(
    title = "C  Empirically optimal worker count",
    x = NULL,
    y = "Workers"
  ) +
  
  publication_theme()


###############################################################
# 31. COMBINE FIGURE 4
###############################################################

figure_4 <- (
  
  figure_4a |
    figure_4b
  
) / figure_4c +
  
  plot_annotation(
    title = "Figure 4. Diminishing returns and empirical worker selection"
  )

save_publication_figure(
  figure_4,
  "Fig4_diminishing_returns_optimal_workers_REVISED",
  main_figures_dir,
  width = 13,
  height = 10
)


###############################################################
# 32. FIGURE 5A: DATASET COMPLEXITY VS SERIAL RUNTIME
###############################################################

serial_scaling_data <- runtime_summary %>%
  
  filter(
    Workers == 1
  ) %>%
  
  left_join(
    dataset_characteristics,
    by = "Dataset"
  )

figure_5a <- serial_scaling_data %>%
  
  ggplot(
    aes(
      x = Cells,
      y = Median_runtime_minutes,
      label = Dataset,
      size = Features
    )
  ) +
  
  geom_point(
    alpha = 0.85
  ) +
  
  geom_text(
    nudge_y = 4,
    fontface = "bold"
  ) +
  
  scale_x_continuous(
    labels = comma
  ) +
  
  scale_size_continuous(
    labels = comma,
    range = c(
      5,
      12
    )
  ) +
  
  labs(
    title = "A  Serial runtime versus cell number",
    subtitle = "Point size represents the number of RNA features",
    x = "Cells",
    y = "Median serial runtime (minutes)",
    size = "RNA features"
  ) +
  
  publication_theme()


###############################################################
# 33. FIGURE 5B: CLUSTER NUMBER VS SERIAL RUNTIME
###############################################################

figure_5b <- serial_scaling_data %>%
  
  ggplot(
    aes(
      x = Clusters,
      y = Median_runtime_minutes,
      label = Dataset,
      size = Cells
    )
  ) +
  
  geom_point(
    alpha = 0.85
  ) +
  
  geom_text(
    nudge_y = 4,
    fontface = "bold"
  ) +
  
  scale_size_continuous(
    labels = comma,
    range = c(
      5,
      12
    )
  ) +
  
  labs(
    title = "B  Serial runtime versus cluster number",
    subtitle = "Point size represents the number of cells",
    x = "Clusters",
    y = "Median serial runtime (minutes)",
    size = "Cells"
  ) +
  
  publication_theme()


###############################################################
# 34. FIGURE 5C: COMPUTATIONAL BURDEN INDEX
###############################################################

burden_data <- serial_scaling_data %>%
  
  mutate(
    
    Complexity_index =
      Cells *
      Features *
      Clusters,
    
    Complexity_index_scaled =
      Complexity_index /
      min(
        Complexity_index
      ),
    
    Serial_runtime_scaled =
      Median_runtime_seconds /
      min(
        Median_runtime_seconds
      )
  ) %>%
  
  select(
    Dataset,
    Complexity_index_scaled,
    Serial_runtime_scaled
  ) %>%
  
  pivot_longer(
    
    cols = c(
      Complexity_index_scaled,
      Serial_runtime_scaled
    ),
    
    names_to = "Metric",
    
    values_to = "Relative_value"
  ) %>%
  
  mutate(
    
    Metric = recode(
      
      Metric,
      
      Complexity_index_scaled =
        "Relative complexity index",
      
      Serial_runtime_scaled =
        "Relative serial runtime"
    )
  )

figure_5c <- burden_data %>%
  
  ggplot(
    aes(
      x = Dataset,
      y = Relative_value,
      fill = Metric
    )
  ) +
  
  geom_col(
    position = position_dodge(
      width = 0.8
    ),
    width = 0.7
  ) +
  
  scale_fill_viridis_d(
    option = "C",
    end = 0.9
  ) +
  
  labs(
    title = "C  Relative computational burden",
    subtitle = "Values normalized to the SMALL dataset",
    x = NULL,
    y = "Relative value",
    fill = NULL
  ) +
  
  publication_theme()


###############################################################
# 35. COMBINE FIGURE 5
###############################################################

figure_5 <- (
  
  figure_5a |
    figure_5b
  
) / figure_5c +
  
  plot_annotation(
    title = "Figure 5. Dataset complexity and computational scaling"
  )

save_publication_figure(
  figure_5,
  "Fig5_dataset_complexity_computational_scaling_REVISED",
  main_figures_dir,
  width = 13,
  height = 10
)


###############################################################
# 36. FIGURE 6A: MARKER COUNTS
###############################################################

marker_dataset_summary <- marker_summary %>%
  
  group_by(
    Dataset
  ) %>%
  
  summarise(
    
    Marker_count =
      first(
        Marker_count
      ),
    
    Unique_counts =
      max(
        Unique_marker_counts
      ),
    
    .groups = "drop"
  )

figure_6a <- marker_dataset_summary %>%
  
  mutate(
    Dataset = factor(
      Dataset,
      levels = expected_dataset_order
    )
  ) %>%
  
  ggplot(
    aes(
      x = Dataset,
      y = Marker_count,
      fill = Dataset
    )
  ) +
  
  geom_col(
    width = 0.68,
    show.legend = FALSE
  ) +
  
  geom_text(
    aes(
      label = comma(
        Marker_count
      )
    ),
    vjust = -0.4,
    fontface = "bold"
  ) +
  
  scale_fill_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_y_continuous(
    labels = comma,
    expand = expansion(
      mult = c(
        0,
        0.14
      )
    )
  ) +
  
  labs(
    title = "A  Detected positive markers",
    subtitle = "Marker counts were identical across all workers and replicates",
    x = NULL,
    y = "Markers detected"
  ) +
  
  publication_theme()


###############################################################
# 37. FIGURE 6B: MARKER THROUGHPUT
###############################################################

figure_6b <- marker_summary %>%
  
  ggplot(
    aes(
      x = Workers,
      y = Markers_per_second,
      colour = Dataset,
      group = Dataset
    )
  ) +
  
  geom_line(
    linewidth = 1.1
  ) +
  
  geom_point(
    size = 3
  ) +
  
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_x_continuous(
    breaks = c(
      1,
      2,
      4,
      6,
      8
    )
  ) +
  
  labs(
    title = "B  Marker-detection throughput",
    x = "Workers",
    y = "Markers detected per second",
    colour = "Dataset"
  ) +
  
  publication_theme()


###############################################################
# 38. FIGURE 6C: REPRODUCIBILITY CHECK
###############################################################

figure_6c <- runtime_data %>%
  
  mutate(
    Workers = factor(
      Workers,
      levels = c(
        1,
        2,
        4,
        6,
        8
      )
    )
  ) %>%
  
  ggplot(
    aes(
      x = Workers,
      y = Markers_detected,
      colour = Dataset,
      group = interaction(
        Dataset,
        Replicate
      )
    )
  ) +
  
  geom_line(
    alpha = 0.45,
    linewidth = 0.7
  ) +
  
  geom_point(
    size = 1.8
  ) +
  
  facet_wrap(
    ~Dataset,
    scales = "free_y"
  ) +
  
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_y_continuous(
    labels = comma
  ) +
  
  labs(
    title = "C  Marker-count reproducibility",
    subtitle = "All five replicates produced identical counts within each dataset",
    x = "Workers",
    y = "Markers detected"
  ) +
  
  publication_theme() +
  
  theme(
    legend.position = "none"
  )


###############################################################
# 39. COMBINE FIGURE 6
###############################################################

figure_6 <- (
  
  figure_6a |
    figure_6b
  
) / figure_6c +
  
  plot_annotation(
    title = "Figure 6. Marker output reproducibility and computational throughput"
  )

save_publication_figure(
  figure_6,
  "Fig6_marker_reproducibility_throughput_REVISED",
  main_figures_dir,
  width = 13,
  height = 10
)


###############################################################
# 40. SUPPLEMENTARY FIGURE S1:
# REPLICATE TRAJECTORIES
###############################################################

figure_s1 <- runtime_data %>%
  
  ggplot(
    aes(
      x = Replicate,
      y = Runtime_seconds / 60,
      colour = factor(
        Workers
      ),
      group = Workers
    )
  ) +
  
  geom_line(
    linewidth = 0.9
  ) +
  
  geom_point(
    size = 2
  ) +
  
  facet_wrap(
    ~Dataset,
    scales = "free_y",
    nrow = 1
  ) +
  
  scale_colour_viridis_d(
    option = "C",
    end = 0.9
  ) +
  
  scale_x_continuous(
    breaks = 1:5
  ) +
  
  labs(
    title = "Supplementary Figure S1. Runtime across individual replicates",
    x = "Replicate",
    y = "Runtime (minutes)",
    colour = "Workers"
  ) +
  
  publication_theme()

save_publication_figure(
  figure_s1,
  "FigS1_replicate_runtime_trajectories_REVISED",
  supplementary_figures_dir,
  width = 13,
  height = 5
)


###############################################################
# 41. SUPPLEMENTARY FIGURE S2:
# COEFFICIENT OF VARIATION
###############################################################

figure_s2 <- runtime_summary %>%
  
  ggplot(
    aes(
      x = Workers,
      y = CV_percent,
      colour = Dataset,
      group = Dataset
    )
  ) +
  
  geom_line(
    linewidth = 1.1
  ) +
  
  geom_point(
    size = 3
  ) +
  
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_x_continuous(
    breaks = c(
      1,
      2,
      4,
      6,
      8
    )
  ) +
  
  labs(
    title = "Supplementary Figure S2. Runtime variability across repeated executions",
    x = "Workers",
    y = "Coefficient of variation (%)",
    colour = "Dataset"
  ) +
  
  publication_theme()

save_publication_figure(
  figure_s2,
  "FigS2_runtime_coefficient_variation_REVISED",
  supplementary_figures_dir,
  width = 8,
  height = 6
)


###############################################################
# 42. SUPPLEMENTARY FIGURE S3:
# MEDIAN RUNTIME HEATMAP
###############################################################

figure_s3 <- runtime_summary %>%
  
  ggplot(
    aes(
      x = factor(
        Workers,
        levels = c(
          1,
          2,
          4,
          6,
          8
        )
      ),
      y = Dataset,
      fill = Median_runtime_minutes
    )
  ) +
  
  geom_tile(
    colour = "white",
    linewidth = 1
  ) +
  
  geom_text(
    aes(
      label = round(
        Median_runtime_minutes,
        1
      )
    ),
    fontface = "bold"
  ) +
  
  scale_fill_viridis_c(
    option = "C",
    direction = -1
  ) +
  
  labs(
    title = "Supplementary Figure S3. Median runtime heatmap",
    x = "Workers",
    y = NULL,
    fill = "Minutes"
  ) +
  
  publication_theme()

save_publication_figure(
  figure_s3,
  "FigS3_median_runtime_heatmap_REVISED",
  supplementary_figures_dir,
  width = 8,
  height = 5
)


###############################################################
# 43. SUPPLEMENTARY FIGURE S4:
# SPEEDUP HEATMAP
###############################################################

figure_s4 <- runtime_summary %>%
  
  ggplot(
    aes(
      x = factor(
        Workers,
        levels = c(
          1,
          2,
          4,
          6,
          8
        )
      ),
      y = Dataset,
      fill = Speedup
    )
  ) +
  
  geom_tile(
    colour = "white",
    linewidth = 1
  ) +
  
  geom_text(
    aes(
      label = paste0(
        round(
          Speedup,
          2
        ),
        "×"
      )
    ),
    fontface = "bold"
  ) +
  
  scale_fill_viridis_c(
    option = "D"
  ) +
  
  labs(
    title = "Supplementary Figure S4. Speedup heatmap",
    x = "Workers",
    y = NULL,
    fill = "Speedup"
  ) +
  
  publication_theme()

save_publication_figure(
  figure_s4,
  "FigS4_speedup_heatmap_REVISED",
  supplementary_figures_dir,
  width = 8,
  height = 5
)


###############################################################
# 44. SUPPLEMENTARY FIGURE S5:
# PARENT-PROCESS MEMORY
###############################################################

figure_s5 <- parent_memory_summary %>%
  
  ggplot(
    aes(
      x = Workers,
      y = Median_parent_peak_RAM_MB,
      colour = Dataset,
      group = Dataset
    )
  ) +
  
  geom_line(
    linewidth = 1.1
  ) +
  
  geom_point(
    size = 3
  ) +
  
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_x_continuous(
    breaks = c(
      1,
      2,
      4,
      6,
      8
    )
  ) +
  
  labs(
    title = "Supplementary Figure S5. Parent-process peak RAM",
    subtitle = paste(
      "Exploratory diagnostic only:",
      "does not sum memory across multisession child processes"
    ),
    x = "Workers",
    y = "Median parent-process peak RAM (MB)",
    colour = "Dataset"
  ) +
  
  publication_theme()

save_publication_figure(
  figure_s5,
  "FigS5_parent_process_peak_RAM_REVISED",
  supplementary_figures_dir,
  width = 8,
  height = 6
)


###############################################################
# 45. SUPPLEMENTARY FIGURE S6:
# RUNTIME RANGE
###############################################################

figure_s6 <- runtime_summary %>%
  
  ggplot(
    aes(
      x = Workers,
      y = Mean_runtime_seconds / 60,
      colour = Dataset,
      group = Dataset
    )
  ) +
  
  geom_errorbar(
    aes(
      ymin = Minimum_runtime_seconds / 60,
      ymax = Maximum_runtime_seconds / 60
    ),
    width = 0.15,
    linewidth = 0.8
  ) +
  
  geom_line(
    linewidth = 1
  ) +
  
  geom_point(
    size = 3
  ) +
  
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  
  scale_x_continuous(
    breaks = c(
      1,
      2,
      4,
      6,
      8
    )
  ) +
  
  labs(
    title = "Supplementary Figure S6. Mean runtime and observed range",
    x = "Workers",
    y = "Runtime (minutes)",
    colour = "Dataset"
  ) +
  
  publication_theme()

save_publication_figure(
  figure_s6,
  "FigS6_runtime_observed_range_REVISED",
  supplementary_figures_dir,
  width = 8,
  height = 6
)


###############################################################
# 46. SUPPLEMENTARY FIGURE S7:
# CLUSTER SIZE CHARACTERISTICS
###############################################################

cluster_size_long <- dataset_characteristics %>%
  
  select(
    Dataset,
    Smallest_cluster,
    Median_cluster_size,
    Largest_cluster
  ) %>%
  
  pivot_longer(
    
    cols = c(
      Smallest_cluster,
      Median_cluster_size,
      Largest_cluster
    ),
    
    names_to = "Cluster_metric",
    
    values_to = "Cells"
  ) %>%
  
  mutate(
    
    Cluster_metric = recode(
      
      Cluster_metric,
      
      Smallest_cluster =
        "Smallest cluster",
      
      Median_cluster_size =
        "Median cluster",
      
      Largest_cluster =
        "Largest cluster"
    )
  )

figure_s7 <- cluster_size_long %>%
  
  ggplot(
    aes(
      x = Dataset,
      y = Cells,
      fill = Cluster_metric
    )
  ) +
  
  geom_col(
    position = position_dodge(
      width = 0.8
    ),
    width = 0.7
  ) +
  
  scale_fill_viridis_d(
    option = "C",
    end = 0.9
  ) +
  
  scale_y_continuous(
    labels = comma
  ) +
  
  labs(
    title = "Supplementary Figure S7. Cluster-size characteristics",
    x = NULL,
    y = "Cells",
    fill = NULL
  ) +
  
  publication_theme()

save_publication_figure(
  figure_s7,
  "FigS7_cluster_size_characteristics_REVISED",
  supplementary_figures_dir,
  width = 8,
  height = 6
)


###############################################################
# 47. SAVE FIGURE SOURCE DATA
###############################################################

write.csv(
  runtime_data,
  file.path(
    source_data_dir,
    "SourceData_Fig2_runtime_distributions.csv"
  ),
  row.names = FALSE
)

write.csv(
  runtime_summary,
  file.path(
    source_data_dir,
    "SourceData_Fig2_Fig3_Fig4_runtime_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  dataset_characteristics,
  file.path(
    source_data_dir,
    "SourceData_Fig1_Fig5_dataset_characteristics.csv"
  ),
  row.names = FALSE
)

write.csv(
  marker_summary,
  file.path(
    source_data_dir,
    "SourceData_Fig6_marker_throughput.csv"
  ),
  row.names = FALSE
)

write.csv(
  parent_memory_summary,
  file.path(
    source_data_dir,
    "SourceData_FigS5_parent_process_memory.csv"
  ),
  row.names = FALSE
)


###############################################################
# 48. GENERATE EXACT RESULTS SUMMARY TABLE
###############################################################

results_summary_table <- runtime_summary %>%
  
  select(
    
    Dataset,
    
    Workers,
    
    N,
    
    Median_runtime_seconds,
    
    Median_runtime_minutes,
    
    Median_CI_lower_seconds,
    
    Median_CI_upper_seconds,
    
    IQR_runtime_seconds,
    
    CV_percent,
    
    Speedup,
    
    Parallel_efficiency_percent,
    
    Runtime_reduction_percent
  )

write.csv(
  results_summary_table,
  file.path(
    manuscript_dir,
    "Manuscript_runtime_results_exact_values_REVISED.csv"
  ),
  row.names = FALSE
)


###############################################################
# 49. AUTOMATIC FIGURE CAPTIONS
###############################################################

figure_captions <- c(
  
  paste0(
    "Figure 1. Benchmark design and dataset overview. ",
    "The workflow summarizes preprocessing, RPCA-based integration, ",
    "RNA-assay marker detection, worker-grid benchmarking, repeated ",
    "executions, and downstream performance assessment. Panels B and C ",
    "show cell and cluster counts for the SMALL, LARGE, and MERGED datasets."
  ),
  
  paste0(
    "Figure 2. Runtime scaling across datasets and worker configurations. ",
    "Panel A shows replicate-level runtime distributions for five independent ",
    "runs at each worker setting. Panel B shows median runtime with bootstrap ",
    "95% confidence intervals. Runtime decreased with increasing worker count, ",
    "although gains became progressively smaller at higher parallelism."
  ),
  
  paste0(
    "Figure 3. Speedup, parallel efficiency, and runtime reduction. ",
    "Speedup was calculated relative to median one-worker runtime. ",
    "The dashed line in Panel A represents ideal linear scaling. ",
    "Parallel efficiency declined as worker count increased, demonstrating ",
    "that observed acceleration did not scale proportionally with parallel resources."
  ),
  
  paste0(
    "Figure 4. Diminishing returns and empirical worker selection. ",
    "Panels A and B quantify incremental benefit from each increase in worker count. ",
    "Panel C identifies the empirically fastest worker configuration for each dataset. ",
    "These results support dataset-specific worker selection rather than assuming ",
    "that maximal parallelism is universally optimal."
  ),
  
  paste0(
    "Figure 5. Dataset complexity and computational scaling. ",
    "Serial marker-detection runtime increased with cell number, RNA feature count, ",
    "and cluster complexity. The normalized burden comparison illustrates the ",
    "relationship between dataset complexity and observed serial execution time."
  ),
  
  paste0(
    "Figure 6. Marker output reproducibility and computational throughput. ",
    "Marker counts remained identical across all worker configurations and ",
    "replicates within each dataset. Increasing worker count improved marker-detection ",
    "throughput without changing the number of detected markers."
  ),
  
  paste0(
    "Supplementary Figure S1. Runtime across individual replicates. ",
    "Each line represents one worker configuration across five repeated executions."
  ),
  
  paste0(
    "Supplementary Figure S2. Runtime variability across repeated executions. ",
    "The coefficient of variation quantifies reproducibility for each dataset-worker combination."
  ),
  
  paste0(
    "Supplementary Figure S3. Median runtime heatmap. ",
    "Values indicate median runtime in minutes."
  ),
  
  paste0(
    "Supplementary Figure S4. Speedup heatmap. ",
    "Values indicate speedup relative to median one-worker runtime."
  ),
  
  paste0(
    "Supplementary Figure S5. Parent-process peak RAM. ",
    "These exploratory measurements describe memory captured for the parent R process ",
    "and do not represent total memory across all multisession child processes."
  ),
  
  paste0(
    "Supplementary Figure S6. Mean runtime and observed range. ",
    "Error bars show the minimum and maximum runtime recorded across five replicates."
  ),
  
  paste0(
    "Supplementary Figure S7. Cluster-size characteristics. ",
    "Bars show the smallest, median, and largest cluster size in each dataset."
  )
)

writeLines(
  figure_captions,
  file.path(
    manuscript_dir,
    "Figure_captions_REVISED.txt"
  )
)


###############################################################
# 50. AUTOMATIC DRAFT RESULTS TEXT
###############################################################

get_value <- function(
    dataset_name,
    worker_number,
    column_name
) {
  
  runtime_summary %>%
    
    filter(
      Dataset == dataset_name,
      Workers == worker_number
    ) %>%
    
    pull(
      all_of(
        column_name
      )
    ) %>%
    
    first()
}

small_serial <- get_value(
  "SMALL",
  1,
  "Median_runtime_seconds"
)

small_eight <- get_value(
  "SMALL",
  8,
  "Median_runtime_seconds"
)

small_speedup <- get_value(
  "SMALL",
  8,
  "Speedup"
)

large_serial <- get_value(
  "LARGE",
  1,
  "Median_runtime_seconds"
)

large_eight <- get_value(
  "LARGE",
  8,
  "Median_runtime_seconds"
)

large_speedup <- get_value(
  "LARGE",
  8,
  "Speedup"
)

merged_serial <- get_value(
  "MERGED",
  1,
  "Median_runtime_seconds"
)

merged_eight <- get_value(
  "MERGED",
  8,
  "Median_runtime_seconds"
)

merged_speedup <- get_value(
  "MERGED",
  8,
  "Speedup"
)

draft_results_text <- paste0(
  
  "Repeated worker-grid benchmarking revealed substantial and reproducible ",
  
  "acceleration of RNA-based marker detection across all three datasets. ",
  
  "For the SMALL dataset, median runtime decreased from ",
  
  round(
    small_serial,
    2
  ),
  
  " s with one worker to ",
  
  round(
    small_eight,
    2
  ),
  
  " s with eight workers, corresponding to a ",
  
  round(
    small_speedup,
    2
  ),
  
  "-fold speedup. For the LARGE dataset, median runtime decreased from ",
  
  round(
    large_serial,
    2
  ),
  
  " s to ",
  
  round(
    large_eight,
    2
  ),
  
  " s, corresponding to a ",
  
  round(
    large_speedup,
    2
  ),
  
  "-fold speedup. The corrected RNA-based MERGED analysis required the ",
  
  "greatest serial runtime, with a median of ",
  
  round(
    merged_serial,
    2
  ),
  
  " s, but decreased to ",
  
  round(
    merged_eight,
    2
  ),
  
  " s with eight workers, yielding a ",
  
  round(
    merged_speedup,
    2
  ),
  
  "-fold speedup. Although runtime consistently decreased, parallel efficiency ",
  
  "declined as worker count increased, demonstrating diminishing returns at higher ",
  
  "levels of parallelism. Importantly, marker counts were identical across all ",
  
  "worker configurations and replicates within each dataset: 24,833 for SMALL, ",
  
  "76,924 for LARGE, and 90,396 for MERGED. These findings indicate that worker ",
  
  "configuration affected computational performance without altering marker output."
)

writeLines(
  draft_results_text,
  file.path(
    manuscript_dir,
    "Draft_results_runtime_scaling_REVISED.txt"
  )
)


###############################################################
# 51. METHODS INSERT FOR REVISED BENCHMARK
###############################################################

methods_text <- paste0(
  
  "Marker-detection performance was evaluated using Seurat's FindAllMarkers ",
  
  "function with the Wilcoxon rank-sum test and positive markers only. ",
  
  "For the integrated MERGED object, dimensionality reduction and clustering ",
  
  "were retained from the integrated representation, whereas differential ",
  
  "expression was performed on the joined RNA assay. Each dataset was evaluated ",
  
  "using 1, 2, 4, 6, and 8 workers under Windows multisession execution. ",
  
  "Each dataset-worker configuration was repeated five times. Runtime was summarized ",
  
  "using the median, interquartile range, coefficient of variation, observed range, ",
  
  "and bootstrap 95% confidence interval. Speedup was calculated relative to the ",
  
  "median one-worker runtime, and parallel efficiency was defined as speedup divided ",
  
  "by worker count. Marker counts were recorded for every execution to assess output reproducibility."
)

writeLines(
  methods_text,
  file.path(
    manuscript_dir,
    "Methods_insert_repeated_benchmark_REVISED.txt"
  )
)


###############################################################
# 52. LIMITATION NOTE FOR MEMORY MEASUREMENTS
###############################################################

memory_limitation_text <- paste0(
  
  "Peak memory values collected using peakRAM primarily reflected the parent R process ",
  
  "and did not reliably aggregate memory consumption across all multisession child ",
  
  "processes. These values are therefore presented only as exploratory supplementary ",
  
  "diagnostics and are not interpreted as total system-level memory consumption. ",
  
  "Future cross-platform validation should incorporate operating-system-level process ",
  
  "monitoring to quantify aggregate RAM, CPU utilization, disk activity, and serialization overhead."
)

writeLines(
  memory_limitation_text,
  file.path(
    manuscript_dir,
    "Memory_measurement_limitation_REVISED.txt"
  )
)


###############################################################
# 53. OUTPUT INVENTORY
###############################################################

all_generated_files <- list.files(
  
  file.path(
    project_dir,
    "revision_benchmark"
  ),
  
  recursive = TRUE,
  
  full.names = TRUE
)

output_inventory <- data.frame(
  
  File = basename(
    all_generated_files
  ),
  
  Full_path = all_generated_files,
  
  Extension = tools::file_ext(
    all_generated_files
  ),
  
  Size_KB = round(
    file.info(
      all_generated_files
    )$size / 1024,
    2
  ),
  
  stringsAsFactors = FALSE
)

write.csv(
  output_inventory,
  file.path(
    manuscript_dir,
    "Generated_output_inventory_REVISED.csv"
  ),
  row.names = FALSE
)


###############################################################
# 54. FINAL VALIDATION REPORT
###############################################################

final_validation <- data.frame(
  
  Item = c(
    "Successful benchmark runs",
    "Datasets",
    "Workers tested",
    "Replicates per configuration",
    "SMALL marker count",
    "LARGE marker count",
    "MERGED marker count",
    "Main figures",
    "Supplementary figures",
    "Kruskal-Wallis tests",
    "Pairwise worker tests"
  ),
  
  Result = c(
    
    nrow(
      runtime_data
    ),
    
    paste(
      levels(
        runtime_data$Dataset
      ),
      collapse = ", "
    ),
    
    paste(
      sort(
        unique(
          runtime_data$Workers
        )
      ),
      collapse = ", "
    ),
    
    5,
    
    marker_dataset_summary %>%
      filter(
        Dataset == "SMALL"
      ) %>%
      pull(
        Marker_count
      ),
    
    marker_dataset_summary %>%
      filter(
        Dataset == "LARGE"
      ) %>%
      pull(
        Marker_count
      ),
    
    marker_dataset_summary %>%
      filter(
        Dataset == "MERGED"
      ) %>%
      pull(
        Marker_count
      ),
    
    6,
    
    7,
    
    nrow(
      kruskal_results
    ),
    
    nrow(
      pairwise_results
    )
  ),
  
  stringsAsFactors = FALSE
)

write.csv(
  final_validation,
  file.path(
    manuscript_dir,
    "Final_analysis_validation_REVISED.csv"
  ),
  row.names = FALSE
)


###############################################################
# 55. SESSION INFORMATION
###############################################################

capture.output(
  sessionInfo(),
  file = file.path(
    manuscript_dir,
    "Session_information_statistics_figures_REVISED.txt"
  )
)


###############################################################
# 56. COMPLETION MESSAGE
###############################################################

write_log(
  "All revised tables, statistics, figures, captions, and manuscript text generated successfully"
)

cat("\n")
cat("====================================================\n")
cat("REVISED ANALYSIS COMPLETED SUCCESSFULLY\n")
cat("====================================================\n")

cat("\nMain figures:\n")
cat(main_figures_dir, "\n")

cat("\nSupplementary figures:\n")
cat(supplementary_figures_dir, "\n")

cat("\nStatistics:\n")
cat(statistics_dir, "\n")

cat("\nTables:\n")
cat(tables_dir, "\n")

cat("\nManuscript-ready files:\n")
cat(manuscript_dir, "\n")

cat("\nFigure source data:\n")
cat(source_data_dir, "\n")

cat("\nExpected output:\n")
cat("- 6 main figures in PNG, PDF, and TIFF\n")
cat("- 7 supplementary figures in PNG, PDF, and TIFF\n")
cat("- Exact numerical source-data CSV files\n")
cat("- Statistical test tables\n")
cat("- Figure captions\n")
cat("- Draft Results paragraph\n")
cat("- Revised Methods insert\n")
cat("- Memory-measurement limitation statement\n")
cat("====================================================\n")