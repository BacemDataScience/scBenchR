###############################################################
# FINAL REVISED FIGURE SCRIPT
# Seurat v5 Windows benchmark manuscript
#
# Final main-figure structure:
#   Figure 1: Benchmark design and dataset overview
#   Figure 2: Repeated runtime benchmarking
#   Figure 3: Speedup, efficiency, and runtime reduction
#   Figure 4: Diminishing returns and fastest tested configuration
#   Figure 5: Marker-output reproducibility and throughput
#
# The former dataset-complexity figure is moved to Supplementary
# Figure S8 and is presented as descriptive only.
#
# IMPORTANT:
# - "Markers" are reported as positive cluster-marker associations.
# - Eight workers are described as the fastest TESTED configuration,
#   not a universal optimum.
# - Parent-process peak RAM is not used in the main figures.
###############################################################


###############################################################
# 1. PACKAGES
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
  "viridis"
)

install_if_missing <- function(package_name) {
  if (!requireNamespace(package_name, quietly = TRUE)) {
    install.packages(package_name, dependencies = TRUE)
  }
}

invisible(lapply(required_packages, install_if_missing))

library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(purrr)
library(patchwork)
library(scales)
library(viridis)


###############################################################
# 2. PATHS
###############################################################

project_dir <- "D:/scRNAseq/revision_benchmark"

raw_dir <- file.path(
  project_dir,
  "02_raw_results_REVISED"
)

statistics_dir <- file.path(
  project_dir,
  "03_statistics_REVISED"
)

tables_dir <- file.path(
  project_dir,
  "06_tables_REVISED"
)

final_main_dir <- file.path(
  project_dir,
  "10_final_main_figures"
)

final_supp_dir <- file.path(
  project_dir,
  "11_final_supplementary_figures"
)

final_text_dir <- file.path(
  project_dir,
  "12_final_figure_captions"
)

dir.create(final_main_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(final_supp_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(final_text_dir, recursive = TRUE, showWarnings = FALSE)


###############################################################
# 3. INPUT FILES
###############################################################

runtime_file <- file.path(
  raw_dir,
  "marker_runtime_final_REVISED.csv"
)

runtime_summary_file <- file.path(
  statistics_dir,
  "runtime_summary_complete_REVISED.csv"
)

dataset_characteristics_file <- file.path(
  tables_dir,
  "Table_S1_dataset_characteristics_REVISED.csv"
)

marker_summary_file <- file.path(
  tables_dir,
  "Table_S7_marker_reproducibility_throughput_REVISED.csv"
)

required_files <- c(
  runtime_file,
  runtime_summary_file,
  dataset_characteristics_file,
  marker_summary_file
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    paste(
      "The following required input files are missing:",
      paste(missing_files, collapse = "\n"),
      sep = "\n"
    )
  )
}


###############################################################
# 4. READ AND VALIDATE DATA
###############################################################

runtime_data <- read_csv(
  runtime_file,
  show_col_types = FALSE
) %>%
  filter(Status == "SUCCESS") %>%
  mutate(
    Dataset = factor(
      Dataset,
      levels = c("SMALL", "LARGE", "MERGED")
    ),
    Workers = as.numeric(Workers),
    Replicate = as.numeric(Replicate),
    Runtime_seconds = as.numeric(Runtime_seconds),
    Markers_detected = as.numeric(Markers_detected)
  ) %>%
  arrange(Dataset, Workers, Replicate)

runtime_summary <- read_csv(
  runtime_summary_file,
  show_col_types = FALSE
) %>%
  mutate(
    Dataset = factor(
      Dataset,
      levels = c("SMALL", "LARGE", "MERGED")
    ),
    Workers = as.numeric(Workers)
  ) %>%
  arrange(Dataset, Workers)

dataset_characteristics <- read_csv(
  dataset_characteristics_file,
  show_col_types = FALSE
) %>%
  mutate(
    Dataset = factor(
      Dataset,
      levels = c("SMALL", "LARGE", "MERGED")
    )
  )

marker_summary <- read_csv(
  marker_summary_file,
  show_col_types = FALSE
) %>%
  mutate(
    Dataset = factor(
      Dataset,
      levels = c("SMALL", "LARGE", "MERGED")
    ),
    Workers = as.numeric(Workers)
  )

if (nrow(runtime_data) != 75) {
  stop(
    paste0(
      "Expected 75 successful benchmark runs, but found ",
      nrow(runtime_data),
      "."
    )
  )
}

configuration_counts <- runtime_data %>%
  count(Dataset, Workers, name = "Runs")

if (any(configuration_counts$Runs != 5)) {
  stop("Every dataset-worker configuration must contain exactly five runs.")
}


###############################################################
# 5. DERIVED TABLES
###############################################################

fastest_tested <- runtime_summary %>%
  group_by(Dataset) %>%
  slice_min(
    order_by = Median_runtime_seconds,
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup() %>%
  mutate(
    Fastest_label = paste0(
      Workers,
      " workers\n",
      round(Median_runtime_minutes, 1),
      " min\n",
      round(Speedup, 2),
      "\u00d7 speedup"
    )
  )

marker_dataset_summary <- marker_summary %>%
  group_by(Dataset) %>%
  summarise(
    Positive_cluster_marker_associations = first(Marker_count),
    Unique_counts_across_configurations = max(Unique_marker_counts),
    .groups = "drop"
  )


###############################################################
# 6. PUBLICATION THEME
###############################################################

publication_theme <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = base_size + 2,
        hjust = 0
      ),
      plot.subtitle = element_text(
        size = base_size,
        margin = margin(b = 8)
      ),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(colour = "black"),
      strip.text = element_text(face = "bold"),
      strip.background = element_rect(
        fill = "grey95",
        colour = "grey70"
      ),
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      plot.margin = margin(10, 15, 10, 10)
    )
}


###############################################################
# 7. FIGURE SAVING FUNCTION
###############################################################

save_publication_figure <- function(
    plot_object,
    filename,
    directory,
    width,
    height
) {
  ggsave(
    filename = file.path(directory, paste0(filename, ".png")),
    plot = plot_object,
    width = width,
    height = height,
    dpi = 600,
    bg = "white"
  )

  ggsave(
    filename = file.path(directory, paste0(filename, ".pdf")),
    plot = plot_object,
    width = width,
    height = height,
    device = cairo_pdf,
    bg = "white"
  )

  ggsave(
    filename = file.path(directory, paste0(filename, ".tiff")),
    plot = plot_object,
    width = width,
    height = height,
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )
}


###############################################################
# 8. FIGURE 1
# Benchmark design and dataset overview
###############################################################

workflow_nodes <- tibble(
  Node = c(
    "Public PDAC\nscRNA-seq datasets",
    "Quality control\nand preprocessing",
    "RPCA integration\nand clustering",
    "Joined RNA-assay\nmarker detection",
    "Worker grid\n1, 2, 4, 6, 8",
    "Five repeated\nexecutions",
    "Runtime, speedup,\nefficiency, stability"
  ),
  X = c(1, 2.55, 4.10, 5.65, 7.20, 8.75, 10.30),
  Y = 1
)

workflow_arrows <- tibble(
  X_start = workflow_nodes$X[-nrow(workflow_nodes)] + 0.52,
  X_end = workflow_nodes$X[-1] - 0.52,
  Y_start = 1,
  Y_end = 1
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
      length = grid::unit(0.12, "inches")
    ),
    linewidth = 0.65
  ) +
  geom_label(
    data = workflow_nodes,
    aes(x = X, y = Y, label = Node),
    size = 3.35,
    label.size = 0.4,
    label.padding = grid::unit(0.27, "lines")
  ) +
  annotate(
    "text",
    x = 0.38,
    y = 1.62,
    label = "A",
    fontface = "bold",
    size = 5.5
  ) +
  coord_cartesian(
    xlim = c(0.25, 11.0),
    ylim = c(0.45, 1.70),
    clip = "off"
  ) +
  theme_void()

figure_1b <- dataset_characteristics %>%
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
    aes(label = comma(Cells)),
    vjust = -0.45,
    fontface = "bold",
    size = 3.8
  ) +
  scale_fill_viridis_d(
    option = "D",
    end = 0.85
  ) +
  scale_y_continuous(
    labels = comma,
    expand = expansion(mult = c(0, 0.16))
  ) +
  labs(
    title = "B  Cell counts",
    x = NULL,
    y = "Cells"
  ) +
  publication_theme()

figure_1c <- dataset_characteristics %>%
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
    aes(label = Clusters),
    vjust = -0.45,
    fontface = "bold",
    size = 3.8
  ) +
  scale_fill_viridis_d(
    option = "D",
    end = 0.85
  ) +
  scale_y_continuous(
    breaks = pretty_breaks(),
    expand = expansion(mult = c(0, 0.16))
  ) +
  labs(
    title = "C  Cluster counts",
    x = NULL,
    y = "Clusters"
  ) +
  publication_theme()

figure_1 <- (
  figure_1a /
    (figure_1b | figure_1c)
) +
  plot_layout(heights = c(0.85, 1.15)) +
  plot_annotation(
    title = "Figure 1. Benchmark design and dataset overview"
  )

save_publication_figure(
  figure_1,
  "Fig1_benchmark_design_dataset_overview_FINAL",
  final_main_dir,
  width = 14,
  height = 8
)


###############################################################
# 9. FIGURE 2
# Repeated runtime benchmarking
###############################################################

figure_2a <- runtime_data %>%
  mutate(
    Workers = factor(
      Workers,
      levels = c(1, 2, 4, 6, 8)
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
    width = 0.64,
    outlier.shape = NA,
    alpha = 0.75
  ) +
  geom_jitter(
    width = 0.10,
    height = 0,
    size = 2,
    alpha = 0.85
  ) +
  facet_wrap(
    ~Dataset,
    scales = "free_y",
    nrow = 1
  ) +
  scale_fill_viridis_d(
    option = "C",
    end = 0.90
  ) +
  labs(
    title = "A  Replicate-level runtime distributions",
    subtitle = "Five repeated executions per dataset-worker configuration",
    x = "Workers",
    y = "Runtime (minutes)"
  ) +
  publication_theme() +
  theme(legend.position = "none")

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
    alpha = 0.14,
    colour = NA
  ) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 3) +
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  scale_fill_viridis_d(
    option = "D",
    end = 0.85
  ) +
  scale_x_continuous(
    breaks = c(1, 2, 4, 6, 8)
  ) +
  labs(
    title = "B  Median runtime with bootstrap 95% confidence intervals",
    x = "Workers",
    y = "Median runtime (minutes)",
    colour = "Dataset",
    fill = "Dataset"
  ) +
  publication_theme()

figure_2 <- (
  figure_2a /
    figure_2b
) +
  plot_annotation(
    title = "Figure 2. Repeated runtime benchmarking across worker configurations"
  )

save_publication_figure(
  figure_2,
  "Fig2_repeated_runtime_benchmarking_FINAL",
  final_main_dir,
  width = 13,
  height = 10
)


###############################################################
# 10. FIGURE 3
# Speedup, efficiency, and runtime reduction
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
  annotate(
    "text",
    x = 6.15,
    y = 6.75,
    label = "Ideal linear scaling",
    angle = 38,
    hjust = 0,
    size = 3.4
  ) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  scale_x_continuous(
    breaks = c(1, 2, 4, 6, 8),
    limits = c(1, 8.2)
  ) +
  scale_y_continuous(
    limits = c(0.8, 8.3),
    breaks = seq(1, 8, 1)
  ) +
  labs(
    title = "A  Observed speedup",
    x = "Workers",
    y = "Speedup relative to one worker",
    colour = "Dataset"
  ) +
  publication_theme()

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
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  scale_x_continuous(
    breaks = c(1, 2, 4, 6, 8)
  ) +
  scale_y_continuous(
    labels = label_percent(scale = 1)
  ) +
  labs(
    title = "B  Parallel efficiency",
    subtitle = "Values slightly above 100% reflect observed timing variation",
    x = "Workers",
    y = "Parallel efficiency",
    colour = "Dataset"
  ) +
  publication_theme()

figure_3c <- runtime_summary %>%
  filter(Workers > 1) %>%
  mutate(
    Workers = factor(
      Workers,
      levels = c(2, 4, 6, 8)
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
    position = position_dodge(width = 0.80),
    width = 0.70
  ) +
  scale_fill_viridis_d(
    option = "D",
    end = 0.85
  ) +
  scale_y_continuous(
    labels = label_percent(scale = 1),
    limits = c(0, 90)
  ) +
  labs(
    title = "C  Runtime reduction relative to one worker",
    x = "Workers",
    y = "Runtime reduction",
    fill = "Dataset"
  ) +
  publication_theme()

figure_3 <- (
  (figure_3a | figure_3b) /
    figure_3c
) +
  plot_annotation(
    title = "Figure 3. Speedup, parallel efficiency, and runtime reduction"
  )

save_publication_figure(
  figure_3,
  "Fig3_speedup_efficiency_runtime_reduction_FINAL",
  final_main_dir,
  width = 13,
  height = 10
)


###############################################################
# 11. FIGURE 4
# Diminishing returns and fastest tested configuration
###############################################################

figure_4a <- runtime_summary %>%
  filter(Workers > 1) %>%
  ggplot(
    aes(
      x = Workers,
      y = Incremental_runtime_reduction_percent,
      colour = Dataset,
      group = Dataset
    )
  ) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  scale_x_continuous(
    breaks = c(2, 4, 6, 8)
  ) +
  scale_y_continuous(
    labels = label_percent(scale = 1)
  ) +
  labs(
    title = "A  Incremental runtime reduction",
    subtitle = "Improvement relative to the preceding tested worker setting",
    x = "Workers",
    y = "Additional runtime reduction",
    colour = "Dataset"
  ) +
  publication_theme()

figure_4b <- runtime_summary %>%
  filter(Workers > 1) %>%
  ggplot(
    aes(
      x = Workers,
      y = Speedup_gain_per_added_worker,
      colour = Dataset,
      group = Dataset
    )
  ) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  scale_x_continuous(
    breaks = c(2, 4, 6, 8)
  ) +
  labs(
    title = "B  Speedup gained per additional worker",
    x = "Workers",
    y = "Incremental speedup per added worker",
    colour = "Dataset"
  ) +
  publication_theme()

figure_4c <- fastest_tested %>%
  ggplot(
    aes(
      x = Dataset,
      y = Median_runtime_minutes,
      fill = Dataset
    )
  ) +
  geom_col(
    width = 0.67,
    show.legend = FALSE
  ) +
  geom_text(
    aes(label = Fastest_label),
    vjust = -0.30,
    fontface = "bold",
    lineheight = 0.95,
    size = 3.6
  ) +
  scale_fill_viridis_d(
    option = "D",
    end = 0.85
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.30))
  ) +
  labs(
    title = "C  Fastest tested configuration",
    subtitle = "Eight workers produced the lowest median runtime within the evaluated grid",
    x = NULL,
    y = "Median runtime (minutes)"
  ) +
  publication_theme()

figure_4 <- (
  (figure_4a | figure_4b) /
    figure_4c
) +
  plot_annotation(
    title = "Figure 4. Diminishing returns and empirical worker selection"
  )

save_publication_figure(
  figure_4,
  "Fig4_diminishing_returns_fastest_tested_FINAL",
  final_main_dir,
  width = 13,
  height = 10
)


###############################################################
# 12. FIGURE 5
# Marker-output reproducibility and throughput
###############################################################

figure_5a <- marker_dataset_summary %>%
  ggplot(
    aes(
      x = Dataset,
      y = Positive_cluster_marker_associations,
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
        Positive_cluster_marker_associations
      )
    ),
    vjust = -0.42,
    fontface = "bold",
    size = 3.8
  ) +
  scale_fill_viridis_d(
    option = "D",
    end = 0.85
  ) +
  scale_y_continuous(
    labels = comma,
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "A  Positive cluster-marker associations",
    subtitle = "Counts were identical across workers and repeated executions",
    x = NULL,
    y = "Cluster-marker associations"
  ) +
  publication_theme()

figure_5b <- marker_summary %>%
  ggplot(
    aes(
      x = Workers,
      y = Markers_per_second,
      colour = Dataset,
      group = Dataset
    )
  ) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  scale_x_continuous(
    breaks = c(1, 2, 4, 6, 8)
  ) +
  labs(
    title = "B  Computational throughput",
    subtitle = "Throughput is a performance metric, not a biological quality metric",
    x = "Workers",
    y = "Cluster-marker associations per second",
    colour = "Dataset"
  ) +
  publication_theme()

figure_5c <- runtime_data %>%
  mutate(
    Workers = factor(
      Workers,
      levels = c(1, 2, 4, 6, 8)
    )
  ) %>%
  ggplot(
    aes(
      x = Workers,
      y = Markers_detected,
      colour = Dataset,
      group = interaction(Dataset, Replicate)
    )
  ) +
  geom_line(
    alpha = 0.45,
    linewidth = 0.75
  ) +
  geom_point(size = 1.9) +
  facet_wrap(
    ~Dataset,
    scales = "free_y",
    nrow = 1
  ) +
  scale_colour_viridis_d(
    option = "D",
    end = 0.85
  ) +
  scale_y_continuous(labels = comma) +
  labs(
    title = "C  Output reproducibility across worker settings",
    subtitle = "All five executions produced identical counts within each dataset",
    x = "Workers",
    y = "Cluster-marker associations"
  ) +
  publication_theme() +
  theme(legend.position = "none")

figure_5 <- (
  (figure_5a | figure_5b) /
    figure_5c
) +
  plot_annotation(
    title = "Figure 5. Marker-output reproducibility and computational throughput"
  )

save_publication_figure(
  figure_5,
  "Fig5_marker_reproducibility_throughput_FINAL",
  final_main_dir,
  width = 13,
  height = 10
)


###############################################################
# 13. SUPPLEMENTARY FIGURE S8
# Descriptive dataset characteristics and serial burden
#
# This replaces the old main Figure 5.
# It avoids implying a formal correlation or scaling law from
# only three non-independent analysis objects.
###############################################################

serial_runtime <- runtime_summary %>%
  filter(Workers == 1) %>%
  select(
    Dataset,
    Median_serial_runtime_minutes = Median_runtime_minutes
  )

descriptive_data <- dataset_characteristics %>%
  left_join(
    serial_runtime,
    by = "Dataset"
  ) %>%
  select(
    Dataset,
    Cells,
    Features,
    Clusters,
    Median_serial_runtime_minutes
  ) %>%
  pivot_longer(
    cols = -Dataset,
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  group_by(Metric) %>%
  mutate(
    Relative_to_SMALL = Value / Value[Dataset == "SMALL"]
  ) %>%
  ungroup() %>%
  mutate(
    Metric = recode(
      Metric,
      Cells = "Cells",
      Features = "RNA features",
      Clusters = "Clusters",
      Median_serial_runtime_minutes = "Median one-worker runtime"
    )
  )

figure_s8 <- descriptive_data %>%
  ggplot(
    aes(
      x = Dataset,
      y = Relative_to_SMALL,
      fill = Dataset
    )
  ) +
  geom_col(
    width = 0.68,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~Metric,
    scales = "free_y",
    nrow = 1
  ) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  scale_fill_viridis_d(
    option = "D",
    end = 0.85
  ) +
  labs(
    title = "Supplementary Figure S8. Descriptive dataset characteristics and serial marker-detection burden",
    subtitle = paste(
      "Values are normalized to SMALL.",
      "The comparison is descriptive and is not interpreted as a formal scaling law."
    ),
    x = NULL,
    y = "Relative value"
  ) +
  publication_theme()

save_publication_figure(
  figure_s8,
  "FigS8_descriptive_dataset_characteristics_serial_burden_FINAL",
  final_supp_dir,
  width = 13,
  height = 5.5
)


###############################################################
# 14. FINAL CAPTIONS
###############################################################

captions <- c(
  paste0(
    "Figure 1. Benchmark design and dataset overview. ",
    "Panel A summarizes the analysis workflow, including quality control, ",
    "RPCA-based integration and clustering, joined RNA-assay marker detection, ",
    "evaluation of 1, 2, 4, 6, and 8 workers, and five repeated executions per ",
    "dataset-worker configuration. Panels B and C show the numbers of cells and ",
    "clusters in the SMALL, LARGE, and MERGED analysis objects."
  ),

  paste0(
    "Figure 2. Repeated runtime benchmarking across worker configurations. ",
    "Panel A shows the five observed runtimes for every dataset-worker configuration. ",
    "Panel B shows median runtime with bootstrap 95% confidence intervals. ",
    "Runtime decreased with increasing worker count in all three datasets, although ",
    "the incremental benefit became smaller at higher worker counts."
  ),

  paste0(
    "Figure 3. Speedup, parallel efficiency, and runtime reduction. ",
    "Speedup was calculated relative to the median one-worker runtime. ",
    "The dashed reference in Panel A represents ideal linear scaling. ",
    "Panel B shows parallel efficiency, defined as speedup divided by worker count; ",
    "values slightly above 100% at two workers are interpreted as observed timing ",
    "variation rather than evidence of a general superlinear-scaling mechanism. ",
    "Panel C shows the percentage reduction in runtime relative to one worker."
  ),

  paste0(
    "Figure 4. Diminishing returns and empirical worker selection. ",
    "Panel A shows the additional runtime reduction obtained relative to the preceding ",
    "tested worker configuration, and Panel B shows the speedup gained per additional ",
    "worker. Panel C reports the fastest configuration within the evaluated worker grid. ",
    "Eight workers produced the lowest median runtime for all three datasets, but the ",
    "incremental improvement decreased at higher worker counts."
  ),

  paste0(
    "Figure 5. Marker-output reproducibility and computational throughput. ",
    "Panel A shows the number of positive cluster-marker associations returned by ",
    "FindAllMarkers for each dataset. These counts were identical across all workers ",
    "and repeated executions within each dataset. Panel B shows computational throughput, ",
    "and Panel C confirms output-count reproducibility across the complete worker grid."
  ),

  paste0(
    "Supplementary Figure S8. Descriptive dataset characteristics and serial ",
    "marker-detection burden. Cell number, RNA feature number, cluster number, and ",
    "median one-worker runtime are normalized to the SMALL dataset. Because only three ",
    "non-independent analysis objects were evaluated, this comparison is descriptive ",
    "and is not interpreted as a formal computational-scaling relationship."
  )
)

writeLines(
  captions,
  file.path(
    final_text_dir,
    "Final_figure_captions.txt"
  )
)


###############################################################
# 15. FINAL FIGURE MANIFEST
###############################################################

manifest <- tibble(
  Manuscript_order = c(
    "Figure 1",
    "Figure 2",
    "Figure 3",
    "Figure 4",
    "Figure 5",
    "Supplementary Figure S8"
  ),
  File_stem = c(
    "Fig1_benchmark_design_dataset_overview_FINAL",
    "Fig2_repeated_runtime_benchmarking_FINAL",
    "Fig3_speedup_efficiency_runtime_reduction_FINAL",
    "Fig4_diminishing_returns_fastest_tested_FINAL",
    "Fig5_marker_reproducibility_throughput_FINAL",
    "FigS8_descriptive_dataset_characteristics_serial_burden_FINAL"
  ),
  Placement = c(
    rep("Main manuscript", 5),
    "Supplementary information"
  ),
  Main_message = c(
    "Benchmark workflow and dataset scale",
    "Five repeated executions demonstrate runtime distributions",
    "Parallel execution accelerates marker detection but scales sublinearly",
    "Additional workers provide diminishing incremental benefit",
    "Worker settings change runtime without changing output counts",
    "Dataset characteristics and runtime burden are descriptive only"
  )
)

write_csv(
  manifest,
  file.path(
    final_text_dir,
    "Final_figure_manifest.csv"
  )
)


###############################################################
# 16. COMPLETION MESSAGE
###############################################################

cat("\n")
cat("============================================================\n")
cat("FINAL FIGURES GENERATED SUCCESSFULLY\n")
cat("============================================================\n")
cat("Main figures:\n")
cat(final_main_dir, "\n\n")
cat("Supplementary figure:\n")
cat(final_supp_dir, "\n\n")
cat("Captions and manifest:\n")
cat(final_text_dir, "\n")
cat("============================================================\n")
