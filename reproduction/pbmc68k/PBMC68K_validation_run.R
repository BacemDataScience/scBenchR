# ================================================================
# PBMC68K LARGE VALIDATION BENCHMARK FOR SEURAT v5 MARKER DETECTION
# Dataset: 10x Genomics Fresh 68k PBMCs, Donor A
# Purpose: external larger validation for Seurat FindAllMarkers()
# Author: Bacem Saada
# ================================================================

options(stringsAsFactors = FALSE)
options(timeout = 7200)
options(future.globals.maxSize = 100 * 1024^3)

# ----------------------------
# 0. USER SETTINGS
# ----------------------------

ROOT_DIR <- "D:/scRNAseq/pbmc68k_validation"

DATA_DIR    <- file.path(ROOT_DIR, "01_data")
TABLE_DIR   <- file.path(ROOT_DIR, "02_tables")
BENCH_DIR   <- file.path(ROOT_DIR, "03_benchmark")
FIG_DIR     <- file.path(ROOT_DIR, "04_figures")
LOG_DIR     <- file.path(ROOT_DIR, "05_logs")
MARKER_DIR  <- file.path(ROOT_DIR, "06_marker_summaries")

dir.create(ROOT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(BENCH_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(MARKER_DIR, recursive = TRUE, showWarnings = FALSE)

DATASET_NAME <- "PBMC68K_10x_Fresh_Donor_A"

DOWNLOAD_URL <- "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/fresh_68k_pbmc_donor_a/fresh_68k_pbmc_donor_a_filtered_gene_bc_matrices.tar.gz"

TARBALL_FILE <- file.path(DATA_DIR, "fresh_68k_pbmc_donor_a_filtered_gene_bc_matrices.tar.gz")

N_REPEATS <- 5
REQUESTED_WORKERS <- c(1, 2, 4, 6, 8)

QC_MIN_FEATURES <- 200
QC_MAX_FEATURES <- 6000
QC_MAX_PERCENT_MT <- 10

N_VARIABLE_FEATURES <- 2000
N_PCS <- 30
CLUSTER_RESOLUTION <- 0.5

TOP_N_MARKERS_PER_CLUSTER <- 20

SAVE_FULL_MARKERS_FIRST_RUN <- TRUE

RAW_RUNTIME_FILE <- file.path(BENCH_DIR, "PBMC68K_raw_runtime_results.csv")
SUMMARY_FILE     <- file.path(BENCH_DIR, "PBMC68K_runtime_summary.csv")
QC_FILE          <- file.path(TABLE_DIR, "PBMC68K_dataset_QC_summary.csv")
OBJECT_FILE      <- file.path(TABLE_DIR, "PBMC68K_benchmark_object_summary.csv")
STAGE_TIME_FILE  <- file.path(LOG_DIR, "PBMC68K_stage_times.csv")

# ----------------------------
# 1. PACKAGE CHECK
# ----------------------------

AUTO_INSTALL_MISSING <- TRUE

cran_packages <- c(
  "Seurat",
  "SeuratObject",
  "future",
  "peakRAM",
  "data.table",
  "ggplot2",
  "digest"
)

install_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (AUTO_INSTALL_MISSING) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    } else {
      stop("Missing package: ", pkg)
    }
  }
}

for (pkg in cran_packages) {
  install_if_missing(pkg)
}

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(future)
  library(peakRAM)
  library(data.table)
  library(ggplot2)
  library(digest)
})

# Important for matching manuscript benchmark behavior
PRESTO_INSTALLED <- requireNamespace("presto", quietly = TRUE)

writeLines(
  c(
    paste0("presto installed: ", PRESTO_INSTALLED),
    paste0("R version: ", R.version.string),
    paste0("Seurat version: ", as.character(packageVersion("Seurat"))),
    paste0("SeuratObject version: ", as.character(packageVersion("SeuratObject"))),
    paste0("future version: ", as.character(packageVersion("future"))),
    paste0("peakRAM version: ", as.character(packageVersion("peakRAM"))),
    paste0("Run started: ", Sys.time())
  ),
  con = file.path(LOG_DIR, "PBMC68K_environment_check.txt")
)

if (PRESTO_INSTALLED) {
  stop(
    "The package 'presto' is installed. ",
    "For consistency with the manuscript benchmark, uninstall or detach presto before running this validation, ",
    "because Seurat may use presto for Wilcoxon marker testing when available."
  )
}

sink(file.path(LOG_DIR, "sessionInfo.txt"))
print(sessionInfo())
sink()

# ----------------------------
# 2. HELPER FUNCTIONS
# ----------------------------

append_table <- function(dt, file) {
  data.table::fwrite(
    dt,
    file = file,
    append = file.exists(file),
    col.names = !file.exists(file)
  )
}

stage_times <- data.table()

time_stage <- function(stage_name, expr) {
  start_time <- Sys.time()
  message("\n========== START: ", stage_name, " ==========")
  result <- eval.parent(substitute(expr))
  end_time <- Sys.time()
  
  one_stage <- data.table(
    Stage = stage_name,
    Start_time = as.character(start_time),
    End_time = as.character(end_time),
    Runtime_seconds = as.numeric(difftime(end_time, start_time, units = "secs")),
    Runtime_minutes = as.numeric(difftime(end_time, start_time, units = "mins"))
  )
  
  stage_times <<- rbind(stage_times, one_stage, fill = TRUE)
  data.table::fwrite(stage_times, STAGE_TIME_FILE)
  
  message("========== END: ", stage_name, " | ",
          round(one_stage$Runtime_minutes, 2), " min ==========\n")
  
  return(result)
}

find_10x_matrix_dir <- function(root_dir) {
  matrix_files <- list.files(
    root_dir,
    pattern = "matrix\\.mtx(\\.gz)?$",
    recursive = TRUE,
    full.names = TRUE
  )
  
  if (length(matrix_files) == 0) {
    stop("No matrix.mtx or matrix.mtx.gz file found after extraction.")
  }
  
  candidate_dirs <- unique(dirname(matrix_files))
  
  for (d in candidate_dirs) {
    has_barcodes <- any(file.exists(file.path(d, c("barcodes.tsv", "barcodes.tsv.gz"))))
    has_genes_or_features <- any(file.exists(file.path(d, c(
      "genes.tsv", "genes.tsv.gz",
      "features.tsv", "features.tsv.gz"
    ))))
    
    if (has_barcodes && has_genes_or_features) {
      return(d)
    }
  }
  
  stop("Could not identify a valid 10x matrix directory.")
}

safe_numeric_summary <- function(x) {
  c(
    min = min(x, na.rm = TRUE),
    median = median(x, na.rm = TRUE),
    mean = mean(x, na.rm = TRUE),
    max = max(x, na.rm = TRUE)
  )
}

# ----------------------------
# 3. DOWNLOAD DATA
# ----------------------------

time_stage("Download PBMC68K 10x matrix", {
  if (!file.exists(TARBALL_FILE)) {
    message("Downloading PBMC68K dataset from 10x Genomics...")
    download.file(
      url = DOWNLOAD_URL,
      destfile = TARBALL_FILE,
      mode = "wb",
      method = "auto",
      quiet = FALSE
    )
  } else {
    message("Tarball already exists. Skipping download.")
  }
  
  if (!file.exists(TARBALL_FILE) || file.info(TARBALL_FILE)$size <= 0) {
    stop("Download failed or file is empty: ", TARBALL_FILE)
  }
})

# ----------------------------
# 4. EXTRACT DATA
# ----------------------------

time_stage("Extract PBMC68K matrix", {
  extracted_marker <- file.path(DATA_DIR, "EXTRACTION_COMPLETE.txt")
  
  if (!file.exists(extracted_marker)) {
    message("Extracting tar.gz file...")
    utils::untar(TARBALL_FILE, exdir = DATA_DIR)
    writeLines(as.character(Sys.time()), extracted_marker)
  } else {
    message("Extraction marker found. Skipping extraction.")
  }
})

TENX_DIR <- find_10x_matrix_dir(DATA_DIR)

writeLines(
  c(
    paste0("10x matrix directory: ", TENX_DIR),
    paste0("Detected at: ", Sys.time())
  ),
  con = file.path(LOG_DIR, "PBMC68K_10x_matrix_directory.txt")
)

# ----------------------------
# 5. READ MATRIX AND CREATE SEURAT OBJECT
# ----------------------------

seu <- time_stage("Read 10x matrix and create Seurat object", {
  counts <- Seurat::Read10X(data.dir = TENX_DIR)
  
  if (is.list(counts)) {
    counts <- counts[[1]]
  }
  
  obj <- Seurat::CreateSeuratObject(
    counts = counts,
    project = DATASET_NAME,
    min.cells = 0,
    min.features = 0
  )
  
  rm(counts)
  invisible(gc())
  
  obj
})

# ----------------------------
# 6. QC SUMMARY BEFORE FILTERING
# ----------------------------

time_stage("Calculate QC metrics", {
  seu[["percent.mt"]] <- Seurat::PercentageFeatureSet(seu, pattern = "^MT-")
})

qc_before <- data.table(
  Dataset = DATASET_NAME,
  Stage = "Before_QC_filtering",
  Cells = ncol(seu),
  Genes = nrow(seu),
  Median_nCount_RNA = median(seu$nCount_RNA),
  Median_nFeature_RNA = median(seu$nFeature_RNA),
  Median_percent_mt = median(seu$percent.mt),
  Mean_nCount_RNA = mean(seu$nCount_RNA),
  Mean_nFeature_RNA = mean(seu$nFeature_RNA),
  Mean_percent_mt = mean(seu$percent.mt),
  QC_min_features = NA_real_,
  QC_max_features = NA_real_,
  QC_max_percent_mt = NA_real_
)

# ----------------------------
# 7. QC FILTERING
# ----------------------------

seu <- time_stage("QC filtering", {
  subset(
    seu,
    subset =
      nFeature_RNA >= QC_MIN_FEATURES &
      nFeature_RNA <= QC_MAX_FEATURES &
      percent.mt <= QC_MAX_PERCENT_MT
  )
})

qc_after <- data.table(
  Dataset = DATASET_NAME,
  Stage = "After_QC_filtering",
  Cells = ncol(seu),
  Genes = nrow(seu),
  Median_nCount_RNA = median(seu$nCount_RNA),
  Median_nFeature_RNA = median(seu$nFeature_RNA),
  Median_percent_mt = median(seu$percent.mt),
  Mean_nCount_RNA = mean(seu$nCount_RNA),
  Mean_nFeature_RNA = mean(seu$nFeature_RNA),
  Mean_percent_mt = mean(seu$percent.mt),
  QC_min_features = QC_MIN_FEATURES,
  QC_max_features = QC_MAX_FEATURES,
  QC_max_percent_mt = QC_MAX_PERCENT_MT
)

qc_summary <- rbind(qc_before, qc_after, fill = TRUE)
qc_summary[, Cell_retention_percent := round(100 * Cells / qc_before$Cells, 2)]
qc_summary[, Gene_retention_percent := round(100 * Genes / qc_before$Genes, 2)]

data.table::fwrite(qc_summary, QC_FILE)

# ----------------------------
# 8. SEURAT PREPROCESSING
# ----------------------------

seu <- time_stage("Seurat preprocessing", {
  Seurat::DefaultAssay(seu) <- "RNA"
  
  obj <- Seurat::NormalizeData(
    object = seu,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )
  
  obj <- Seurat::FindVariableFeatures(
    object = obj,
    selection.method = "vst",
    nfeatures = N_VARIABLE_FEATURES,
    verbose = FALSE
  )
  
  obj <- Seurat::ScaleData(
    object = obj,
    features = Seurat::VariableFeatures(obj),
    verbose = FALSE
  )
  
  obj <- Seurat::RunPCA(
    object = obj,
    features = Seurat::VariableFeatures(obj),
    npcs = N_PCS,
    verbose = FALSE
  )
  
  obj <- Seurat::FindNeighbors(
    object = obj,
    dims = 1:N_PCS,
    verbose = FALSE
  )
  
  obj <- Seurat::FindClusters(
    object = obj,
    resolution = CLUSTER_RESOLUTION,
    verbose = FALSE
  )
  
  Seurat::Idents(obj) <- "seurat_clusters"
  
  invisible(gc())
  
  obj
})

# Join RNA layers if applicable under Seurat v5
time_stage("Join RNA assay layers if needed", {
  join_attempt <- try({
    seu[["RNA"]] <- SeuratObject::JoinLayers(seu[["RNA"]])
  }, silent = TRUE)
  
  if (inherits(join_attempt, "try-error")) {
    message("JoinLayers was not required or not applicable for this object.")
  } else {
    message("RNA assay layers joined successfully.")
  }
})

cluster_table <- as.data.table(table(Seurat::Idents(seu)))
setnames(cluster_table, c("Cluster", "Cells"))

data.table::fwrite(
  cluster_table,
  file.path(TABLE_DIR, "PBMC68K_cluster_cell_counts.csv")
)

object_summary <- data.table(
  Dataset = DATASET_NAME,
  Object_type = "External_large_validation_object",
  Cells = ncol(seu),
  Genes = nrow(seu),
  Clusters = length(levels(Seurat::Idents(seu))),
  Default_assay = Seurat::DefaultAssay(seu),
  Variable_features = length(Seurat::VariableFeatures(seu)),
  PCA_dimensions = N_PCS,
  Cluster_resolution = CLUSTER_RESOLUTION,
  Object_size_GB_in_memory = round(as.numeric(object.size(seu)) / 1024^3, 3),
  Benchmark_stage = "FindAllMarkers_only",
  Notes = "Preprocessing excluded from marker-detection runtime benchmark"
)

data.table::fwrite(object_summary, OBJECT_FILE)

# ----------------------------
# 9. DETERMINE WORKER SET
# ----------------------------

available_cores <- future::availableCores()
WORKER_SET <- REQUESTED_WORKERS[REQUESTED_WORKERS <= available_cores]

if (length(WORKER_SET) == 0) {
  WORKER_SET <- 1
}

writeLines(
  c(
    paste0("Available cores detected by future: ", available_cores),
    paste0("Requested workers: ", paste(REQUESTED_WORKERS, collapse = ", ")),
    paste0("Workers used: ", paste(WORKER_SET, collapse = ", ")),
    paste0("Repeats per worker setting: ", N_REPEATS)
  ),
  con = file.path(LOG_DIR, "PBMC68K_worker_settings.txt")
)

# ----------------------------
# 10. BENCHMARK FUNCTION
# ----------------------------

run_marker_benchmark <- function(object, workers, replicate_id) {
  
  message("\n------------------------------------------------")
  message("Running FindAllMarkers benchmark")
  message("Dataset: ", DATASET_NAME)
  message("Workers: ", workers)
  message("Replicate: ", replicate_id)
  message("Time: ", Sys.time())
  message("------------------------------------------------\n")
  
  if (workers == 1) {
    future::plan(future::sequential)
    plan_used <- "sequential"
  } else {
    future::plan(future::multisession, workers = workers)
    plan_used <- "multisession"
  }
  
  invisible(gc())
  
  markers <- NULL
  
  start_time <- Sys.time()
  
  peak_result <- peakRAM::peakRAM({
    markers <- Seurat::FindAllMarkers(
      object = object,
      assay = "RNA",
      only.pos = TRUE,
      test.use = "wilcox",
      verbose = FALSE
    )
  })
  
  end_time <- Sys.time()
  
  runtime_seconds <- as.numeric(difftime(end_time, start_time, units = "secs"))
  runtime_minutes <- runtime_seconds / 60
  
  markers_dt <- as.data.table(markers)
  
  if (!"gene" %in% names(markers_dt)) {
    markers_dt[, gene := rownames(markers)]
  }
  
  lfc_col <- if ("avg_log2FC" %in% names(markers_dt)) {
    "avg_log2FC"
  } else if ("avg_logFC" %in% names(markers_dt)) {
    "avg_logFC"
  } else {
    NA_character_
  }
  
  if (!is.na(lfc_col)) {
    data.table::setorderv(
      markers_dt,
      cols = c("cluster", "p_val_adj", lfc_col),
      order = c(1, 1, -1)
    )
  } else {
    data.table::setorderv(
      markers_dt,
      cols = c("cluster", "p_val_adj"),
      order = c(1, 1)
    )
  }
  
  top_markers <- markers_dt[
    ,
    head(.SD, TOP_N_MARKERS_PER_CLUSTER),
    by = cluster
  ]
  
  top_marker_file <- file.path(
    MARKER_DIR,
    paste0(
      "PBMC68K_top",
      TOP_N_MARKERS_PER_CLUSTER,
      "_markers_workers",
      workers,
      "_rep",
      replicate_id,
      ".csv"
    )
  )
  
  data.table::fwrite(top_markers, top_marker_file)
  
  if (
    SAVE_FULL_MARKERS_FIRST_RUN &&
    workers == WORKER_SET[1] &&
    replicate_id == 1
  ) {
    full_marker_file <- file.path(
      MARKER_DIR,
      "PBMC68K_full_marker_table_first_run.csv.gz"
    )
    data.table::fwrite(markers_dt, full_marker_file)
  }
  
  signature_dt <- top_markers[
    ,
    .(
      Top_marker_signature = paste(gene, collapse = ";")
    ),
    by = cluster
  ]
  
  signature_string <- paste(
    signature_dt$cluster,
    signature_dt$Top_marker_signature,
    collapse = "|"
  )
  
  signature_hash <- digest::digest(signature_string, algo = "xxhash64")
  
  significant_count <- if ("p_val_adj" %in% names(markers_dt)) {
    sum(markers_dt$p_val_adj < 0.05, na.rm = TRUE)
  } else {
    NA_integer_
  }
  
  result <- data.table(
    Dataset = DATASET_NAME,
    Cells = ncol(object),
    Genes = nrow(object),
    Clusters = length(levels(Seurat::Idents(object))),
    Workers = workers,
    Replicate = replicate_id,
    Plan = plan_used,
    Status = "SUCCESS",
    Start_time = as.character(start_time),
    End_time = as.character(end_time),
    Runtime_seconds = runtime_seconds,
    Runtime_minutes = runtime_minutes,
    Peak_RAM_Used_MiB_parent_process = peak_result$Peak_RAM_Used_MiB[1],
    Total_RAM_Used_MiB_parent_process = peak_result$Total_RAM_Used_MiB[1],
    Marker_rows = nrow(markers_dt),
    Significant_marker_rows_padj_lt_0_05 = significant_count,
    Top_marker_signature_hash = signature_hash,
    Top_marker_file = top_marker_file,
    Full_marker_file_saved = (
      SAVE_FULL_MARKERS_FIRST_RUN &&
        workers == WORKER_SET[1] &&
        replicate_id == 1
    ),
    Error_message = NA_character_
  )
  
  rm(markers, markers_dt, top_markers, signature_dt)
  invisible(gc())
  
  future::plan(future::sequential)
  
  return(result)
}

# ----------------------------
# 11. RUN BENCHMARK
# ----------------------------

time_stage("FindAllMarkers benchmark", {
  
  for (workers in WORKER_SET) {
    for (replicate_id in seq_len(N_REPEATS)) {
      
      already_done <- FALSE
      
      if (file.exists(RAW_RUNTIME_FILE)) {
        previous_results <- data.table::fread(RAW_RUNTIME_FILE)
        already_done <- nrow(previous_results[
          Dataset == DATASET_NAME &
            Workers == workers &
            Replicate == replicate_id &
            Status == "SUCCESS"
        ]) > 0
      }
      
      if (already_done) {
        message(
          "Skipping existing successful run: workers = ",
          workers,
          ", replicate = ",
          replicate_id
        )
        next
      }
      
      one_result <- tryCatch(
        {
          run_marker_benchmark(
            object = seu,
            workers = workers,
            replicate_id = replicate_id
          )
        },
        error = function(e) {
          future::plan(future::sequential)
          invisible(gc())
          
          data.table(
            Dataset = DATASET_NAME,
            Cells = ncol(seu),
            Genes = nrow(seu),
            Clusters = length(levels(Seurat::Idents(seu))),
            Workers = workers,
            Replicate = replicate_id,
            Plan = ifelse(workers == 1, "sequential", "multisession"),
            Status = "ERROR",
            Start_time = as.character(Sys.time()),
            End_time = as.character(Sys.time()),
            Runtime_seconds = NA_real_,
            Runtime_minutes = NA_real_,
            Peak_RAM_Used_MiB_parent_process = NA_real_,
            Total_RAM_Used_MiB_parent_process = NA_real_,
            Marker_rows = NA_integer_,
            Significant_marker_rows_padj_lt_0_05 = NA_integer_,
            Top_marker_signature_hash = NA_character_,
            Top_marker_file = NA_character_,
            Full_marker_file_saved = FALSE,
            Error_message = conditionMessage(e)
          )
        }
      )
      
      append_table(one_result, RAW_RUNTIME_FILE)
      
      message("Run completed with status: ", one_result$Status)
      message("Runtime minutes: ", round(one_result$Runtime_minutes, 2))
      message("Peak RAM MiB parent process: ",
              round(one_result$Peak_RAM_Used_MiB_parent_process, 2))
    }
  }
})

# ----------------------------
# 12. SUMMARIZE RESULTS
# ----------------------------

time_stage("Summarize benchmark results", {
  
  raw_results <- data.table::fread(RAW_RUNTIME_FILE)
  success_results <- raw_results[Status == "SUCCESS"]
  
  if (nrow(success_results) == 0) {
    stop("No successful benchmark runs found.")
  }
  
  runtime_summary <- success_results[
    ,
    .(
      Successful_repeats = .N,
      Median_runtime_seconds = median(Runtime_seconds, na.rm = TRUE),
      Mean_runtime_seconds = mean(Runtime_seconds, na.rm = TRUE),
      SD_runtime_seconds = sd(Runtime_seconds, na.rm = TRUE),
      Min_runtime_seconds = min(Runtime_seconds, na.rm = TRUE),
      Max_runtime_seconds = max(Runtime_seconds, na.rm = TRUE),
      Median_runtime_minutes = median(Runtime_minutes, na.rm = TRUE),
      Mean_runtime_minutes = mean(Runtime_minutes, na.rm = TRUE),
      SD_runtime_minutes = sd(Runtime_minutes, na.rm = TRUE),
      Median_peak_RAM_MiB_parent_process = median(
        Peak_RAM_Used_MiB_parent_process,
        na.rm = TRUE
      ),
      Median_marker_rows = median(Marker_rows, na.rm = TRUE),
      Median_significant_marker_rows_padj_lt_0_05 = median(
        Significant_marker_rows_padj_lt_0_05,
        na.rm = TRUE
      ),
      Unique_top_marker_signature_hashes = uniqueN(Top_marker_signature_hash)
    ),
    by = .(Dataset, Cells, Genes, Clusters, Workers, Plan)
  ]
  
  baseline_runtime <- runtime_summary[
    Workers == 1,
    Median_runtime_seconds
  ][1]
  
  runtime_summary[
    ,
    Speedup_vs_1_worker := baseline_runtime / Median_runtime_seconds
  ]
  
  runtime_summary[
    ,
    Parallel_efficiency := Speedup_vs_1_worker / Workers
  ]
  
  data.table::setorder(runtime_summary, Workers)
  
  data.table::fwrite(runtime_summary, SUMMARY_FILE)
})

# ----------------------------
# 13. BASIC STATISTICAL TESTS
# ----------------------------

time_stage("Statistical testing", {
  
  raw_results <- data.table::fread(RAW_RUNTIME_FILE)
  success_results <- raw_results[Status == "SUCCESS"]
  
  stats_file <- file.path(TABLE_DIR, "PBMC68K_worker_runtime_statistics.csv")
  
  if (length(unique(success_results$Workers)) >= 2) {
    
    kw <- kruskal.test(
      Runtime_seconds ~ as.factor(Workers),
      data = success_results
    )
    
    kw_dt <- data.table(
      Test = "Kruskal-Wallis",
      Comparison = "All_worker_configurations",
      Statistic = unname(kw$statistic),
      DF = unname(kw$parameter),
      P_value = kw$p.value,
      P_adjusted_BH = NA_real_
    )
    
    pairwise_list <- list()
    worker_values <- sort(unique(success_results$Workers))
    
    counter <- 1
    for (i in seq_along(worker_values)) {
      for (j in seq_along(worker_values)) {
        if (j <= i) next
        
        w1 <- worker_values[i]
        w2 <- worker_values[j]
        
        x <- success_results[Workers == w1, Runtime_seconds]
        y <- success_results[Workers == w2, Runtime_seconds]
        
        wt <- wilcox.test(x, y, exact = FALSE)
        
        pairwise_list[[counter]] <- data.table(
          Test = "Wilcoxon_rank_sum",
          Comparison = paste0(w1, "_vs_", w2, "_workers"),
          Statistic = unname(wt$statistic),
          DF = NA_real_,
          P_value = wt$p.value,
          P_adjusted_BH = NA_real_
        )
        
        counter <- counter + 1
      }
    }
    
    pairwise_dt <- rbindlist(pairwise_list, fill = TRUE)
    pairwise_dt[, P_adjusted_BH := p.adjust(P_value, method = "BH")]
    
    stats_dt <- rbind(kw_dt, pairwise_dt, fill = TRUE)
    
  } else {
    
    stats_dt <- data.table(
      Test = "Not_performed",
      Comparison = "Only_one_worker_configuration_available",
      Statistic = NA_real_,
      DF = NA_real_,
      P_value = NA_real_,
      P_adjusted_BH = NA_real_
    )
  }
  
  data.table::fwrite(stats_dt, stats_file)
})

# ----------------------------
# 14. FIGURES
# ----------------------------

time_stage("Generate figures", {
  
  raw_results <- data.table::fread(RAW_RUNTIME_FILE)
  success_results <- raw_results[Status == "SUCCESS"]
  summary_results <- data.table::fread(SUMMARY_FILE)
  
  p1 <- ggplot(
    success_results,
    aes(
      x = as.factor(Workers),
      y = Runtime_minutes
    )
  ) +
    geom_boxplot(outlier.shape = NA) +
    geom_point(
      position = position_jitter(width = 0.08, height = 0),
      alpha = 0.7
    ) +
    labs(
      title = "PBMC68K validation: Seurat FindAllMarkers runtime",
      x = "Workers",
      y = "Runtime (minutes)"
    ) +
    theme_bw(base_size = 12)
  
  ggsave(
    filename = file.path(FIG_DIR, "PBMC68K_runtime_by_workers.pdf"),
    plot = p1,
    width = 7,
    height = 5
  )
  
  ggsave(
    filename = file.path(FIG_DIR, "PBMC68K_runtime_by_workers.png"),
    plot = p1,
    width = 7,
    height = 5,
    dpi = 300
  )
  
  p2 <- ggplot(
    summary_results,
    aes(
      x = as.factor(Workers),
      y = Speedup_vs_1_worker
    )
  ) +
    geom_col() +
    geom_hline(yintercept = 1, linetype = "dashed") +
    labs(
      title = "PBMC68K validation: speedup relative to one worker",
      x = "Workers",
      y = "Speedup vs one worker"
    ) +
    theme_bw(base_size = 12)
  
  ggsave(
    filename = file.path(FIG_DIR, "PBMC68K_speedup_by_workers.pdf"),
    plot = p2,
    width = 7,
    height = 5
  )
  
  ggsave(
    filename = file.path(FIG_DIR, "PBMC68K_speedup_by_workers.png"),
    plot = p2,
    width = 7,
    height = 5,
    dpi = 300
  )
  
  p3 <- ggplot(
    summary_results,
    aes(
      x = as.factor(Workers),
      y = Median_peak_RAM_MiB_parent_process
    )
  ) +
    geom_col() +
    labs(
      title = "PBMC68K validation: parent-process peak RAM",
      x = "Workers",
      y = "Median parent-process peak RAM used (MiB)"
    ) +
    theme_bw(base_size = 12)
  
  ggsave(
    filename = file.path(FIG_DIR, "PBMC68K_parent_peak_RAM_by_workers.pdf"),
    plot = p3,
    width = 7,
    height = 5
  )
  
  ggsave(
    filename = file.path(FIG_DIR, "PBMC68K_parent_peak_RAM_by_workers.png"),
    plot = p3,
    width = 7,
    height = 5,
    dpi = 300
  )
})

# ----------------------------
# 15. FINAL REPORT
# ----------------------------

time_stage("Write final report", {
  
  runtime_summary <- data.table::fread(SUMMARY_FILE)
  qc_summary <- data.table::fread(QC_FILE)
  object_summary <- data.table::fread(OBJECT_FILE)
  
  best_worker <- runtime_summary[
    which.min(Median_runtime_seconds)
  ]
  
  report_lines <- c(
    "PBMC68K LARGE VALIDATION BENCHMARK REPORT",
    "==========================================",
    "",
    paste0("Dataset: ", DATASET_NAME),
    paste0("10x matrix directory: ", TENX_DIR),
    paste0("Run completed: ", Sys.time()),
    "",
    "QC summary:",
    capture.output(print(qc_summary)),
    "",
    "Benchmark object summary:",
    capture.output(print(object_summary)),
    "",
    "Runtime summary:",
    capture.output(print(runtime_summary)),
    "",
    "Best worker configuration:",
    capture.output(print(best_worker)),
    "",
    "FindAllMarkers call used:",
    'Seurat::FindAllMarkers(object = object, assay = "RNA", only.pos = TRUE, test.use = "wilcox", verbose = FALSE)',
    "",
    "Important note:",
    "Runtime measurement starts immediately before FindAllMarkers() and ends after the full marker table returns to the main R session.",
    "Preprocessing, clustering, package loading, matrix download, and object construction are excluded from marker-detection runtime.",
    "Peak RAM is parent-process peak RAM measured by peakRAM and should not be interpreted as total aggregate multisession worker memory.",
    "",
    "Output folders:",
    paste0("Tables: ", TABLE_DIR),
    paste0("Benchmark results: ", BENCH_DIR),
    paste0("Figures: ", FIG_DIR),
    paste0("Logs: ", LOG_DIR),
    paste0("Marker summaries: ", MARKER_DIR)
  )
  
  writeLines(
    report_lines,
    con = file.path(ROOT_DIR, "PBMC68K_FINAL_REPORT.txt")
  )
})

future::plan(future::sequential)
invisible(gc())

message("\n================================================")
message("PBMC68K VALIDATION BENCHMARK FINISHED")
message("Main results:")
message("  ", RAW_RUNTIME_FILE)
message("  ", SUMMARY_FILE)
message("  ", file.path(ROOT_DIR, "PBMC68K_FINAL_REPORT.txt"))
message("================================================\n")