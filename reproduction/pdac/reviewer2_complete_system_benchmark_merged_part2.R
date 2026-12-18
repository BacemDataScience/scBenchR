###############################################################
# MERGED RNA Corrected Benchmark
#
# Purpose:
# - Rerun only the MERGED object
# - Use joined RNA assay instead of integrated assay
# - Workers: 1, 2, 4, 6, 8
# - Replicates: 5
# - Save checkpoints after every run
# - Produce the same six CSV files as the original benchmark
###############################################################


###############################
# 1. Packages
###############################

required_packages <- c(
  "Seurat",
  "future",
  "parallelly",
  "peakRAM",
  "dplyr"
)

for (pkg in required_packages) {
  
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(Seurat)
library(future)
library(parallelly)
library(peakRAM)
library(dplyr)


###############################
# 2. Paths
###############################

project_dir <- "D:/scRNAseq"

output_dir <- file.path(
  project_dir,
  "revision_benchmark",
  "02_raw_results_MERGED_RNA"
)

log_dir <- file.path(
  project_dir,
  "revision_benchmark",
  "07_logs"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  log_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


###############################
# 3. Output filenames
###############################

runtime_checkpoint <- file.path(
  output_dir,
  "marker_runtime_checkpoint_MERGED_RNA.csv"
)

runtime_final <- file.path(
  output_dir,
  "marker_runtime_final_MERGED_RNA.csv"
)

memory_checkpoint <- file.path(
  output_dir,
  "memory_checkpoint_MERGED_RNA.csv"
)

memory_final <- file.path(
  output_dir,
  "memory_final_MERGED_RNA.csv"
)

error_checkpoint <- file.path(
  output_dir,
  "errors_checkpoint_MERGED_RNA.csv"
)

error_final <- file.path(
  output_dir,
  "errors_final_MERGED_RNA.csv"
)

log_file <- file.path(
  log_dir,
  "benchmark_MERGED_RNA.log"
)


###############################
# 4. Logging function
###############################

write_log <- function(message) {
  
  timestamp <- format(
    Sys.time(),
    "%Y-%m-%d %H:%M:%S"
  )
  
  line <- paste(
    "[",
    timestamp,
    "]",
    message
  )
  
  cat(line, "\n")
  
  cat(
    line,
    "\n",
    file = log_file,
    append = TRUE
  )
}


###############################
# 5. Load corrected MERGED object
###############################

write_log(
  "Loading corrected MERGED RNA object"
)

merged <- readRDS(
  paste0(
    "D:/scRNAseq/output/integrated/",
    "seu_merged_integrated_step3_RNA_joined.rds"
  )
)

# Safety checks
if (DefaultAssay(merged) != "RNA") {
  stop(
    "The corrected MERGED object does not have RNA as the default assay."
  )
}

rna_layers <- Layers(
  merged[["RNA"]]
)

if (!all(c("counts", "data") %in% rna_layers)) {
  stop(
    paste(
      "Expected joined RNA layers were not found.",
      "Available layers:",
      paste(rna_layers, collapse = ", ")
    )
  )
}

write_log(
  paste(
    "Object loaded:",
    ncol(merged),
    "cells;",
    nrow(merged[["RNA"]]),
    "RNA features;",
    length(levels(Idents(merged))),
    "clusters"
  )
)


###############################
# 6. Benchmark settings
###############################

workers_test <- c(
  1,
  2,
  4,
  6,
  8
)

number_replicates <- 5

set.seed(123)


###############################
# 7. Marker detection function
###############################

run_marker_detection <- function(object) {
  
  FindAllMarkers(
    object = object,
    assay = "RNA",
    only.pos = TRUE,
    test.use = "wilcox",
    verbose = FALSE
  )
}


###############################
# 8. Single benchmark function
###############################

run_single_benchmark <- function(
    object,
    workers,
    replicate_number
) {
  
  dataset_name <- "MERGED_RNA"
  
  write_log(
    paste(
      "START",
      dataset_name,
      "workers",
      workers,
      "replicate",
      replicate_number
    )
  )
  
  start_time_record <- Sys.time()
  
  result <- tryCatch({
    
    if (workers == 1) {
      
      plan(sequential)
      
    } else {
      
      plan(
        multisession,
        workers = workers
      )
    }
    
    start_time <- Sys.time()
    
    memory_result <- peakRAM({
      
      markers <- run_marker_detection(
        object
      )
    })
    
    end_time <- Sys.time()
    
    runtime_seconds <- as.numeric(
      difftime(
        end_time,
        start_time,
        units = "secs"
      )
    )
    
    data.frame(
      Dataset = dataset_name,
      Workers = workers,
      Replicate = replicate_number,
      Start_time = as.character(start_time),
      End_time = as.character(end_time),
      Runtime_seconds = runtime_seconds,
      Peak_RAM_MB = memory_result$Peak_RAM_Used_MiB,
      Markers_detected = nrow(markers),
      Status = "SUCCESS",
      Error = "",
      stringsAsFactors = FALSE
    )
    
  }, error = function(e) {
    
    data.frame(
      Dataset = dataset_name,
      Workers = workers,
      Replicate = replicate_number,
      Start_time = as.character(start_time_record),
      End_time = as.character(Sys.time()),
      Runtime_seconds = NA_real_,
      Peak_RAM_MB = NA_real_,
      Markers_detected = NA_integer_,
      Status = "FAILED",
      Error = conditionMessage(e),
      stringsAsFactors = FALSE
    )
  })
  
  write_log(
    paste(
      "FINISHED",
      dataset_name,
      "worker",
      workers,
      "replicate",
      replicate_number,
      "status",
      result$Status,
      "runtime",
      result$Runtime_seconds,
      "markers",
      result$Markers_detected
    )
  )
  
  result
}


###############################
# 9. Resume previous checkpoint
###############################

if (file.exists(runtime_checkpoint)) {
  
  benchmark_results <- read.csv(
    runtime_checkpoint,
    stringsAsFactors = FALSE
  )
  
  write_log(
    paste(
      "Previous checkpoint loaded with",
      nrow(benchmark_results),
      "completed rows"
    )
  )
  
} else {
  
  benchmark_results <- data.frame()
  
  write_log(
    "No previous checkpoint found; starting new MERGED RNA benchmark"
  )
}


###############################
# 10. Run benchmark grid
###############################

for (worker in workers_test) {
  
  for (replicate_number in seq_len(number_replicates)) {
    
    already_done <- FALSE
    
    if (nrow(benchmark_results) > 0) {
      
      existing <- benchmark_results %>%
        filter(
          Dataset == "MERGED_RNA",
          Workers == worker,
          Replicate == replicate_number
        )
      
      already_done <- nrow(existing) > 0
    }
    
    if (already_done) {
      
      write_log(
        paste(
          "Skipping completed",
          "MERGED_RNA",
          "worker",
          worker,
          "replicate",
          replicate_number
        )
      )
      
      next
    }
    
    current_result <- run_single_benchmark(
      object = merged,
      workers = worker,
      replicate_number = replicate_number
    )
    
    benchmark_results <- bind_rows(
      benchmark_results,
      current_result
    )
    
    # Save runtime checkpoint
    write.csv(
      benchmark_results,
      runtime_checkpoint,
      row.names = FALSE
    )
    
    # Save memory checkpoint
    write.csv(
      benchmark_results %>%
        select(
          Dataset,
          Workers,
          Replicate,
          Peak_RAM_MB
        ),
      memory_checkpoint,
      row.names = FALSE
    )
    
    # Save error checkpoint
    write.csv(
      benchmark_results %>%
        filter(Status == "FAILED"),
      error_checkpoint,
      row.names = FALSE
    )
    
    write_log(
      paste(
        "CHECKPOINT SAVED:",
        "MERGED_RNA",
        "worker",
        worker,
        "replicate",
        replicate_number
      )
    )
    
    gc()
  }
}


###############################
# 11. Save final CSV files
###############################

write.csv(
  benchmark_results,
  runtime_final,
  row.names = FALSE
)

write.csv(
  benchmark_results %>%
    select(
      Dataset,
      Workers,
      Replicate,
      Peak_RAM_MB
    ),
  memory_final,
  row.names = FALSE
)

write.csv(
  benchmark_results %>%
    filter(Status == "FAILED"),
  error_final,
  row.names = FALSE
)


###############################
# 12. Final validation
###############################

expected_runs <- length(workers_test) * number_replicates

successful_runs <- sum(
  benchmark_results$Status == "SUCCESS"
)

failed_runs <- sum(
  benchmark_results$Status == "FAILED"
)

write_log(
  paste(
    "MERGED RNA benchmark completed.",
    "Expected runs:",
    expected_runs,
    "Recorded runs:",
    nrow(benchmark_results),
    "Successful:",
    successful_runs,
    "Failed:",
    failed_runs
  )
)

cat("\n============================================\n")
cat("MERGED RNA BENCHMARK COMPLETED\n")
cat("Expected runs:", expected_runs, "\n")
cat("Recorded runs:", nrow(benchmark_results), "\n")
cat("Successful runs:", successful_runs, "\n")
cat("Failed runs:", failed_runs, "\n")
cat("Results folder:\n", output_dir, "\n")
cat("============================================\n")

plan(sequential)