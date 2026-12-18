###############################################################
# Merge Corrected Benchmark Results
#
# Purpose:
# - Keep original SMALL and LARGE benchmark results
# - Remove the incorrect MERGED integrated-assay results
# - Insert the corrected MERGED RNA-assay results
# - Produce six revised CSV files
# - Validate the corrected 75-run benchmark
###############################################################


###############################
# 1. Packages
###############################

required_packages <- c(
  "dplyr",
  "readr"
)

for (pkg in required_packages) {
  
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(dplyr)
library(readr)


###############################
# 2. Input and output paths
###############################

project_dir <- "D:/scRNAseq"

original_dir <- file.path(
  project_dir,
  "revision_benchmark",
  "02_raw_results"
)

merged_rna_dir <- file.path(
  project_dir,
  "revision_benchmark",
  "02_raw_results_MERGED_RNA"
)

revised_dir <- file.path(
  project_dir,
  "revision_benchmark",
  "02_raw_results_REVISED"
)

dir.create(
  revised_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


###############################
# 3. Original benchmark files
###############################

original_runtime_checkpoint_file <- file.path(
  original_dir,
  "marker_runtime_checkpoint.csv"
)

original_runtime_final_file <- file.path(
  original_dir,
  "marker_runtime_final.csv"
)

original_memory_checkpoint_file <- file.path(
  original_dir,
  "memory_checkpoint.csv"
)

original_memory_final_file <- file.path(
  original_dir,
  "memory_final.csv"
)

original_errors_checkpoint_file <- file.path(
  original_dir,
  "errors_checkpoint.csv"
)

original_errors_final_file <- file.path(
  original_dir,
  "errors_final.csv"
)


###############################
# 4. Corrected MERGED-RNA files
###############################

merged_runtime_checkpoint_file <- file.path(
  merged_rna_dir,
  "marker_runtime_checkpoint_MERGED_RNA.csv"
)

merged_runtime_final_file <- file.path(
  merged_rna_dir,
  "marker_runtime_final_MERGED_RNA.csv"
)

merged_memory_checkpoint_file <- file.path(
  merged_rna_dir,
  "memory_checkpoint_MERGED_RNA.csv"
)

merged_memory_final_file <- file.path(
  merged_rna_dir,
  "memory_final_MERGED_RNA.csv"
)

merged_errors_checkpoint_file <- file.path(
  merged_rna_dir,
  "errors_checkpoint_MERGED_RNA.csv"
)

merged_errors_final_file <- file.path(
  merged_rna_dir,
  "errors_final_MERGED_RNA.csv"
)


###############################
# 5. Confirm required files exist
###############################

required_files <- c(
  original_runtime_checkpoint_file,
  original_runtime_final_file,
  original_memory_checkpoint_file,
  original_memory_final_file,
  original_errors_checkpoint_file,
  original_errors_final_file,
  merged_runtime_checkpoint_file,
  merged_runtime_final_file,
  merged_memory_checkpoint_file,
  merged_memory_final_file
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0) {
  
  stop(
    paste(
      "The following required files were not found:\n",
      paste(missing_files, collapse = "\n")
    )
  )
}

cat("All required benchmark files were found.\n")


###############################
# 6. Safe CSV reader
###############################

read_csv_safe <- function(path) {
  
  if (!file.exists(path)) {
    
    return(data.frame())
  }
  
  file_size <- file.info(path)$size
  
  if (is.na(file_size) || file_size == 0) {
    
    return(data.frame())
  }
  
  read.csv(
    path,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}


###############################
# 7. Read original benchmark data
###############################

original_runtime_checkpoint <- read_csv_safe(
  original_runtime_checkpoint_file
)

original_runtime_final <- read_csv_safe(
  original_runtime_final_file
)

original_memory_checkpoint <- read_csv_safe(
  original_memory_checkpoint_file
)

original_memory_final <- read_csv_safe(
  original_memory_final_file
)

original_errors_checkpoint <- read_csv_safe(
  original_errors_checkpoint_file
)

original_errors_final <- read_csv_safe(
  original_errors_final_file
)


###############################
# 8. Read corrected MERGED-RNA data
###############################

merged_runtime_checkpoint <- read_csv_safe(
  merged_runtime_checkpoint_file
)

merged_runtime_final <- read_csv_safe(
  merged_runtime_final_file
)

merged_memory_checkpoint <- read_csv_safe(
  merged_memory_checkpoint_file
)

merged_memory_final <- read_csv_safe(
  merged_memory_final_file
)

merged_errors_checkpoint <- read_csv_safe(
  merged_errors_checkpoint_file
)

merged_errors_final <- read_csv_safe(
  merged_errors_final_file
)


###############################
# 9. Validate basic input structure
###############################

required_runtime_columns <- c(
  "Dataset",
  "Workers",
  "Replicate",
  "Runtime_seconds",
  "Peak_RAM_MB",
  "Markers_detected",
  "Status",
  "Error"
)

missing_original_columns <- setdiff(
  required_runtime_columns,
  colnames(original_runtime_final)
)

missing_merged_columns <- setdiff(
  required_runtime_columns,
  colnames(merged_runtime_final)
)

if (length(missing_original_columns) > 0) {
  
  stop(
    paste(
      "Original runtime file is missing columns:",
      paste(missing_original_columns, collapse = ", ")
    )
  )
}

if (length(missing_merged_columns) > 0) {
  
  stop(
    paste(
      "Corrected MERGED-RNA file is missing columns:",
      paste(missing_merged_columns, collapse = ", ")
    )
  )
}


###############################
# 10. Keep only correct original datasets
###############################

original_runtime_checkpoint_correct <- original_runtime_checkpoint %>%
  
  filter(
    Dataset %in% c(
      "SMALL",
      "LARGE"
    )
  )

original_runtime_final_correct <- original_runtime_final %>%
  
  filter(
    Dataset %in% c(
      "SMALL",
      "LARGE"
    )
  )


original_memory_checkpoint_correct <- original_memory_checkpoint %>%
  
  filter(
    Dataset %in% c(
      "SMALL",
      "LARGE"
    )
  )

original_memory_final_correct <- original_memory_final %>%
  
  filter(
    Dataset %in% c(
      "SMALL",
      "LARGE"
    )
  )


original_errors_checkpoint_correct <- original_errors_checkpoint

if (nrow(original_errors_checkpoint_correct) > 0) {
  
  original_errors_checkpoint_correct <-
    original_errors_checkpoint_correct %>%
    
    filter(
      Dataset %in% c(
        "SMALL",
        "LARGE"
      )
    )
}


original_errors_final_correct <- original_errors_final

if (nrow(original_errors_final_correct) > 0) {
  
  original_errors_final_correct <-
    original_errors_final_correct %>%
    
    filter(
      Dataset %in% c(
        "SMALL",
        "LARGE"
      )
    )
}


###############################
# 11. Rename MERGED_RNA to MERGED
###############################

rename_merged_dataset <- function(df) {
  
  if (nrow(df) == 0) {
    return(df)
  }
  
  if ("Dataset" %in% colnames(df)) {
    
    df$Dataset[
      df$Dataset == "MERGED_RNA"
    ] <- "MERGED"
  }
  
  df
}


merged_runtime_checkpoint_correct <- rename_merged_dataset(
  merged_runtime_checkpoint
)

merged_runtime_final_correct <- rename_merged_dataset(
  merged_runtime_final
)

merged_memory_checkpoint_correct <- rename_merged_dataset(
  merged_memory_checkpoint
)

merged_memory_final_correct <- rename_merged_dataset(
  merged_memory_final
)

merged_errors_checkpoint_correct <- rename_merged_dataset(
  merged_errors_checkpoint
)

merged_errors_final_correct <- rename_merged_dataset(
  merged_errors_final
)


###############################
# 12. Align runtime columns
###############################

runtime_column_order <- colnames(
  original_runtime_final_correct
)

missing_in_corrected <- setdiff(
  runtime_column_order,
  colnames(merged_runtime_final_correct)
)

if (length(missing_in_corrected) > 0) {
  
  stop(
    paste(
      "Corrected MERGED runtime file is missing columns:",
      paste(missing_in_corrected, collapse = ", ")
    )
  )
}

merged_runtime_checkpoint_correct <-
  merged_runtime_checkpoint_correct[
    ,
    runtime_column_order,
    drop = FALSE
  ]

merged_runtime_final_correct <-
  merged_runtime_final_correct[
    ,
    runtime_column_order,
    drop = FALSE
  ]


###############################
# 13. Combine corrected runtime data
###############################

revised_runtime_checkpoint <- bind_rows(
  original_runtime_checkpoint_correct,
  merged_runtime_checkpoint_correct
)

revised_runtime_final <- bind_rows(
  original_runtime_final_correct,
  merged_runtime_final_correct
)


###############################
# 14. Combine corrected memory data
###############################

memory_column_order <- c(
  "Dataset",
  "Workers",
  "Replicate",
  "Peak_RAM_MB"
)

revised_memory_checkpoint <- bind_rows(
  original_memory_checkpoint_correct[
    ,
    memory_column_order,
    drop = FALSE
  ],
  merged_memory_checkpoint_correct[
    ,
    memory_column_order,
    drop = FALSE
  ]
)

revised_memory_final <- bind_rows(
  original_memory_final_correct[
    ,
    memory_column_order,
    drop = FALSE
  ],
  merged_memory_final_correct[
    ,
    memory_column_order,
    drop = FALSE
  ]
)


###############################
# 15. Combine corrected error data
###############################

# Use runtime column structure for empty error files
empty_error_template <- revised_runtime_final[
  0,
  ,
  drop = FALSE
]

prepare_error_table <- function(df) {
  
  if (nrow(df) == 0) {
    return(empty_error_template)
  }
  
  missing_cols <- setdiff(
    runtime_column_order,
    colnames(df)
  )
  
  for (column_name in missing_cols) {
    df[[column_name]] <- NA
  }
  
  df[
    ,
    runtime_column_order,
    drop = FALSE
  ]
}


revised_errors_checkpoint <- bind_rows(
  prepare_error_table(
    original_errors_checkpoint_correct
  ),
  prepare_error_table(
    merged_errors_checkpoint_correct
  )
)

revised_errors_final <- bind_rows(
  prepare_error_table(
    original_errors_final_correct
  ),
  prepare_error_table(
    merged_errors_final_correct
  )
)


###############################
# 16. Sort all revised outputs
###############################

dataset_order <- c(
  "SMALL",
  "LARGE",
  "MERGED"
)

sort_benchmark <- function(df) {
  
  if (nrow(df) == 0) {
    return(df)
  }
  
  df %>%
    
    mutate(
      Dataset = factor(
        Dataset,
        levels = dataset_order
      )
    ) %>%
    
    arrange(
      Dataset,
      Workers,
      Replicate
    ) %>%
    
    mutate(
      Dataset = as.character(
        Dataset
      )
    )
}


revised_runtime_checkpoint <- sort_benchmark(
  revised_runtime_checkpoint
)

revised_runtime_final <- sort_benchmark(
  revised_runtime_final
)

revised_memory_checkpoint <- sort_benchmark(
  revised_memory_checkpoint
)

revised_memory_final <- sort_benchmark(
  revised_memory_final
)

revised_errors_checkpoint <- sort_benchmark(
  revised_errors_checkpoint
)

revised_errors_final <- sort_benchmark(
  revised_errors_final
)


###############################
# 17. Revised output filenames
###############################

revised_runtime_checkpoint_file <- file.path(
  revised_dir,
  "marker_runtime_checkpoint_REVISED.csv"
)

revised_runtime_final_file <- file.path(
  revised_dir,
  "marker_runtime_final_REVISED.csv"
)

revised_memory_checkpoint_file <- file.path(
  revised_dir,
  "memory_checkpoint_REVISED.csv"
)

revised_memory_final_file <- file.path(
  revised_dir,
  "memory_final_REVISED.csv"
)

revised_errors_checkpoint_file <- file.path(
  revised_dir,
  "errors_checkpoint_REVISED.csv"
)

revised_errors_final_file <- file.path(
  revised_dir,
  "errors_final_REVISED.csv"
)


###############################
# 18. Write the six revised CSV files
###############################

write.csv(
  revised_runtime_checkpoint,
  revised_runtime_checkpoint_file,
  row.names = FALSE
)

write.csv(
  revised_runtime_final,
  revised_runtime_final_file,
  row.names = FALSE
)

write.csv(
  revised_memory_checkpoint,
  revised_memory_checkpoint_file,
  row.names = FALSE
)

write.csv(
  revised_memory_final,
  revised_memory_final_file,
  row.names = FALSE
)

write.csv(
  revised_errors_checkpoint,
  revised_errors_checkpoint_file,
  row.names = FALSE
)

write.csv(
  revised_errors_final,
  revised_errors_final_file,
  row.names = FALSE
)


###############################
# 19. Validation checks
###############################

cat("\n============================================\n")
cat("VALIDATING REVISED BENCHMARK\n")
cat("============================================\n")


# Expected total rows
expected_total_rows <- 75

if (nrow(revised_runtime_final) != expected_total_rows) {
  
  stop(
    paste(
      "Validation failed:",
      "expected",
      expected_total_rows,
      "runtime rows but found",
      nrow(revised_runtime_final)
    )
  )
}


# Dataset counts
dataset_counts <- revised_runtime_final %>%
  
  count(
    Dataset,
    name = "Rows"
  )

print(dataset_counts)


expected_dataset_counts <- data.frame(
  Dataset = c(
    "SMALL",
    "LARGE",
    "MERGED"
  ),
  Rows = c(
    25,
    25,
    25
  )
)

if (!all(
  dataset_counts$Rows == 25
)) {
  
  stop(
    "Validation failed: each dataset must contain exactly 25 rows."
  )
}


# Worker × replicate validation
configuration_counts <- revised_runtime_final %>%
  
  count(
    Dataset,
    Workers,
    name = "Replicates"
  )

print(configuration_counts)

if (!all(
  configuration_counts$Replicates == 5
)) {
  
  stop(
    "Validation failed: each dataset-worker configuration must contain five replicates."
  )
}


# Check worker settings
observed_workers <- sort(
  unique(
    revised_runtime_final$Workers
  )
)

expected_workers <- c(
  1,
  2,
  4,
  6,
  8
)

if (!setequal(
  as.numeric(observed_workers),
  as.numeric(expected_workers)
)) {
  
  stop(
    paste(
      "Unexpected worker settings:",
      paste(observed_workers, collapse = ", ")
    )
  )
}

# Check successful runs
status_counts <- revised_runtime_final %>%
  
  count(
    Status,
    name = "Rows"
  )

print(status_counts)

failed_runs <- revised_runtime_final %>%
  
  filter(
    Status != "SUCCESS"
  )

if (nrow(failed_runs) > 0) {
  
  warning(
    paste(
      nrow(failed_runs),
      "revised benchmark runs were not successful."
    )
  )
}


# Check marker counts by dataset
marker_counts <- revised_runtime_final %>%
  
  group_by(
    Dataset
  ) %>%
  
  summarise(
    Unique_marker_counts = n_distinct(
      Markers_detected
    ),
    Marker_count = first(
      Markers_detected
    ),
    .groups = "drop"
  )

print(marker_counts)

if (!all(
  marker_counts$Unique_marker_counts == 1
)) {
  
  warning(
    "Marker counts vary across replicates for at least one dataset."
  )
}


# Check duplicated configurations
duplicates <- revised_runtime_final %>%
  
  count(
    Dataset,
    Workers,
    Replicate
  ) %>%
  
  filter(
    n > 1
  )

if (nrow(duplicates) > 0) {
  
  print(duplicates)
  
  stop(
    "Validation failed: duplicate benchmark configurations were found."
  )
}


# Check memory row count
if (nrow(revised_memory_final) != 75) {
  
  stop(
    paste(
      "Memory validation failed:",
      nrow(revised_memory_final),
      "rows found instead of 75."
    )
  )
}


###############################
# 20. Create validation summary
###############################

validation_summary <- data.frame(
  
  Check = c(
    "Total runtime rows",
    "SMALL rows",
    "LARGE rows",
    "MERGED rows",
    "Worker settings",
    "Replicates per configuration",
    "Successful runs",
    "Failed runs",
    "Memory rows",
    "Runtime duplicates"
  ),
  
  Result = c(
    nrow(revised_runtime_final),
    
    sum(
      revised_runtime_final$Dataset == "SMALL"
    ),
    
    sum(
      revised_runtime_final$Dataset == "LARGE"
    ),
    
    sum(
      revised_runtime_final$Dataset == "MERGED"
    ),
    
    paste(
      observed_workers,
      collapse = ", "
    ),
    
    paste(
      unique(
        configuration_counts$Replicates
      ),
      collapse = ", "
    ),
    
    sum(
      revised_runtime_final$Status == "SUCCESS"
    ),
    
    sum(
      revised_runtime_final$Status != "SUCCESS"
    ),
    
    nrow(
      revised_memory_final
    ),
    
    nrow(
      duplicates
    )
  ),
  
  Expected = c(
    "75",
    "25",
    "25",
    "25",
    "1, 2, 4, 6, 8",
    "5",
    "75",
    "0",
    "75",
    "0"
  ),
  
  stringsAsFactors = FALSE
)

validation_file <- file.path(
  revised_dir,
  "benchmark_validation_REVISED.csv"
)

write.csv(
  validation_summary,
  validation_file,
  row.names = FALSE
)


###############################
# 21. Print final summary
###############################

cat("\n============================================\n")
cat("REVISED BENCHMARK CREATED SUCCESSFULLY\n")
cat("============================================\n")

cat("\nOutput folder:\n")
cat(revised_dir, "\n")

cat("\nRevised CSV files:\n")
cat(
  basename(
    revised_runtime_checkpoint_file
  ),
  "\n"
)

cat(
  basename(
    revised_runtime_final_file
  ),
  "\n"
)

cat(
  basename(
    revised_memory_checkpoint_file
  ),
  "\n"
)

cat(
  basename(
    revised_memory_final_file
  ),
  "\n"
)

cat(
  basename(
    revised_errors_checkpoint_file
  ),
  "\n"
)

cat(
  basename(
    revised_errors_final_file
  ),
  "\n"
)

cat(
  basename(
    validation_file
  ),
  "\n"
)

cat("\nFinal runtime rows:", nrow(revised_runtime_final), "\n")
cat("Final memory rows:", nrow(revised_memory_final), "\n")
cat("Failed runs:", nrow(revised_errors_final), "\n")

cat("\nMarker counts:\n")
print(marker_counts)

cat("\nValidation completed successfully.\n")