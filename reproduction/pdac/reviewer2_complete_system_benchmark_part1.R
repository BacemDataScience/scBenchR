###############################################################
# Reviewer 2 Revision Benchmark Pipeline
#
# Part 1:
# - Environment setup
# - Folder creation
# - Load Seurat objects
# - Dataset characterization
#
# Purpose:
# Address Reviewer 2 comments regarding:
# - reproducibility
# - dataset description
# - computational environment
# - object complexity
#
# Author: Bacem Saada
###############################################################


###############################
# 1. Package management
###############################

required_packages <- c(
  "Seurat",
  "ggplot2",
  "patchwork",
  "dplyr",
  "tidyr",
  "sessioninfo",
  "lobstr"
)


install_if_missing <- function(pkg){
  
  if(!requireNamespace(pkg, quietly = TRUE)){
    install.packages(pkg)
  }
  
}


for(pkg in required_packages){
  install_if_missing(pkg)
}


library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)
library(sessioninfo)
library(lobstr)



###############################
# 2. Project paths
###############################

project_dir <- "D:/scRNAseq"


output_dir <- file.path(
  project_dir,
  "revision_benchmark"
)


dir.create(
  output_dir,
  showWarnings = FALSE
)


folders <- c(
  
  "00_environment",
  
  "01_dataset_characteristics",
  
  "02_raw_results",
  
  "03_statistics",
  
  "04_main_figures",
  
  "05_supplementary_figures",
  
  "06_tables",
  
  "07_logs"
  
)


for(f in folders){
  
  dir.create(
    file.path(output_dir,f),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
}



###############################
# 3. Logging
###############################

log_file <- file.path(
  output_dir,
  "07_logs",
  "benchmark_execution.log"
)


sink(
  log_file,
  append = TRUE,
  split = TRUE
)


cat(
  "\n====================================\n"
)

cat(
  "Reviewer 2 Revision Benchmark Started\n"
)

cat(
  Sys.time()
)

cat(
  "\n====================================\n"
)



###############################
# 4. System information
###############################

cat("\nCollecting system information...\n")


system_info <- data.frame(
  
  parameter = c(
    
    "Operating System",
    "R Version",
    "Seurat Version",
    "SeuratObject Version"
    
  ),
  
  value = c(
    
    Sys.info()["sysname"],
    
    R.version.string,
    
    as.character(
      packageVersion("Seurat")
    ),
    
    as.character(
      packageVersion("SeuratObject")
    )
    
  )
  
)


write.csv(
  
  system_info,
  
  file.path(
    output_dir,
    "00_environment",
    "system_information.csv"
  ),
  
  row.names = FALSE
  
)



capture.output(
  
  session_info(),
  
  file=file.path(
    output_dir,
    "00_environment",
    "session_info.txt"
  )
  
)



###############################
# 5. Load Seurat objects
###############################

cat("\nLoading Seurat objects...\n")


# IMPORTANT:
# These are your exact files


small <- readRDS(
  
  "D:/scRNAseq/output/seu_small_step3.rds"
  
)


large <- readRDS(
  
  "D:/scRNAseq/output/seu_large_step3.rds"
  
)


merged <- readRDS(
  
  "D:/scRNAseq/output/integrated/seu_merged_integrated_step3.rds"
  
)



datasets <- list(
  
  SMALL = small,
  
  LARGE = large,
  
  MERGED = merged
  
)



cat("\nObjects loaded successfully\n")



###############################
# 6. Dataset characterization
###############################

cat("\nGenerating dataset summary...\n")


dataset_summary <- data.frame()


for(name in names(datasets)){
  
  
  obj <- datasets[[name]]
  
  
  summary <- data.frame(
    
    Dataset = name,
    
    Cells = ncol(obj),
    
    Features = nrow(obj),
    
    Assays = paste(
      names(obj@assays),
      collapse=","
    ),
    
    Object_size_MB =
      round(
        as.numeric(
          object.size(obj)
        ) /
          1024^2,
        2
      ),
    
    Clusters =
      if(
        "seurat_clusters" %in%
        colnames(obj@meta.data)
      )
      {
        
        length(
          unique(
            obj$seurat_clusters
          )
        )
        
      } else {
        
        NA
        
      }
    
  )
  
  
  dataset_summary <-
    rbind(
      dataset_summary,
      summary
    )
  
  
}



write.csv(
  
  dataset_summary,
  
  file.path(
    output_dir,
    "01_dataset_characteristics",
    "dataset_summary.csv"
  ),
  
  row.names=FALSE
  
)



###############################
# 7. Object complexity figure
###############################


plot_data <-
  
  dataset_summary %>%
  
  pivot_longer(
    
    cols=c(
      Cells,
      Features,
      Object_size_MB,
      Clusters
    ),
    
    names_to="Metric",
    
    values_to="Value"
    
  )



p <- ggplot(
  
  plot_data,
  
  aes(
    
    Dataset,
    Value
    
  )
  
)+
  
  geom_col()+
  
  facet_wrap(
    
    ~Metric,
    
    scales="free_y"
    
  )+
  
  theme_bw()+
  
  theme(
    
    axis.text.x =
      element_text(
        angle=45,
        hjust=1
      )
    
  )+
  
  labs(
    
    title =
      "Dataset complexity and Seurat object characteristics",
    
    x=NULL,
    
    y=NULL
    
  )



ggsave(
  
  file.path(
    
    output_dir,
    
    "04_main_figures",
    
    "Fig2_dataset_complexity.png"
    
  ),
  
  p,
  
  width=10,
  
  height=6,
  
  dpi=300
  
)



###############################
# 8. Save loaded object summary
###############################

saveRDS(
  
  dataset_summary,
  
  file.path(
    
    output_dir,
    
    "01_dataset_characteristics",
    
    "dataset_summary.rds"
    
  )
  
)



cat("\nPART 1 COMPLETED SUCCESSFULLY\n")


sink()