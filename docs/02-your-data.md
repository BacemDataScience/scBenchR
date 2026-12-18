# Tutorial 2: run your own benchmark

## 1. Check your environment

```r
library(Seurat)
library(scBenchR)
packageVersion("Seurat")
packageVersion("SeuratObject")
parallelly::availableCores()
sessionInfo()
```

Prepare and cluster your Seurat v5 object outside the measured stage. Prefer an RDS copy; never overwrite your only copy. For a preprocessed object:

```r
seu <- readRDS("prepared_seurat_object.rds")
SeuratObject::Layers(seu[["RNA"]])
levels(SeuratObject::Idents(seu))
# If RNA has split normalized data layers, join them deliberately:
# seu <- SeuratObject::JoinLayers(seu, assay = "RNA")
# If not normalized, normalize the RNA assay first, then establish cluster identities.
```

## 2. Pilot before a full run

```r
# Pilot (one technical repeat; no reliable uncertainty estimate)
pilot <- scbenchr_benchmark_v1(seu, workers = c(1, 2), repeats = 1,
  dataset = "pilot", out_dir = "pilot_01")
# Full experiment after checking errors and memory availability
full <- scbenchr_benchmark_v1(seu, workers = c(1, 2, 4), repeats = 5,
  dataset = "my_study", out_dir = "benchmark_01", save_markers = FALSE)
full$recommendations
scbenchr_report_v1(full$summary, "report_01")
```

Adjust worker counts for hardware and free RAM; each multisession worker is a separate R process. Do not infer total memory from historical parent-process measurements. To explicitly retain all complete marker tables use `save_markers = TRUE` (potentially large disk usage). For full-table verification keep that option on when storage permits; hashes are not a substitute for inspectable numerical tables. To vary marker thresholds use `marker_args = list(min.pct = 0.1, logfc.threshold = 0.25)` and record these as a distinct experiment. The historical study kept Seurat defaults except the explicit marker-call parameters. Do not compare unlike marker methods as if identical workloads.

## 3. Understand failure handling

Read `raw_runs.csv` even if an execution errors; completed rows are written after each run. Use a new output directory for another experiment. There is no automatic resume, because restarting may alter the environment/order. A missing baseline or incomplete configuration prevents reliable recommendations. A warning can indicate no markers or a statistical issue; inspect it before interpreting counts. With zero marker rows, signatures are unavailable. The new code restores the previous future plan when it exits.
