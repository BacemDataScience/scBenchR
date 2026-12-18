# scBenchR 1.0.0 — system-aware Seurat benchmarking

**Release candidate** | R ≥ 4.2 | Seurat v5 | Windows multisession | MIT

Select worker settings using measured performance, not the assumption that more workers are always faster. scBenchR benchmarks a prepared Seurat object, records repeated marker-detection runs and evaluates runtime scaling and output consistency. The 1.0 interface complements the existing `scbenchr_*` functions; it does not replace the historical analysis used in our manuscript.

## Start here

- [Tutorial 1 — real benchmark data, no expensive computations](docs/01-real-study.md)
- [Tutorial 2 — run a benchmark on your own Seurat object](docs/02-your-data.md)
- [Tutorial 3 — reproduce the historical PBMC68K and PDAC studies](docs/03-reproduce-study.md)
- [Interpretation and troubleshooting](docs/04-interpretation.md)
- [Changes in 1.0](NEWS.md)
- [Reproducibility archive](reproduction/README.md)

## Installation

After the release is tagged on GitHub:

```r
install.packages("remotes") # only if needed
remotes::install_github("BacemDataScience/scBenchR@v1.0.0")
library(scBenchR)
```

Before tagging, install the reviewed local package with `remotes::install_local("path/to/scBenchR", dependencies = TRUE)`. The release candidate is not yet a published tag. Seurat and SeuratObject >= 5 are required by the new interface.

## Quick start: genuine data from our PDAC benchmark

```r
library(scBenchR)
runs <- scbenchr_study_data("pdac") # all 75 observed runs, no simulation
s <- scbenchr_summarise_v1(runs, expected_repeats = 5)
print(s[, c("Dataset", "Workers", "Median_minutes", "Speedup", "Efficiency_percent")])
scbenchr_recommend_v1(s, tolerance = 0.05)
scbenchr_compare_v1(runs, expected_repeats = 5)
scbenchr_report_v1(s, out_dir = "pdac_report_v1") # choose a new/empty directory
```

The report exports numeric summaries, an empirical worker recommendation and a diagnostic PDF. Confidence intervals are recomputed from the raw runs, using the exact percentile bootstrap for groups of up to five observations (not the erroneous historical quantile argument). Small-sample intervals remain uncertain.

## Case study: PDAC and PBMC68K

| Object | Cells | Clusters | Sequential (min) | Fastest tested workers | Fastest (min) | Speedup |
|---|---:|---:|---:|---:|---:|---:|
| SMALL | 3,638 | 16 | 7.65 | 8 | 1.42 | 5.38× |
| LARGE | 14,557 | 19 | 57.39 | 8 | 10.38 | 5.53× |
| MERGED (RPCA) | 18,195 | 24 | 80.16 | 8 | 14.28 | 5.62× |
| PBMC68K | 68,512 | 16 | 65.44 | 6 | 16.77 | 3.90× |

These are observed historical results on one Windows 11 workstation, not predictions or results from version 1.0. The 25 PBMC runs produced a 17.28-minute median at eight workers. The supplied PBMC summary is an actual recorded aggregate; the original 25-run PBMC68K CSV and historical session logs are available in the reproduction archive. Historical benchmarks used R 4.6.0, Seurat 5.5.1 and SeuratObject 5.4.0.

![Historical PBMC68K runtime and scaling figure](docs/assets/Figure_1_PBMC68K_main_computational_validation_FINAL.png)

## Run a new benchmark

```r
library(scBenchR)
seu <- readRDS("prepared_seurat_object.rds")
res <- scbenchr_benchmark_v1(
  seu, workers = c(1, 2, 4), repeats = 5,
  out_dir = "my_benchmark_v1", dataset = "my_dataset",
  assay = "RNA", randomize = TRUE
)
res$summary
res$recommendations
```

The RNA assay must have a joined normalized `data` layer and at least two active identities. Worker 1 uses `future::sequential`; others use `future::multisession`. By default, worker settings are shuffled within each repetition, and the same random seed is used for each marker call. The plan is set before the timer. Timing excludes preprocessing, plan setup and output hashing. The actual seed, execution order, marker arguments and fresh-run environment are recorded.

### Outputs and interpretation

- `raw_runs.csv`: one row per attempted run, success/error, runtime, marker counts, hashes and warning messages.
- `schedule.csv`: worker order for each repetition; `sessionInfo.txt`: actual new-run environment and settings.
- `runtime_summary.csv`: median, IQR, CV, observed range, 95% bootstrap interval, speedup, efficiency and runtime reduction.
- `worker_tests.csv`: exploratory Kruskal–Wallis and pairwise Wilcoxon/BH comparisons. Repeated runs are technical repetitions, not independent biological samples.
- `worker_recommendations.csv`: fastest tested setting and smallest setting within a user-defined tolerance. No recommendation for incomplete designs.

Full-table hashes in the new API compare canonicalized marker rows and exact values within the same environment. Top-marker hashes compare ordered genes within clusters. Matching row counts alone do not establish identical differential-expression outputs. The historical study did not measure aggregate system memory; version 1 does not claim to do so either.

## Support, citation and scope

This package targets Windows desktop multisession execution. Other operating systems, hardware and alternative marker methods require their own validation. Use the [issue tracker](https://github.com/BacemDataScience/scBenchR/issues) for reproducible bug reports (include R/Seurat versions and minimal non-sensitive inputs). Please cite Bacem Saada, Imran Ul Haq, Estevão Siga and Ghada Nouairia, *scBenchR: system-aware benchmarking of Seurat v5 marker detection under Windows multisession execution* (manuscript under review at BMC Bioinformatics; no DOI assigned here). Cite the software version actually used and the original datasets. MIT license; upstream copyright retained.
