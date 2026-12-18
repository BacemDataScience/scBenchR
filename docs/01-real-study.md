# Tutorial 1: analyze actual recorded runs

No Seurat objects need to be downloaded or rebuilt. Start in RStudio with an installed scBenchR 1.0 candidate.

```r
library(scBenchR)
raw <- scbenchr_study_data("pdac")
stopifnot(nrow(raw) == 75, all(raw$Status == "SUCCESS"))
with(raw, table(Dataset, Workers)) # five runs in each of 15 cells
s <- scbenchr_summarise_v1(raw, expected_repeats = 5)
s[s$Workers %in% c(1, 8), c("Dataset", "Workers", "Median_seconds", "CI95_lower_seconds", "CI95_upper_seconds", "Speedup")]
scbenchr_recommend_v1(s, tolerance = 0.05)
```

Expected median seconds (worker 1 → worker 8): SMALL 458.84 → 85.27; LARGE 3443.19 → 622.90; MERGED 4809.89 → 856.56. All three peak at eight workers among the tested settings. Confidence intervals come from all 5^5 bootstrap resamples and are not interpreted as high-precision biological estimates. The reference file `inst/extdata/pdac_reference_corrected_summary.csv` contains independently recalculated checks.

```r
scbenchr_report_v1(s, "study_published_data_report")
scbenchr_compare_v1(raw, expected_repeats = 5)
```

## PBMC68K: a counterexample to using the largest worker count

```r
p <- scbenchr_study_data("pbmc68k")
p[, c("Workers", "Median_runtime_minutes", "Speedup_vs_1_worker", "Parallel_efficiency_percent")]
p[which.min(p$Median_runtime_seconds), ]
diff(p$Median_runtime_minutes) # negative means faster, positive means slower
scbenchr_study_data("pbmc68k_tests")
scbenchr_study_data("pbmc68k_qc")
```

| Workers | Median min | Speedup | Efficiency |
|---:|---:|---:|---:|
| 1 | 65.44 | 1.00 | 100% |
| 2 | 29.82 | 2.19 | 109.73% |
| 4 | 19.10 | 3.43 | 85.64% |
| 6 | 16.77 | 3.90 | 65.03% |
| 8 | 17.28 | 3.79 | 47.33% |

The last transition costs about 0.51 additional minutes. Two-worker observed efficiency >100% is descriptive, not proof of sustained superlinear performance or its mechanism. The original aggregate and test results are included; do not run replicate-level tests on these five medians or reconstruct fake replicates.

![Historical PBMC68K diminishing returns](assets/Figure_2_PBMC68K_diminishing_returns_FINAL.png)

Next: [your own data](02-your-data.md).
