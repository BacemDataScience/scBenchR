# Interpretation and troubleshooting

| What you observe | What to do |
|---|---|
| Runtime decreases but efficiency falls | Compare incremental time saved and cost of added workers; use measured settings. |
| Eight workers slower than six | Choose six if fastest on this workload; do not extrapolate to all datasets. |
| Baseline missing, errors, incomplete grid | Repair inputs, reduce workers, collect a complete design. No extrapolated speedup. |
| Very short timings or wide CI | Use more technical repetitions and realistic workloads. |
| Split RNA layers | Join the normalized layers intentionally before marker detection. |
| Future globals/export memory error | Lower worker count or assess available RAM and the future globals limit. Do not blindly increase it. |
| `presto` installed in new environment | Record it; backend may differ from the manuscript's no-presto environment. |
| Marker counts agree but hashes differ | Inspect retained tables and gene ranks; count agreement does not prove full equality. |

`Speedup = median(one worker) / median(w workers)`. `Efficiency = 100 × speedup / w`. `Reduction = 100 × (1 − median(w)/median(1))`. The smallest worker count within a tolerance of the fastest observed median is a transparent resource-saving heuristic, not a statistical equivalence test. New rank tests use asymptotic two-sided Wilcoxon rank-sum with BH adjustment across all worker pairs within a dataset; they are exploratory for technical repetitions and not tests of biological effects. Report uncertainty, experimental ordering and environmental constraints. Incomplete grids cannot be detected from absent rows alone when only a raw external CSV is supplied; verify the planned worker grid first.

The default randomization in v1 differs from the historical blocked worker order. Exact RDS-derived signatures are intended for same-environment comparisons, not cross-version or cross-platform equivalence. Benchmark timing is wall-clock elapsed time around the marker call only; it does not measure all pipeline stages, total RAM, or performance of every Seurat operation. The included summary and plots document the particular workstation and workloads in the manuscript.
