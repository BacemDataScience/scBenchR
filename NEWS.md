# scBenchR 1.0.0 (release candidate)

## Added

- Six documented, additive interfaces: repeated marker benchmarking, raw-run summaries, exploratory worker tests, worker recommendations, study data access, and diagnostic reports.
- Real 75-run PDAC example and observed PBMC68K summary; no fabricated replicate-level PBMC data.
- Repeat-level execution order, error/warning logs, actual fresh-run session information, optional marker-table retention, and full-table/top-gene signatures.
- Joined-layer and identity checks, one-worker baseline requirement, worker-core guard, nonempty output protection, and incomplete-design checks.
- Tutorials, expected numerical outputs, original reproduction scripts, provenance and automated Windows package checks.

## Fixed in the new analysis path

- Correct `probs` for percentile confidence intervals; exact enumeration for n <= 5 and seeded Monte Carlo otherwise. Raw data are unchanged. Historical figures/tables are not silently overwritten.
- Explicit timing boundary: plan setup outside timer, analysis call inside, signature calculation outside.
- Separate matching marker counts, matching ordered top genes, and matching full-table values.
- Separate observed fastest setting and smaller near-fastest setting; never promise universal speedup.

## Compatibility and limits

- Existing exported functions are preserved by the upgrade installer. New functions use a `_v1` suffix (study-data helper uses a distinct name).
- Original benchmark scripts remain archival, including known old confidence interval issue; use new summaries for corrected primary CIs. Historical benchmark did not use the new 1.0 interface.
- Original PBMC68K replicate CSV and historical session logs included in the repository reproduction archive. No fresh session report can replace them.
- Release candidate requires successful R installation, automated tests and Windows smoke testing before publishing tag v1.0.0.
