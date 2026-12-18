# Tutorial 3: reproduce the study

Historical experiments used Windows 11, Intel Core i9-14900HX, 32 GB RAM, R 4.6.0, Seurat 5.5.1 and SeuratObject 5.4.0, as confirmed by the original benchmark environment records. The historical session logs are the authority. Preserve their exact versions (including future and other packages) and do not replace them with logs from a newer R installation. scBenchR 1.0 is a subsequent enhancement, not the code originally executed as a package release.

## Public sources

- SMALL: [GSE111672](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111672), Moncada et al. (2020).
- LARGE: [GSE154778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154778), Lin et al. (2020).
- MERGED: RPCA integration of those two objects; not an independent cohort.
- PBMC68K: [10x Fresh 68k PBMCs (Donor A)](https://www.10xgenomics.com/datasets/fresh-68-k-pbm-cs-donor-a-1-standard-1-1-0), Zheng et al. (2017), DOI 10.1038/ncomms14049.

## Reproduce numerical results without recomputing marker detection

Follow [Tutorial 1](01-real-study.md). The 75 primary runtime rows are bundled unchanged. PBMC summary tables and historical plots are bundled. The original 25-run PBMC68K CSV and historical session logs are available under `reproduction/pbmc68k/original_outputs/`. File integrity was verified using MD5 checksums.

## Re-run historical analysis only if needed

Read the scripts under `reproduction/` before sourcing: they contain the original `D:/scRNAseq` paths, assumptions about saved objects, automatic package installs and long-running operations. Use a separate copy of the study tree, matching the recorded software environment. They are not turnkey cross-platform scripts. The PDAC files cover setup/object characterization, the corrected merged-RNA benchmark and merging of the corrected results, statistics and figures. Existing upstream `inst/scripts` are retained. See script headers and input paths for required checkpoints. The historical primary summary script contains a known `quantile(probabilities=...)` issue; do not regenerate published CIs using that line. Use `scbenchr_summarise_v1()` on the corrected raw data instead.

For PBMC68K, the archived `PBMC68K_validation_run.R` downloads the 10x filtered gene-barcode matrix and builds an independently processed object. Original QC retains 200–6000 detected features and <=10% mitochondrial expression; the retained dataset was 68,512 cells and 32,738 RNA features. The workflow uses LogNormalize, 2,000 variable features, 30 PCs, clustering resolution 0.5, then five repetitions each at 1/2/4/6/8 workers. Historical postprocessing scripts produce the plots and broad marker-score evidence; the final publication script expects its saved object and full first-run marker table. Read the paths at the beginning of each script and create the required checkpoints. UMAP and marker-score summaries are descriptive biological checks, not definitive annotation.

![Historical PBMC overview](assets/Figure_3_PBMC68K_biological_overview_FINAL.png)
