# Synthetic data for FUNCTIONAL testing only, not study results.
library(Seurat)
library(scBenchR)
set.seed(42)
mat <- matrix(rpois(400 * 160, 3), 400, 160,
              dimnames = list(paste0("gene", 1:400), paste0("cell", 1:160)))
mat[1:20, 1:80] <- mat[1:20, 1:80] + 10L
mat[21:40, 81:160] <- mat[21:40, 81:160] + 10L
seu <- CreateSeuratObject(counts = mat)
seu <- NormalizeData(seu, verbose = FALSE)
Idents(seu) <- rep(c("A", "B"), each = 80)
w <- c(1L, 2L); w <- w[w <= parallelly::availableCores()]
res <- scbenchr_benchmark_v1(seu, w, repeats = 2, out_dir = tempfile("smoke_"), dataset = "synthetic_test")
stopifnot(nrow(res$raw) == length(w)*2, all(res$raw$Status == "SUCCESS"), all(res$raw$Marker_rows > 0))
print(res$summary)
