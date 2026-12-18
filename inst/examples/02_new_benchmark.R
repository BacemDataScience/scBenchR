# Run interactively only after choosing a prepared Seurat RDS. No automatic rerun.
library(scBenchR)
seu <- readRDS(file.choose())
w <- c(1L, 2L, 4L); w <- w[w <= parallelly::availableCores()]
res <- scbenchr_benchmark_v1(seu, workers = w, repeats = 5,
                            out_dir = tempfile("new_benchmark_"), dataset = "user_dataset")
print(res$recommendations)
print(res$out_dir)
