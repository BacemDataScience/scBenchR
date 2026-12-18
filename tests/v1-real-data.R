library(scBenchR)
raw <- scbenchr_study_data("pdac")
stopifnot(nrow(raw) == 75, all(raw$Status == "SUCCESS"))
s <- scbenchr_summarise_v1(raw, 5)
ref <- read.csv(system.file("extdata", "pdac_reference_corrected_summary.csv", package = "scBenchR", mustWork = TRUE))
stopifnot(nrow(s) == 15, all(s$Complete), identical(as.character(s$Dataset), as.character(ref$Dataset)),
          all(s$Workers == ref$Workers), all(s$CI95_lower_seconds <= s$Median_seconds),
          all(s$CI95_upper_seconds >= s$Median_seconds))
for (col in c("Median_seconds", "CI95_lower_seconds", "CI95_upper_seconds", "Speedup", "Efficiency_percent", "Reduction_percent"))
  stopifnot(isTRUE(all.equal(s[[col]], ref[[col]], tolerance = 1e-9)))
stopifnot(all(scbenchr_recommend_v1(s)$Fastest_workers == 8L))
p <- scbenchr_study_data("pbmc68k")
stopifnot(p$Workers[which.min(p$Median_runtime_seconds)] == 6L, nrow(p) == 5L, sum(p$Repeats) == 25L)
stopifnot(nrow(scbenchr_compare_v1(raw, 5)) == 33L)
bad <- raw[-1, ]; b <- scbenchr_summarise_v1(bad, 5)
stopifnot(!b$Complete[b$Dataset == "SMALL" & b$Workers == 1],
          all(is.na(b$Speedup[b$Dataset == "SMALL"])),
          is.na(scbenchr_recommend_v1(b)$Fastest_workers[scbenchr_recommend_v1(b)$Dataset == "SMALL"]))
stopifnot(inherits(try(scbenchr_summarise_v1(rbind(raw, raw[1, ])), silent = TRUE), "try-error"))
# Confirm canonical hash ignores row order but detects numerical changes.
h <- data.frame(cluster = c("0", "1"), gene = c("A", "B"), p_val_adj = c(.01, .02), avg_log2FC = c(2,3))
a <- scBenchR:::.sb_marker_hashes(h)
stopifnot(identical(a, scBenchR:::.sb_marker_hashes(h[2:1, ])))
h$avg_log2FC[1] <- 3
stopifnot(!identical(a[["full"]], scBenchR:::.sb_marker_hashes(h)[["full"]]))
path <- tempfile("report_")
scbenchr_report_v1(s, path)
stopifnot(all(file.exists(file.path(path, c("runtime_summary.csv", "worker_recommendations.csv", "runtime_diagnostics.pdf")))))
unlink(path, recursive = TRUE)
