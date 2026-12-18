.sb_validate_raw <- function(raw) {
  required <- c("Dataset", "Workers", "Replicate", "Status", "Runtime_seconds")
  if (!is.data.frame(raw) || !nrow(raw) || !all(required %in% names(raw)))
    stop("Expected a nonempty data frame containing ", paste(required, collapse = ", "))
  .sb_check_integer(raw$Workers, "Workers"); .sb_check_integer(raw$Replicate, "Replicate")
  if (anyNA(raw$Dataset) || any(!nzchar(as.character(raw$Dataset))) || anyNA(raw$Status) ||
      anyDuplicated(raw[c("Dataset", "Workers", "Replicate")])) stop("Invalid or duplicate run identifiers.")
  if (!is.numeric(raw$Runtime_seconds)) stop("Runtime_seconds must be numeric.")
  ok <- toupper(raw$Status) == "SUCCESS"
  if (any(!is.finite(raw$Runtime_seconds[ok]) | raw$Runtime_seconds[ok] <= 0))
    stop("Successful timings must be finite and positive.")
  raw
}
.sb_boot_ci <- function(x, seed, B) {
  if (length(x) < 2L) return(c(NA_real_, NA_real_))
  n <- length(x)
  if (n <= 5L) {
    grid <- as.matrix(expand.grid(rep(list(seq_len(n)), n)))
    med <- apply(grid, 1L, function(i) stats::median(x[i]))
  } else med <- .sb_with_seed(seed, replicate(B, stats::median(sample(x, n, replace = TRUE))))
  as.numeric(stats::quantile(med, probs = c(.025, .975), type = 1, names = FALSE))
}
.sb_expect <- function(expected_repeats) {
  if (!is.null(expected_repeats)) {
    .sb_check_integer(expected_repeats, "expected_repeats")
    if (length(expected_repeats) != 1L) stop("expected_repeats must be scalar.")
  }
}
.sb_group <- function(raw) split(raw, interaction(raw$Dataset, raw$Workers, drop = TRUE))

# Summarize raw marker benchmark runs
# Exported in NAMESPACE; see manually maintained Rd.
scbenchr_summarise_v1 <- function(raw, expected_repeats = NULL, seed = 2026L, B = 10000L) {
  raw <- .sb_validate_raw(raw); .sb_expect(expected_repeats)
  .sb_check_integer(seed, "seed"); .sb_check_integer(B, "B")
  if (length(seed) != 1L || length(B) != 1L || B < 1000L) stop("Use a scalar seed and B >= 1000.")
  # If no explicit design is given, infer the largest observed replicate ID per dataset.
  expected <- if (is.null(expected_repeats)) tapply(raw$Replicate, raw$Dataset, max) else
    stats::setNames(rep(expected_repeats, length(unique(raw$Dataset))), unique(raw$Dataset))
  rows <- lapply(.sb_group(raw), function(d) {
    good <- d[toupper(d$Status) == "SUCCESS", , drop = FALSE]
    x <- good$Runtime_seconds; n <- length(x); target <- unname(expected[as.character(d$Dataset[1])])
    med <- if (n) stats::median(x) else NA_real_
    ci <- .sb_boot_ci(x, seed, B)
    count_col <- intersect(c("Marker_rows", "Markers_detected"), names(good))
    u <- function(col) if (n && col %in% names(good) && !anyNA(good[[col]]) && all(nzchar(as.character(good[[col]])))) length(unique(good[[col]])) else NA_integer_
    data.frame(Dataset = as.character(d$Dataset[1]), Workers = d$Workers[1], Expected = target,
      Attempted = nrow(d), Successful = n, Failed = nrow(d) - n,
      Complete = n == target && nrow(d) == target && setequal(good$Replicate, seq_len(target)),
      Median_seconds = med, Median_minutes = med/60,
      CI95_lower_seconds = ci[1], CI95_upper_seconds = ci[2],
      CI_method = if (n < 2L) "unavailable" else if (n <= 5L) "exact percentile bootstrap (type 1)" else "Monte Carlo percentile bootstrap (type 1)",
      IQR_seconds = if (n) stats::IQR(x) else NA_real_,
      CV_percent = if (n > 1L) 100 * stats::sd(x)/mean(x) else NA_real_,
      Min_seconds = if (n) min(x) else NA_real_, Max_seconds = if (n) max(x) else NA_real_,
      Unique_marker_counts = if (length(count_col)) u(count_col[1]) else NA_integer_,
      Unique_full_hashes_v1 = u("Full_marker_hash_v1"), Unique_top_hashes_v1 = u("Top_marker_hash_v1"),
      stringsAsFactors = FALSE)
  })
  z <- do.call(rbind, rows); z <- z[order(z$Dataset, z$Workers), , drop = FALSE]; rownames(z) <- NULL
  z$Speedup <- z$Efficiency_percent <- z$Reduction_percent <- NA_real_
  for (ds in unique(z$Dataset)) {
    i <- which(z$Dataset == ds); b <- i[z$Workers[i] == 1L & z$Complete[i]]
    if (length(b) == 1L) {
      j <- i[z$Complete[i]]; z$Speedup[j] <- z$Median_seconds[b] / z$Median_seconds[j]
      z$Efficiency_percent[j] <- 100 * z$Speedup[j] / z$Workers[j]
      z$Reduction_percent[j] <- 100 * (1 - z$Median_seconds[j] / z$Median_seconds[b])
    }
  }
  z
}

# Compare worker configurations using rank tests
# Exported in NAMESPACE; see manually maintained Rd.
scbenchr_compare_v1 <- function(raw, expected_repeats = NULL) {
  raw <- .sb_validate_raw(raw); .sb_expect(expected_repeats)
  sm <- scbenchr_summarise_v1(raw, expected_repeats)
  ans <- list()
  add <- function(ds, test, comparison, statistic = NA_real_, df = NA_real_, p = NA_real_, note = "")
    data.frame(Dataset = ds, Test = test, Comparison = comparison, Statistic = statistic, DF = df,
               P_value = p, P_adjusted_BH = NA_real_, Note = note, stringsAsFactors = FALSE)
  for (ds in unique(sm$Dataset)) {
    s <- sm[sm$Dataset == ds, ]; d <- raw[raw$Dataset == ds & toupper(raw$Status) == "SUCCESS", ]
    if (nrow(s) < 2 || any(!s$Complete) || any(s$Successful < 2L) || !1L %in% s$Workers) {
      ans[[length(ans)+1L]] <- add(ds, "not_tested", "all", note = "Incomplete or insufficient design")
      next
    }
    kw <- tryCatch(stats::kruskal.test(Runtime_seconds ~ factor(Workers), data = d), error = function(e) NULL)
    if (is.null(kw) || !is.finite(kw$p.value)) {
      ans[[length(ans)+1L]] <- add(ds, "not_tested", "all", note = "Kruskal-Wallis undefined (e.g. identical timings)"); next
    }
    ans[[length(ans)+1L]] <- add(ds, "Kruskal-Wallis", "all", unname(kw$statistic), unname(kw$parameter), kw$p.value)
    pairs <- utils::combn(sort(unique(d$Workers)), 2, simplify = FALSE)
    ptab <- do.call(rbind, lapply(pairs, function(p) {
      x <- d$Runtime_seconds[d$Workers == p[1]]; y <- d$Runtime_seconds[d$Workers == p[2]]
      w <- suppressWarnings(stats::wilcox.test(x, y, exact = FALSE, correct = TRUE))
      add(ds, "Wilcoxon rank-sum", paste(p, collapse = " vs "), unname(w$statistic), p = w$p.value,
          note = "Two-sided asymptotic test; exploratory with small n")
    }))
    ptab$P_adjusted_BH <- stats::p.adjust(ptab$P_value, method = "BH")
    ans[[length(ans)+1L]] <- ptab
  }
  do.call(rbind, ans)
}

# Recommend fastest tested and near-fastest worker settings
# Exported in NAMESPACE; see manually maintained Rd.
scbenchr_recommend_v1 <- function(summary, tolerance = .05) {
  if (!is.numeric(tolerance) || length(tolerance) != 1L || !is.finite(tolerance) || tolerance < 0 || tolerance > 1)
    stop("tolerance must be a fraction between 0 and 1.")
  if (!is.data.frame(summary) || !nrow(summary) || !all(c("Dataset", "Workers", "Median_seconds", "Complete") %in% names(summary))) stop("Invalid summary.")
  do.call(rbind, lapply(split(summary, summary$Dataset), function(s) {
    if (anyNA(s$Complete) || any(!s$Complete) || any(!is.finite(s$Median_seconds)) || !1L %in% s$Workers)
      return(data.frame(Dataset = s$Dataset[1], Fastest_workers = NA_integer_, Fastest_minutes = NA_real_, Near_fastest_workers = NA_integer_, Tolerance_percent = 100*tolerance, Note = "Incomplete design; no recommendation"))
    best <- min(s$Median_seconds); fastest <- min(s$Workers[s$Median_seconds == best])
    data.frame(Dataset = s$Dataset[1], Fastest_workers = fastest, Fastest_minutes = best/60,
      Near_fastest_workers = min(s$Workers[s$Median_seconds <= best*(1+tolerance)]),
      Tolerance_percent = 100*tolerance, Note = "Empirical tested settings only; no universal optimum")
  }))
}

# Load real study benchmark data distributed with the package
# Exported in NAMESPACE; see manually maintained Rd.
scbenchr_study_data <- function(dataset = c("pdac", "pbmc68k", "pbmc68k_tests", "pbmc68k_qc")) {
  dataset <- match.arg(dataset)
  files <- c(pdac = "pdac_raw_75_runs.csv", pbmc68k = "PBMC68K_FINAL_VALIDATION_TABLE.csv",
             pbmc68k_tests = "PBMC68K_worker_runtime_statistics.csv", pbmc68k_qc = "PBMC68K_dataset_QC_summary.csv")
  f <- system.file("extdata", files[[dataset]], package = "scBenchR", mustWork = TRUE)
  utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
}

# Export study summary and simple diagnostic PDF
# Exported in NAMESPACE; see manually maintained Rd.
scbenchr_report_v1 <- function(summary, out_dir, tolerance = .05) {
  choice <- scbenchr_recommend_v1(summary, tolerance)
  needed <- c("Median_minutes", "Speedup", "Efficiency_percent", "CI95_lower_seconds", "CI95_upper_seconds")
  if (!all(needed %in% names(summary))) stop("Use the output of scbenchr_summarise_v1().")
  out_dir <- .sb_empty_dir(out_dir)
  utils::write.csv(summary, file.path(out_dir, "runtime_summary.csv"), row.names = FALSE)
  utils::write.csv(choice, file.path(out_dir, "worker_recommendations.csv"), row.names = FALSE)
  grDevices::pdf(file.path(out_dir, "runtime_diagnostics.pdf"), width = 9, height = 7)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (ds in unique(summary$Dataset)) {
    z <- summary[summary$Dataset == ds & summary$Complete, ]; z <- z[order(z$Workers), ]
    graphics::par(mfrow = c(2,2), mar = c(4.5,4.5,3,1))
    draw <- function(y, label, main, limits = NULL) {
      if (!length(y) || !any(is.finite(y))) { graphics::plot.new(); graphics::title(main, sub = "Insufficient data"); return(FALSE) }
      graphics::plot(z$Workers, y, type = "b", pch = 19, col = "#176B87", xlab = "Workers", ylab = label, main = main, xaxt = "n", ylim = limits)
      graphics::axis(1, at = z$Workers); TRUE
    }
    bounds <- c(z$Median_minutes, z$CI95_lower_seconds/60, z$CI95_upper_seconds/60)
    if (draw(z$Median_minutes, "Minutes", paste(ds, "runtime"), if (any(is.finite(bounds))) range(bounds, na.rm = TRUE) else NULL)) {
      good <- is.finite(z$CI95_lower_seconds) & is.finite(z$CI95_upper_seconds)
      if (any(good)) graphics::arrows(z$Workers[good], z$CI95_lower_seconds[good]/60, z$Workers[good], z$CI95_upper_seconds[good]/60, angle = 90, code = 3, length = .04)
    }
    if (draw(z$Speedup, "Relative to one worker", "Speedup")) graphics::abline(0, 1, lty = 2, col = "grey50")
    if (draw(z$Efficiency_percent, "%", "Parallel efficiency")) graphics::abline(h = 100, lty = 2, col = "grey50")
    draw(z$CV_percent, "%", "Runtime coefficient of variation")
  }
  invisible(list(summary = summary, recommendations = choice, directory = out_dir))
}
