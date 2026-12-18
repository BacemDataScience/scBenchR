# Version 1.0 interface. Legacy scbenchr_* functions are unchanged.
.sb_check_integer <- function(x, label) {
  if (!is.numeric(x) || !length(x) || any(!is.finite(x) | x < 1 | x != floor(x)))
    stop(label, " must contain positive integers.", call. = FALSE)
  invisible(TRUE)
}
.sb_with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit(if (had) assign(".Random.seed", old, envir = .GlobalEnv) else
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
  set.seed(seed)
  force(expr)
}
.sb_empty_dir <- function(path) {
  if (dir.exists(path) && length(list.files(path, all.files = TRUE, no.. = TRUE)))
    stop("Output directory is not empty: ", path, call. = FALSE)
  if (!dir.exists(path) && !dir.create(path, recursive = TRUE)) stop("Cannot create ", path)
  normalizePath(path, winslash = "/", mustWork = TRUE)
}
.sb_hash <- function(x) {
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f), add = TRUE)
  saveRDS(x, f, version = 2, compress = FALSE)
  unname(tools::md5sum(f))
}
.sb_marker_hashes <- function(m, top_n = 20L) {
  m <- as.data.frame(m, stringsAsFactors = FALSE)
  if (!nrow(m)) return(c(full = NA_character_, top = NA_character_))
  if (!all(c("cluster", "gene") %in% names(m))) stop("Marker output lacks cluster/gene columns.")
  m[] <- lapply(m, function(x) if (is.factor(x)) as.character(x) else x)
  m$cluster <- as.character(m$cluster); m$gene <- as.character(m$gene)
  if (anyNA(m[c("cluster", "gene")]) || anyDuplicated(m[c("cluster", "gene")]))
    stop("Marker output lacks unique nonmissing cluster-gene keys.")
  m <- m[order(m$cluster, m$gene, method = "radix"), sort(names(m), method = "radix"), drop = FALSE]
  rownames(m) <- NULL
  full <- .sb_hash(m)
  effect <- intersect(c("avg_log2FC", "avg_logFC", "avg_diff"), names(m))
  if (!length(effect) || !"p_val_adj" %in% names(m)) return(c(full = full, top = NA_character_))
  z <- lapply(split(m, m$cluster), function(x) {
    x <- x[order(x$p_val_adj, -x[[effect[1L]]], x$gene, method = "radix", na.last = TRUE), , drop = FALSE]
    y <- utils::head(x[c("cluster", "gene")], top_n); rownames(y) <- NULL; y
  })
  top <- do.call(rbind, z); rownames(top) <- NULL
  c(full = full, top = .sb_hash(top))
}

# Repeated marker-detection benchmarking (version 1 interface)
# Exported in NAMESPACE; see manually maintained Rd.
scbenchr_benchmark_v1 <- function(seu, workers = c(1L, 2L, 4L), repeats = 5L,
                                  out_dir, dataset = "dataset", assay = "RNA",
                                  seed = 2026L, randomize = TRUE, top_n = 20L,
                                  save_markers = FALSE, allow_oversubscribe = FALSE,
                                  marker_args = list()) {
  .sb_check_integer(workers, "workers"); .sb_check_integer(repeats, "repeats")
  .sb_check_integer(top_n, "top_n"); .sb_check_integer(seed, "seed")
  if (length(repeats) != 1L || length(top_n) != 1L || length(seed) != 1L ||
      length(dataset) != 1L || is.na(dataset) || !nzchar(dataset) ||
      length(assay) != 1L || is.na(assay) || !nzchar(assay)) stop("Invalid scalar argument.")
  for (flag in list(randomize, save_markers, allow_oversubscribe))
    if (!is.logical(flag) || length(flag) != 1L || is.na(flag)) stop("Invalid logical option.")
  workers <- sort(unique(as.integer(workers)))
  if (!1L %in% workers) stop("Include worker 1 for the sequential baseline.")
  if (max(workers) > parallelly::availableCores() && !allow_oversubscribe)
    stop("Worker grid exceeds available logical cores; reduce workers or explicitly override.")
  if (!inherits(seu, "Seurat") || !assay %in% names(seu@assays)) stop("Provide a prepared Seurat object and valid assay.")
  if (utils::packageVersion("Seurat") < "5.0.0" || utils::packageVersion("SeuratObject") < "5.0.0")
    stop("Seurat and SeuratObject >= 5 are required.")
  layers <- SeuratObject::Layers(seu[[assay]])
  if (!"data" %in% layers || any(grepl("^data\\.", layers)))
    stop("A single joined normalized data layer is required. NormalizeData/JoinLayers before benchmarking.")
  if (length(unique(SeuratObject::Idents(seu))) < 2L) stop("At least two active identities are required.")
  if (!is.list(marker_args) || (length(marker_args) && (is.null(names(marker_args)) ||
      any(!nzchar(names(marker_args))) || anyDuplicated(names(marker_args))))) stop("marker_args must be a uniquely named list.")
  reserved <- c("object", "assay", "slot", "only.pos", "verbose")
  if (any(names(marker_args) %in% reserved)) stop("Cannot override object, assay, slot, only.pos or verbose.")
  args <- utils::modifyList(list(test.use = "wilcox"), marker_args)
  out_dir <- .sb_empty_dir(out_dir)
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  schedule <- .sb_with_seed(seed, do.call(rbind, lapply(seq_len(repeats), function(r)
    data.frame(Workers = if (randomize) sample(workers, length(workers)) else workers,
               Replicate = r))))
  utils::write.csv(schedule, file.path(out_dir, "schedule.csv"), row.names = FALSE)
  writeLines(c("scBenchR v1: fresh run (not the historical manuscript experiment)",
               paste("Dataset:", dataset), paste("Assay:", assay), paste("Seed:", seed),
               paste("Cells:", ncol(seu)), paste("Features:", nrow(seu[[assay]])),
               paste("Active identities:", length(unique(SeuratObject::Idents(seu)))),
               paste("Available logical cores:", parallelly::availableCores()),
               paste("presto installed:", "presto" %in% rownames(utils::installed.packages())),
               "Plan selection, input preparation and output hashing are outside the timed call.",
               "No aggregate memory measurement is made by this interface.",
               utils::capture.output(dput(args)), utils::capture.output(utils::sessionInfo()),
               utils::capture.output(Sys.info())), file.path(out_dir, "sessionInfo.txt"))
  rows <- vector("list", nrow(schedule))
  for (i in seq_len(nrow(schedule))) {
    w <- schedule$Workers[i]; r <- schedule$Replicate[i]
    warnings_seen <- character(); runtime <- NA_real_; m <- NULL; err <- ""; hashes <- c(full = NA_character_, top = NA_character_)
    status <- tryCatch({
      if (w == 1L) future::plan(future::sequential) else future::plan(future::multisession, workers = w)
      m <- .sb_with_seed(seed, {
        t0 <- proc.time()[["elapsed"]]
        value <- withCallingHandlers(do.call(Seurat::FindAllMarkers,
          c(list(object = seu, assay = assay, only.pos = TRUE, verbose = FALSE), args)),
          warning = function(cnd) { warnings_seen <<- c(warnings_seen, conditionMessage(cnd)); invokeRestart("muffleWarning") })
        runtime <- proc.time()[["elapsed"]] - t0
        value
      })
      if (!is.finite(runtime) || runtime <= 0) stop("Nonpositive timing; workload too short for timer resolution.")
      hashes <- .sb_marker_hashes(m, top_n)
      if (save_markers) saveRDS(m, file.path(out_dir, sprintf("markers_w%d_r%d.rds", w, r)))
      "SUCCESS"
    }, error = function(e) {err <<- conditionMessage(e); "ERROR"})
    rows[[i]] <- data.frame(Dataset = dataset, Workers = w, Replicate = r, Status = status,
      Runtime_seconds = runtime, Marker_rows = if (is.null(m)) NA_integer_ else nrow(m),
      Significant_marker_rows = if (is.null(m) || !"p_val_adj" %in% names(m)) NA_integer_ else sum(m$p_val_adj < .05, na.rm = TRUE),
      Full_marker_hash_v1 = hashes[["full"]], Top_marker_hash_v1 = hashes[["top"]],
      Warnings = paste(unique(warnings_seen), collapse = " | "), Error = err, stringsAsFactors = FALSE)
    utils::write.csv(do.call(rbind, rows[seq_len(i)]), file.path(out_dir, "raw_runs.csv"), row.names = FALSE, na = "")
    message(sprintf("%s | workers=%d | repetition=%d | %s", dataset, w, r, status))
    rm(m); invisible(gc())
  }
  raw <- do.call(rbind, rows)
  summary <- scbenchr_summarise_v1(raw, expected_repeats = repeats, seed = seed)
  stats <- scbenchr_compare_v1(raw, expected_repeats = repeats)
  choice <- scbenchr_recommend_v1(summary)
  utils::write.csv(summary, file.path(out_dir, "runtime_summary.csv"), row.names = FALSE)
  utils::write.csv(stats, file.path(out_dir, "worker_tests.csv"), row.names = FALSE)
  utils::write.csv(choice, file.path(out_dir, "worker_recommendations.csv"), row.names = FALSE)
  invisible(list(raw = raw, summary = summary, tests = stats, recommendations = choice, out_dir = out_dir))
}
