\name{scbenchr_benchmark_v1}
\alias{scbenchr_benchmark_v1}
\title{Repeated marker-detection benchmark}
\usage{
scbenchr_benchmark_v1(seu, workers = c(1L, 2L, 4L), repeats = 5L,
  out_dir, dataset = "dataset", assay = "RNA", seed = 2026L,
  randomize = TRUE, top_n = 20L, save_markers = FALSE,
  allow_oversubscribe = FALSE, marker_args = list())
}
\arguments{
  \item{seu}{Prepared Seurat v5 object with joined normalized assay and active cluster identities.}
  \item{workers}{Positive integer worker grid including 1.}
  \item{repeats}{Technical repetitions per worker setting.}
  \item{out_dir}{New or empty output directory.}
  \item{dataset}{Dataset label.}
  \item{assay}{Assay to analyze.}
  \item{seed}{Seed for order and marker calls.}
  \item{randomize}{Shuffle worker order within repetitions.}
  \item{top_n}{Number of ranked genes per cluster for signature.}
  \item{save_markers}{Save complete marker tables as RDS.}
  \item{allow_oversubscribe}{Explicitly permit more workers than detected logical cores.}
  \item{marker_args}{Named list of additional FindAllMarkers arguments, excluding reserved object, assay, slot, only.pos and verbose.}
}
\description{Repeated marker-detection benchmark.}
\details{Plan setup is outside the timer. Errors and warnings are recorded; the previous future plan is restored. Full-table signatures are exact same-environment comparisons. No total RAM measurement.}
\value{Returns invisibly a list of raw records, summary, tests, recommendations and output directory.}
\examples{
\dontrun{
seu <- readRDS("prepared.rds")
scbenchr_benchmark_v1(seu, c(1, 2), 5, tempfile("benchmark_"))
}
}
