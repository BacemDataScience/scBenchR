\name{scbenchr_summarise_v1}
\alias{scbenchr_summarise_v1}
\title{Summarize observed benchmark runs}
\usage{
scbenchr_summarise_v1(raw, expected_repeats = NULL, seed = 2026L, B = 10000L)
}
\arguments{
  \item{raw}{Data frame with Dataset, Workers, Replicate, Status and Runtime_seconds.}
  \item{expected_repeats}{Expected repetitions per worker. NULL infers the maximum replicate ID per dataset.}
  \item{seed}{Seed for Monte Carlo resampling.}
  \item{B}{Number of bootstrap resamples when there are more than five observations.}
}
\description{Summarize observed benchmark runs.}
\details{Exact percentile bootstrap for up to five successes; seeded Monte Carlo otherwise. Speedup requires a complete one-worker baseline.}
\value{A data frame with per-configuration summary and completeness diagnostics.}
\examples{
scbenchr_summarise_v1(scbenchr_study_data("pdac"), 5)
}
