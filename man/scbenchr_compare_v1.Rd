\name{scbenchr_compare_v1}
\alias{scbenchr_compare_v1}
\title{Exploratory worker comparisons}
\usage{
scbenchr_compare_v1(raw, expected_repeats = NULL)
}
\arguments{
  \item{raw}{Raw run data frame.}
  \item{expected_repeats}{Expected repetition count, or NULL to infer it.}
}
\description{Exploratory worker comparisons.}
\details{Exploratory technical-repeat comparisons; skips incomplete designs. Pairwise tests use asymptotic two-sided p-values.}
\value{A data frame of Kruskal-Wallis and pairwise Wilcoxon rank-sum tests with BH adjustment.}
\examples{
scbenchr_compare_v1(scbenchr_study_data("pdac"), 5)
}
