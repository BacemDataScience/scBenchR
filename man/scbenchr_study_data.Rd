\name{scbenchr_study_data}
\alias{scbenchr_study_data}
\title{Access real historical benchmark data}
\usage{
scbenchr_study_data(dataset = c("pdac", "pbmc68k", "pbmc68k_tests", "pbmc68k_qc"))
}
\arguments{
  \item{dataset}{Select observed primary raw runs, PBMC aggregate, PBMC tests or QC summary.}
}
\description{Access real historical benchmark data.}
\details{The primary data contain 75 observed runs; PBMC data are aggregates and not reconstructed raw repetitions. See the bundled PROVENANCE.txt.}
\value{A data frame read from bundled CSV data.}
\examples{
head(scbenchr_study_data("pdac"))
}
