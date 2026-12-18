\name{scbenchr_report_v1}
\alias{scbenchr_report_v1}
\title{Export diagnostic summary and PDF}
\usage{
scbenchr_report_v1(summary, out_dir, tolerance = 0.05)
}
\arguments{
  \item{summary}{Summary from scbenchr_summarise_v1.}
  \item{out_dir}{New or empty output directory.}
  \item{tolerance}{Near-fastest relative tolerance.}
}
\description{Export diagnostic summary and PDF.}
\details{Writes CSV tables and a multipage diagnostic PDF using the observed complete configurations.}
\value{Invisibly returns summary, recommendations and directory.}
\examples{
scbenchr_report_v1(scbenchr_summarise_v1(scbenchr_study_data("pdac"), 5), tempfile("report_"))
}
