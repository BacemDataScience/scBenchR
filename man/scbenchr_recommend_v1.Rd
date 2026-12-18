\name{scbenchr_recommend_v1}
\alias{scbenchr_recommend_v1}
\title{Choose empirical worker settings}
\usage{
scbenchr_recommend_v1(summary, tolerance = 0.05)
}
\arguments{
  \item{summary}{Summary data frame from scbenchr_summarise_v1.}
  \item{tolerance}{Fraction above the fastest median allowed for a near-fastest setting.}
}
\description{Choose empirical worker settings.}
\details{Returns no recommendation for incomplete observed designs. Does not claim statistical equivalence or a universal optimum.}
\value{A data frame of fastest and smallest near-fastest tested settings.}
\examples{
scbenchr_recommend_v1(scbenchr_summarise_v1(scbenchr_study_data("pdac"), 5))
}
