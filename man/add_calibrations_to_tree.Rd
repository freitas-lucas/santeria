\name{add_calibrations_to_tree}
\alias{add_calibrations_to_tree}
\title{Add calibrations to a tree}
\usage{
add_calibrations_to_tree(input_tree, calibration_table)
}
\arguments{
\item{input_tree}{An object of class \code{phylo}.}

\item{calibration_table}{A data frame with calibration definitions.}
}
\value{
A calibrated \code{phylo} object.
}
\description{
Adds PAML MCMCtree calibration labels to internal nodes.
}
\details{
Calibrations can target nodes directly with a \code{node} column or indirectly
through \code{species_A} and \code{species_B}, in which case the MRCA is used.
The input tree is cleaned with \code{\link{clean_tree}} before labels are
added.
}
