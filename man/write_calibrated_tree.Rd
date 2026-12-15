\name{write_calibrated_tree}
\alias{write_calibrated_tree}
\title{Write a calibrated tree for MCMCtree}
\usage{
write_calibrated_tree(input_tree, file = "", nspecies = ape::Ntip(input_tree), ntree = 1)
}
\arguments{
\item{input_tree}{An object of class \code{phylo}.}

\item{file}{Output file path, or \code{""} to return the string.}

\item{nspecies}{Number of species to write in the first line.}

\item{ntree}{Number of trees to write in the first line.}
}
\value{
The written string, invisibly when \code{file} is supplied.
}
\description{
Writes a calibrated tree in the format expected by PAML MCMCtree. Writing
stops with an error if the root does not have a valid MCMCtree calibration.
}
