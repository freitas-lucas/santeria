\name{clean_tree}
\alias{clean_tree}
\title{Clean a tree for MCMCtree calibration labels}
\usage{
clean_tree(input_tree)
}
\arguments{
\item{input_tree}{An object of class \code{phylo}.}
}
\value{
A cleaned \code{phylo} object.
}
\description{
Removes support values, node and branch labels, branch lengths, root-edge
information, other optional annotations, and internal nodes with a single
descendant. The returned tree contains only its topology and tip labels.
}
