\name{reconstruct_events
}

\title{Reconstruction of Ancestral State Changes, Summarised by Gains and Losses
}

\description{Reconstructs events as per phylogenetic tree using phangorn, and allocates these changes to the node in which they occur. Note that this is designed for where only one change occurs per node.
}

\usage{
  reconstruct_events(
    tree,
    events,
    tree_id = NULL,
    ambiguous = "ignore")
  }

\arguments{
  \item{tree}{A phylogenetic tree object}
  \item{events}{A presence-absence matrix of events present in all samples, where 1 is present and 0 is absent}
  \item{tree_id}{An optional field to include a tree_id column in the events output. Useful for where multiple trees are being analysed}
  \item{ambiguous}{How ambiguous genes should be handled. \code{"ignore"} excludes ambiguous genes from the analysis, \code{"absent"} treats ambiguous genes as absent, and \code{"present"} treats ambiguous genes as present.}
  }

\value{
  \item{gains}{A list of gained genes and the nodes at which they occur}
  \item{losses}{A list of lost genes and the nodes at which they occur}
  \item{events}{A list of all gained and lost genes and the nodes at which they occur}
  \item{node_states}{Simplified binary matrix of inferred gene presence/absence at each node}
  \item{ancestral_states}{Raw phangorn::ancestral.pars() output containing all reconstructed states and ambiguities}
  }

\references{Schliep, K. P. (2011). "phangorn: phylogenetic analysis in R." Bioinformatics 27(4): 592-593.
  }

\seealso{
  \code{
    \link{plot_events}
  \code{
    \link{plot_events_unsum}}
  }
