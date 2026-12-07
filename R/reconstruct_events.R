#' Reconstruction of Ancestral State Changes, Summarised by Gains and Losses
#'
#' @param tree A phylogenetic tree of class \code{phylo}.
#' @param genes_matrix A binary gene presence/absence matrix.
#' @param tree_id Optional identifier for the tree.
#' @param resolve_ambiguous How ambiguous ancestral states should be handled: \code{"ignore"} excludes ambiguous states from gain/loss inference, \code{"absent"} treats ambiguous states as absent, and \code{"present"} treats ambiguous states as present.
#'
#' @return A list containing \code{gains}, \code{losses}, \code{events}, \code{node_states}, \code{node_ambiguous}, and \code{ancestral_states}.
#' @export
reconstruct_events <- function(tree,
                               genes_matrix,
                               tree_id = NULL,
                               resolve_ambiguous = "ignore") {
  if (length(resolve_ambiguous) != 1 || !resolve_ambiguous %in% c("ignore",
                                                  "absent",
                                                  "present")) {
    stop(cli::cli_alert_danger("`resolve_ambiguous` must be one of: 'ignore', 'absent', or 'present'."))
  }

  if(!is.matrix(genes_matrix)) {
    stop(cli::cli_alert_danger("WARNING: genes_matrix must be in matrix format to reconstruct events!"))
  }

  if(max(genes_matrix) > 1){
    cli::cli_alert_warning("Matrix has values greater than 1. This may skew data.")
  }

  gene_data <- phangorn::phyDat(genes_matrix,
                                type = "USER",
                                levels = c(0,
                                           1))

  anc <- phangorn::ancestral.pars(tree,
                                  gene_data,
                                  type = "MPR")

  pattern_states <- sapply(anc, function(x) {
    apply(x, 1, function(p) {
      if (p[1] == p[2]) {
        switch(resolve_ambiguous,
               "absent" = 0,
               "present" = 1,
               "ignore" = NA_real_)
        } else {
          which.max(p) - 1
          }
      })
  })

  patternnode_ambiguous <- sapply(anc, function(x){
    apply(x, 1, function(p) p[1] == p[2])
  })

  idx <- attr(gene_data,
              "index")

  node_states <- pattern_states[idx,
                                ,
                                drop = FALSE]
  nodenode_ambiguous <- patternnode_ambiguous[idx,
                                      ,
                                      drop = FALSE]

  rownames(node_states) <- colnames(genes_matrix)
  colnames(node_states) <- seq_along(anc)

  gains <- do.call(rbind,
                   lapply(seq_len(nrow(tree$edge)),
                          function(i) {
                            parent <- tree$edge[i,
                                                1]
                            child  <- tree$edge[i,
                                                2]
                            p_state <- node_states[,
                                                   as.character(parent)]
                            c_state <- node_states[,
                                                   as.character(child)]
                            gained_genes_matrix <- rownames(node_states)[which(p_state == 0 & c_state == 1)]
                            if (length(gained_genes_matrix)) {
                              data.frame(node = child,
                                         gene = gained_genes_matrix,
                                         event = "Gain")
                            }
                          }))

  losses <- do.call(rbind,
                    lapply(seq_len(nrow(tree$edge)),
                           function(i) {
                             parent <- tree$edge[i,
                                                 1]
                             child  <- tree$edge[i,
                                                 2]
                             p_state <- node_states[,
                                                    as.character(parent)]
                             c_state <- node_states[,
                                                    as.character(child)]
                             lost_genes_matrix <- rownames(node_states)[which(p_state == 1 & c_state == 0)]
                             if (length(lost_genes_matrix)) {
                               data.frame(node  = child,
                                          gene  = lost_genes_matrix,
                                          event = "Loss")
                               }
                             }))


  if (is.null(gains)) {
    gains <- data.frame(node = integer(),
                        gene = character(),
                        event = character())
  }

  if (is.null(losses)) {
    losses <- data.frame(node = integer(),
                         gene = character(),
                         event = character())
  }

  all_events <- dplyr::bind_rows(gains,
                                 losses)

  if (!is.null(tree_id)) {
      all_events <- dplyr::mutate(all_events,
                                  tree = tree_id,
                                  .before = 1)
      }

  list(gains = gains,
       losses = losses,
       events = all_events,
       node_states = node_states,
       nodenode_ambiguous = nodenode_ambiguous,
       ancestral_states = anc)
  }
