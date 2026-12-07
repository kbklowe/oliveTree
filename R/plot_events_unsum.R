#' Visualisation of Unsummarised Genetic Changes on a Phylogenetic Tree
#'
#' @param tree A phylogenetic tree of class \code{phylo}.
#' @param events Output from \code{reconstruct_events()}.
#' @param type_colour Logical; should node labels be coloured by event type? If \code{TRUE}, gains are coloured green and losses red. If \code{FALSE}, all labels use \code{tree_colour}. Defaults to \code{FALSE}.
#' @param line_size Line width of tree branches and annotation borders. Default is \code{0.5}.
#' @param text_size Font size of annotation labels and legend text. Default is \code{3}.
#' @param tree_colour Colour of tree branches and annotation labels when \code{type_colour = FALSE}. Default is \code{"black"}.
#'
#' @return A \code{ggplot} object.
#'
#' @export

plot_events_unsum <- function(tree,
                              events,
                              type_colour = FALSE,
                              line_size = NULL,
                              text_size = NULL,
                              tree_colour = "black") {

  events_per_node <- events |>
    dplyr::group_by(node) |>
    dplyr::tally(sort = TRUE)

  if (max(events_per_node$n) > 1) {
    stop(
      cli::cli_alert_danger(
        "WARNING: More than one event per node. Summarise into one per node, or use plot_events() to display count per node."
      )
    )
  }

  if (is.null(line_size)) {
    line_size <- 0.5
  }

  if (is.null(text_size)) {
    text_size <- 3
  }

  base_tree <- ggtree::ggtree(
    tree,
    linewidth = line_size,
    colour = tree_colour
  )

  tree_data <- base_tree$data

  node_x <- tree_data |>
    dplyr::as_tibble() |>
    dplyr::select(node, x)

  node_y <- tree_data |>
    dplyr::as_tibble() |>
    dplyr::select(node, y)

  edge_df <- as.data.frame(tree$edge) |>
    dplyr::rename(
      parent = V1,
      node = V2
    )

  plot_df <- events |>
    dplyr::left_join(edge_df, by = "node") |>
    dplyr::left_join(
      dplyr::rename(node_x, parent_x = x),
      by = c("parent" = "node")
    ) |>
    dplyr::left_join(
      dplyr::rename(node_x, child_x = x),
      by = "node"
    ) |>
    dplyr::left_join(node_y, by = "node") |>
    dplyr::mutate(
      label_x = (parent_x + child_x) / 2
    )

  if (type_colour) {
    p <- base_tree +
      ggrepel::geom_label_repel(
        data = plot_df,
        ggplot2::aes(
          x = label_x,
          y = y,
          label = gene,
          colour = event
        ),
        size = text_size,
        linewidth = line_size,
        fill = "white",
        direction = "y",
        force = 0,
        box.padding = 0,
        point.padding = 0,
        segment.size = 0.3,
        max.overlaps = 0,
        na.rm = TRUE
      ) +
      ggplot2::scale_colour_manual(
        values = c(
          Gain = "green4",
          Loss = "red"
        ),
        name = "Event"
      ) +
      ggplot2::theme(
        legend.text = ggplot2::element_text(size = text_size * 3.5),
        legend.title = ggplot2::element_text(size = text_size * 4.5),
        legend.key.spacing.y = ggplot2::unit(line_size / 4, "lines")
      )

  } else {
    p <- base_tree +
      ggrepel::geom_label_repel(
        data = plot_df,
        ggplot2::aes(
          x = label_x,
          y = y,
          label = gene
        ),
        colour = tree_colour,
        size = text_size,
        linewidth = line_size,
        fill = "white",
        direction = "y",
        force = 0,
        box.padding = 0,
        point.padding = 0,
        segment.size = 0.3,
        max.overlaps = 0,
        na.rm = TRUE
      )
  }

  return(p)
}
