#' Visualisation of Genetic Changes on a Phylogenetic Tree, Summarised by Gains and Losses
#'
#' @param tree A phylogenetic tree of class \code{phylo}.
#' @param events Output from \code{reconstruct_events()}.
#' @param line_size Line width of tree branches and annotation borders. Default is \code{0.5}.
#' @param text_size Font size of annotation labels and legend text. Default is \code{3}.
#' @param tree_colour Colour of tree branches. Default is \code{"black"}.
#'
#' @return A \code{ggplot} object.
#' @export
plot_events <- function(tree,
                        events,
                        line_size = NULL,
                        text_size = NULL,
                        tree_colour = "black") {

  events_per_node <- events |>
    dplyr::group_by(node) |>
    dplyr::tally(sort = TRUE)

  if(max(events_per_node$n) == 1) {
    cli::cli_alert_warning("Only one event per node, consider using plot_events_unsum().")
  }

  if(is.null(line_size)) {
    line_size = 0.5
  }
  if(is.null(text_size)) {
    text_size = 3
  }

  base_tree <- ggtree::ggtree(tree,
                              linewidth = line_size,
                              colour = tree_colour)

  tree_data <- base_tree$data

  node_x <- tree_data |>
    dplyr::as_tibble() |>
    dplyr::select(node,
                  x)

  node_y <- tree_data |>
    dplyr::as_tibble() |>
    dplyr::select(node,
                  y)

  edge_df <- as.data.frame(tree$edge) |>
    dplyr::rename(parent = V1,
                  node = V2)

  counts_df <- events |>
    dplyr::mutate(event = factor(event, levels = c("Gain", "Loss"))) |>
    dplyr::count(node,
                 event,
                 name = "n") |>
    tidyr::pivot_wider(names_from = event,
                       values_from = n,
                       values_fill = NA,
                       names_expand = TRUE) |>
    dplyr::rename(gain_n = Gain,
                  loss_n = Loss)

  plot_df <- counts_df |>
    dplyr::left_join(edge_df,
                     by = "node") |>
    dplyr::left_join(dplyr::rename(node_x,
                                   parent_x = x),
                     by = c("parent" = "node")) |>
    dplyr::left_join(dplyr::rename(node_x,
                                   child_x = x),
                     by = "node") |>
    dplyr::left_join(node_y,
                     by = "node") |>
    dplyr::mutate(label_x  = (parent_x + child_x) / 2,
                  has_gain = !is.na(gain_n),
                  has_loss = !is.na(loss_n))

  both_df <- dplyr::filter(plot_df,
                           has_gain & has_loss) |>
    dplyr::mutate(combined_label = paste0("<span style='color:green4'>",
                                          gain_n,
                                          "</span>;",
                                          "<span style='color:red'>",
                                          loss_n,
                                          "</span>"))

  gain_only_df <- dplyr::filter(plot_df,
                                has_gain & !has_loss)
  loss_only_df <- dplyr::filter(plot_df,
                                !has_gain & has_loss)

  base_tree +
    ggrepel::geom_label_repel(data = gain_only_df,
                              ggplot2::aes(x = label_x,
                                           y = y,
                                           label = gain_n,
                                           colour = "Gain"),
                              size = text_size,
                              linewidth = line_size,
                              direction = "y",
                              force = 0,
                              box.padding = 0,
                              point.padding = 0,
                              segment.size = 0.3,
                              max.overlaps = 0,
                              na.rm = TRUE) +
    ggrepel::geom_label_repel(data = loss_only_df,
                              ggplot2::aes(x = label_x,
                                           y = y,
                                           label = loss_n,
                                           colour = "Loss"),
                              size = text_size,
                              linewidth = line_size,
                              direction = "y",
                              force = 0,
                              box.padding = 0,
                              point.padding = 0,
                              segment.size = 0.3,
                              max.overlaps = 0,
                              na.rm = TRUE) +
    ggtext::geom_richtext(data = both_df,
                          ggplot2::aes(x = label_x,
                                       y = y,
                                       label = combined_label),
                          label.padding = grid::unit(rep(0.15,
                                                         4),
                                                     "lines"),
                          size = text_size,
                          label.size = line_size) +
    ggplot2::scale_colour_manual(values = c(Gain = "green4",
                                            Loss = "red"),
                                 name = "Event",
                                 limits = c("Gain",
                                            "Loss")) +
    ggplot2::theme(legend.text = ggplot2::element_text(size = text_size*3.5),
                   legend.title = ggplot2::element_text(size = text_size*4.5),
                   legend.key.spacing.y = ggplot2::unit(line_size/4,
                                                        "lines"))
  return(p)
  }

