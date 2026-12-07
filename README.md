# oliveTree

An R package for reconstructing ancestral gene gain and loss events from binary presence/absence matrices and visualising evolutionary events on phylogenetic trees.

## Installation

```r
install.packages("remotes")

remotes::install_github("kbklowe/oliveTree")
```

## Features

- Reconstruct ancestral states using maximum parsimony
- Infer gene gain and loss events
- Handle ambiguous ancestral states
- Visualise gain and loss events on phylogenetic trees

## Example

```r
results <- reconstruct_events(
  tree = tree,
  genes_matrix = genes_matrix,
  tree_id = NULL,
  resolve_ambiguous = "ignore"
)
```

This returns a list containing:

- `gains`: inferred gene gain events
- `losses`: inferred gene loss events
- `events`: combined gain and loss events
- `node_states`: inferred ancestral states at each node
- `node_ambiguous`: logical matrix identifying ambiguous ancestral states
- `ancestral_states`: original output from `phangorn::ancestral.pars()`

### Summarised events

```r
plot_events(
  tree,
  results$events,
  line_size = NULL,
  text_size = NULL,
  tree_colour = "black"
)
```

![plot_events Example Output](man/figures/plot_events_example.png)

If there is only one event per node, users will be prompted to consider `plot_events_unsum()`.

### Individual events

```r
plot_events_unsum(
  tree,
  results$events,
  type_colour = TRUE,
  line_size = NULL,
  text_size = NULL,
  tree_colour = "black"
)
```
![plot_events_unsum Example Output](man/figures/plot_events_unsum_example.png)

## License

Released under the GNU General Public License v3.0 (GPL-3).
