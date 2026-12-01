# Package index

## Get the GTDB trees

Download and read the GTDB bacterial and archaeal reference trees of the
release your sylph database was built from.

- [`gtdb_tree_url()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_url.md)
  : URLs of the GTDB reference trees
- [`gtdb_tree_download()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_download.md)
  : Download the GTDB reference trees
- [`gtdb_tree_read()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_read.md)
  : Read GTDB reference trees
- [`gtdb_tree_combine()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_combine.md)
  : Join GTDB trees into one
- [`gtdb_node_labels()`](https://bjklab.github.io/gtdb3h/reference/gtdb_node_labels.md)
  : Split GTDB node labels into support and taxa

## Prepare the tree

Keep only the genomes in your data, read their GTDB lineage from the
tree, and build the phylogenetic correlation matrix for a model.

- [`gtdb_tree_prune()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_prune.md)
  : Prune a GTDB tree to the genomes in your data
- [`gtdb_tip_taxonomy()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tip_taxonomy.md)
  : GTDB taxonomy of each tip, from the tree's clade names
- [`gtdb_tree_vcv()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_vcv.md)
  : Phylogenetic covariance matrix of a tree

## Plot model output on the tree

Summarise posterior draws per taxon and draw them on the tree,
highlighting the taxa above or below a threshold.

- [`gtdb_summarise_draws()`](https://bjklab.github.io/gtdb3h/reference/gtdb_summarise_draws.md)
  : Summarise posterior draws per taxon
- [`gtdb_tree_plot()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_plot.md)
  : Plot taxon-level estimates on the GTDB tree
- [`gtdb_tree_graph()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_graph.md)
  : Join taxon-level data to a GTDB tree, as a graph

## Example data

The GTDB r232 trees pruned to the sylph2lab example genomes, those
detections, and simulated posterior draws.

- [`gtdb_example()`](https://bjklab.github.io/gtdb3h/reference/gtdb_example.md)
  : Paths to the example data installed with gtdb3h

## Package

- [`gtdb3h`](https://bjklab.github.io/gtdb3h/reference/gtdb3h-package.md)
  [`gtdb3h-package`](https://bjklab.github.io/gtdb3h/reference/gtdb3h-package.md)
  : gtdb3h: plot taxon-level results on the GTDB phylogeny
