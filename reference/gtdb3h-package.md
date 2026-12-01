# gtdb3h: plot taxon-level results on the GTDB phylogeny

gtdb3h draws tree figures for metagenomic studies profiled with
[sylph](https://github.com/bluenote-1577/sylph) against the Genome
Taxonomy Database (GTDB), picking up where
[sylph2lab](https://github.com/bjklab/sylph2lab) (`sylph_aggregate()`)
leaves off. It does not fit models: it prepares the tree for a
phylogenetic model fitted elsewhere, and plots that model's taxon-level
output. Its core functions are:

- [`gtdb_tree_download()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_download.md),
  [`gtdb_tree_read()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_read.md):

  get and read the GTDB bacterial and archaeal trees of the release the
  sylph database was built from.

- [`gtdb_tree_prune()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_prune.md):

  keep only the genomes in your data, keeping GTDB clade names.

- [`gtdb_tree_vcv()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_vcv.md):

  the phylogenetic correlation matrix, for a phylogenetic random effect
  in a model.

- [`gtdb_summarise_draws()`](https://bjklab.github.io/gtdb3h/reference/gtdb_summarise_draws.md):

  one row per taxon from a model's posterior draws.

- [`gtdb_tree_plot()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_plot.md):

  the tree with tips filled by a taxon-level estimate, highlighting and
  labelling taxa above or below a threshold.

## Details

An example tree (GTDB release 232, pruned to the 560 genomes sylph
detected in the 'sylph2lab' example profiles), those detections, and
simulated posterior draws are installed with the package; see
[`gtdb_example()`](https://bjklab.github.io/gtdb3h/reference/gtdb_example.md).

## See also

Useful links:

- <https://bjklab.github.io/gtdb3h/>

- <https://github.com/bjklab/gtdb3h>

- Report bugs at <https://github.com/bjklab/gtdb3h/issues>

## Author

**Maintainer**: Brendan J. Kelly <brendank@upenn.edu>

Authors:

- Brendan J. Kelly <brendank@upenn.edu>
