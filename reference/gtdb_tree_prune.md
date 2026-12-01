# Prune a GTDB tree to the genomes in your data

Keeps only the tips of `tree` whose accessions are in `keep`, for
example the genomes sylph detected in a cohort, so the tree can be
plotted and its covariance matrix computed.

## Usage

``` r
gtdb_tree_prune(
  tree,
  keep,
  accession = "accession",
  collapse_singles = TRUE,
  quiet = FALSE
)
```

## Arguments

- tree:

  A GTDB tree from
  [`gtdb_tree_read()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_read.md).

- keep:

  The genomes to keep: a character vector of accessions (with or without
  the `RS_`/`GB_` prefix), or a data frame with them in the `accession`
  column, such as the output of
  [`sylph2lab::sylph_aggregate()`](https://bjklab.github.io/sylph2lab/reference/sylph_aggregate.html)
  or a table of model estimates.

- accession:

  Column of `keep` holding the accessions, when `keep` is a data frame.

- collapse_singles:

  If `TRUE` (the default), remove internal nodes left with one child,
  keeping their clade names as described above.

- quiet:

  If `TRUE`, no message about how many tips were kept.

## Value

The pruned tree.

## Details

Pruning leaves internal nodes with a single child, which are removed
(`collapse_singles = TRUE`). GTDB names clades on internal nodes, and a
removed node often carries one, e.g. the only remaining genus of a
family. Before removing such a node, its taxa are moved to its child, so
the pruned tree keeps every GTDB clade name that still has an internal
node (`"o__Enterobacterales; f__Enterobacteriaceae"`). Names on a node
whose only remaining descendant is a single tip (e.g. a genus with one
genome in your data) are kept in the tree's `tip.taxa` element, a
character vector parallel to `tip.label`, which
[`gtdb_tip_taxonomy()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tip_taxonomy.md)
reads.

Accessions in `keep` that are not tips of `tree` are reported with a
warning. Usually they come from a different GTDB release from the tree,
or from the other domain's tree: read both the `bac120` and the `ar53`
trees (see
[`gtdb_tree_read()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_read.md)).

## See also

[`gtdb_tip_taxonomy()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tip_taxonomy.md),
[`gtdb_tree_vcv()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_vcv.md),
[`gtdb_tree_plot()`](https://bjklab.github.io/gtdb3h/reference/gtdb_tree_plot.md)

## Examples

``` r
tree <- gtdb_tree_read(gtdb_example("tree"))
detections <- read.csv(gtdb_example("detections"))

# the genomes detected in the stool swabs only
stool <- detections[detections$isolation_source == "Stool Swab", ]
stool_tree <- gtdb_tree_prune(tree, stool)
#> Kept 457 of 560 tips.
stool_tree
#> 
#> Phylogenetic tree with 457 tips and 456 internal nodes.
#> 
#> Tip labels:
#>   GCF_037023725.1, GCF_001457615.1, GCF_001598695.1, GCF_002925905.1, GCF_000742135.1, GCF_000828055.2, ...
#> Node labels:
#>   , 7:d__Bacteria, 1, 0, 100:p__Pseudomonadota, 97:c__Gammaproteobacteria, ...
#> 
#> Rooted; includes branch length(s).
```
