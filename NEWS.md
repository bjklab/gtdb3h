# gtdb3h 0.1.1

* The pkgdown website, <https://bjklab.github.io/gtdb3h/>, is public and
  checked: the GitHub Actions workflow builds it without warnings and
  deploys it to the `gh-pages` branch, and every page, including the three
  articles and all 14 figures, loads with no errors or warnings in the
  rendered output.
* The GitHub repository now has a description and links to the website.

# gtdb3h 0.1.0

* First version. Tree figures for sylph profiles against GTDB, with:
  * `gtdb_tree_url()`, `gtdb_tree_download()` and `gtdb_tree_read()` to get
    and read the GTDB bacterial (`bac120`) and archaeal (`ar53`) trees of a
    release, removing the `RS_`/`GB_` accession prefixes and joining the two
    domains with `gtdb_tree_combine()`; `gtdb_node_labels()` splits GTDB's
    `support:taxa` node labels.
  * `gtdb_tree_prune()` to keep the genomes in your data while keeping GTDB
    clade names, `gtdb_tip_taxonomy()` to read each tip's lineage from the
    tree, and `gtdb_tree_vcv()` for the phylogenetic correlation matrix of
    a model fitted elsewhere.
  * `gtdb_summarise_draws()` to reduce posterior draws to one row per taxon,
    and `gtdb_tree_plot()` to draw them on an unrooted, rectangular or
    circular tree, highlighting and labelling taxa above or below a
    threshold (by estimate or credible interval) and naming GTDB clades.
    `gtdb_tree_graph()` returns the underlying graph for custom ggraph
    figures.
* Example data (`gtdb_example()`): the GTDB r232 trees pruned to the 560
  genomes in the sylph2lab example profiles, those detections, and
  simulated posterior draws.
* Three vignettes and a pkgdown site.
