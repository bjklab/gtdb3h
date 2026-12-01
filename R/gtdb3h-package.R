#' gtdb3h: plot taxon-level results on the GTDB phylogeny
#'
#' gtdb3h draws tree figures for metagenomic studies profiled with
#' [sylph](https://github.com/bluenote-1577/sylph) against the Genome
#' Taxonomy Database (GTDB), picking up where
#' [sylph2lab](https://github.com/bjklab/sylph2lab) (`sylph_aggregate()`)
#' leaves off. It does not fit models: it prepares the tree for a
#' phylogenetic model fitted elsewhere, and plots that model's taxon-level
#' output. Its core functions are:
#' \describe{
#'   \item{[gtdb_tree_download()], [gtdb_tree_read()]}{get and read the GTDB
#'     bacterial and archaeal trees of the release the sylph database was
#'     built from.}
#'   \item{[gtdb_tree_prune()]}{keep only the genomes in your data, keeping
#'     GTDB clade names.}
#'   \item{[gtdb_tree_vcv()]}{the phylogenetic correlation matrix, for a
#'     phylogenetic random effect in a model.}
#'   \item{[gtdb_summarise_draws()]}{one row per taxon from a model's
#'     posterior draws.}
#'   \item{[gtdb_tree_plot()]}{the tree with tips filled by a taxon-level
#'     estimate, highlighting and labelling taxa above or below a
#'     threshold.}
#' }
#'
#' An example tree (GTDB release 232, pruned to the 560 genomes sylph
#' detected in the 'sylph2lab' example profiles), those detections, and
#' simulated posterior draws are installed with the package; see
#' [gtdb_example()].
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom rlang .data %||%
NULL

#' Paths to the example data installed with gtdb3h
#'
#' \describe{
#'   \item{`"tree"`}{The GTDB release 232 bacterial (`bac120_r232.tree`) and
#'     archaeal (`ar53_r232.tree`) trees, from
#'     <https://data.gtdb.ecogenomic.org/releases/release232/232.0/>, pruned
#'     to the 560 genomes (559 bacterial, 1 archaeal) detected in the
#'     example profiles of the sylph2lab package (18 SRA runs of BioProject
#'     [PRJNA1556220](https://www.ncbi.nlm.nih.gov/sra/PRJNA1556220),
#'     profiled against the GTDB r232 sylph database). They keep the format
#'     of the full files (`RS_`/`GB_` tip prefixes, quoted
#'     `support:taxon` node labels), so they stand in for them in examples.
#'     The internal nodes left with one child by pruning are kept, so the
#'     files hold every GTDB clade name above the genomes;
#'     [gtdb_tree_read()] removes those nodes, keeping the names.}
#'   \item{`"detections"`}{A CSV with one row per sample and detected genome,
#'     from `sylph2lab::sylph_aggregate()` with the run table and GTDB
#'     taxonomy: `sample_id`, `accession`, the GTDB ranks `domain` to
#'     `species`, `taxonomic_abundance`, `host_subject_id`,
#'     `isolation_source` and `collection_date`.}
#'   \item{`"draws"`}{A gzip-compressed CSV of **simulated** posterior
#'     draws: 100 draws (`.draw`) of a taxon-level quantity (`effect`) for
#'     each of the 560 genomes (`accession`). The true values were simulated
#'     by Brownian motion on the tree, so related taxa have similar values,
#'     and mapped to a difference in probabilities, as for the increase in
#'     the probability that a taxon is lost between two conditions. They
#'     stand in for the output of a phylogenetic model; they are not
#'     results.}
#' }
#'
#' @param which `"tree"` (two paths: the bacterial and archaeal trees),
#'   `"detections"` or `"draws"`.
#' @return A file path (two for `"tree"`, named `bacteria` and `archaea`).
#' @export
#' @examples
#' gtdb_example("tree")
#' gtdb_example("detections")
#' head(read.csv(gtdb_example("draws")))
gtdb_example <- function(which = c("tree", "detections", "draws")) {
  which <- match.arg(which)
  path <- function(...) {
    system.file("extdata", ..., package = "gtdb3h", mustWork = TRUE)
  }
  switch(which,
    tree = c(bacteria = path("gtdb", "bac120_r232_example.tree"),
             archaea = path("gtdb", "ar53_r232_example.tree")),
    detections = path("sylph_example_detections.csv"),
    draws = path("example_draws.csv.gz")
  )
}
