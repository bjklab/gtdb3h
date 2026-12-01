#' Prune a GTDB tree to the genomes in your data
#'
#' Keeps only the tips of `tree` whose accessions are in `keep`, for example
#' the genomes sylph detected in a cohort, so the tree can be plotted and its
#' covariance matrix computed.
#'
#' Pruning leaves internal nodes with a single child, which are removed
#' (`collapse_singles = TRUE`). GTDB names clades on internal nodes, and a
#' removed node often carries one, e.g. the only remaining genus of a family.
#' Before removing such a node, its taxa are moved to its child, so the
#' pruned tree keeps every GTDB clade name that still has an internal node
#' (`"o__Enterobacterales; f__Enterobacteriaceae"`). Names on a node whose
#' only remaining descendant is a single tip (e.g. a genus with one genome
#' in your data) are kept in the tree's `tip.taxa` element, a character
#' vector parallel to `tip.label`, which [gtdb_tip_taxonomy()] reads.
#'
#' Accessions in `keep` that are not tips of `tree` are reported with a
#' warning. Usually they come from a different GTDB release from the tree,
#' or from the other domain's tree: read both the `bac120` and the `ar53`
#' trees (see [gtdb_tree_read()]).
#'
#' @param tree A GTDB tree from [gtdb_tree_read()].
#' @param keep The genomes to keep: a character vector of accessions (with or
#'   without the `RS_`/`GB_` prefix), or a data frame with them in the
#'   `accession` column, such as the output of `sylph2lab::sylph_aggregate()`
#'   or a table of model estimates.
#' @param accession Column of `keep` holding the accessions, when `keep` is a
#'   data frame.
#' @param collapse_singles If `TRUE` (the default), remove internal nodes
#'   left with one child, keeping their clade names as described above.
#' @param quiet If `TRUE`, no message about how many tips were kept.
#'
#' @return The pruned tree.
#' @seealso [gtdb_tip_taxonomy()], [gtdb_tree_vcv()], [gtdb_tree_plot()]
#' @export
#' @examples
#' tree <- gtdb_tree_read(gtdb_example("tree"))
#' detections <- read.csv(gtdb_example("detections"))
#'
#' # the genomes detected in the stool swabs only
#' stool <- detections[detections$isolation_source == "Stool Swab", ]
#' stool_tree <- gtdb_tree_prune(tree, stool)
#' stool_tree
gtdb_tree_prune <- function(tree, keep, accession = "accession",
                            collapse_singles = TRUE, quiet = FALSE) {
  check_phylo(tree)
  check_flag(collapse_singles, "collapse_singles")
  check_flag(quiet, "quiet")
  if (is.data.frame(keep)) {
    check_string(accession, "accession")
    check_cols(keep, accession, "keep")
    keep <- keep[[accession]]
  }
  if (!is.character(keep)) {
    stop("`keep` must be accessions or a data frame with an `", accession,
         "` column.", call. = FALSE)
  }
  tree <- tidy_tree_labels(tree)
  keep <- unique(strip_gtdb_prefix(keep[!is.na(keep)]))
  missing <- setdiff(keep, tree$tip.label)
  if (length(missing) > 0) {
    warning(length(missing), " of ", length(keep), " accession(s) are not ",
            "tips of `tree`, e.g. ",
            paste(utils::head(missing, 3), collapse = ", "),
            ". Check that the tree is from the same GTDB release as the ",
            "sylph database, and that both the bacterial and archaeal trees ",
            "were read.", call. = FALSE)
  }
  found <- intersect(tree$tip.label, keep)
  if (length(found) == 0) {
    stop("No accession in `keep` is a tip of `tree`.", call. = FALSE)
  }
  pruned <- if (length(found) == 1) {
    one_tip_tree(tree, found)
  } else {
    ape::keep.tip(tree, found, collapse.singles = FALSE)
  }
  if (!is.null(tree$tip.taxa) && length(found) > 1) {
    pruned$tip.taxa <- unname(
      stats::setNames(tree$tip.taxa, tree$tip.label)[pruned$tip.label]
    )
  }
  if (collapse_singles) {
    pruned <- collapse_singles_keep_taxa(pruned)
  }
  if (!quiet) {
    message("Kept ", ape::Ntip(pruned), " of ", ape::Ntip(tree), " tips.")
  }
  pruned
}

#' GTDB taxonomy of each tip, from the tree's clade names
#'
#' Reads each tip's lineage from the GTDB clade names on its ancestors
#' (see [gtdb_node_labels()]), and from the clade names that pruning moved
#' onto the tip itself (the tree's `tip.taxa`; see [gtdb_tree_prune()]). This gives the GTDB taxonomy of a tree's
#' genomes, down to genus, without the taxonomy files, which is useful for
#' labelling model estimates that carry only accessions. Species are not
#' named in the GTDB trees (each tip is a species), so `species` is `NA`
#' unless `data` supplies it.
#'
#' Ranks named on no ancestor are `NA`: genera with a single species in all
#' of GTDB have no node of their own, and trees pruned with other tools
#' lose the names of removed nodes. For the full taxonomy, join the GTDB
#' taxonomy files instead, as `sylph2lab::sylph_aggregate()` does.
#'
#' @param tree A GTDB tree from [gtdb_tree_read()] or [gtdb_tree_prune()].
#'
#' @return A tibble with one row per tip: `accession`, `domain`, `phylum`,
#'   `class`, `order`, `family`, `genus`, `species` and `gtdb_lineage` (the
#'   clade names joined with `"; "`).
#' @export
#' @examples
#' tree <- gtdb_tree_read(gtdb_example("tree"))
#' gtdb_tip_taxonomy(tree)
gtdb_tip_taxonomy <- function(tree) {
  check_phylo(tree)
  n <- ape::Ntip(tree)
  taxa <- parse_node_label(tree$node.label %||% rep("", tree$Nnode))$taxa
  lineage <- rep(NA_character_, n + tree$Nnode)
  root <- n + 1L
  lineage[root] <- taxa[1]
  edge <- ape::reorder.phylo(tree, "cladewise")$edge
  for (i in seq_len(nrow(edge))) {
    parent <- edge[i, 1]
    child <- edge[i, 2]
    own <- if (child > n) taxa[child - n] else NA_character_
    lineage[child] <- paste_na(lineage[parent], own)
  }
  tips <- lineage[seq_len(n)]
  if (!is.null(tree$tip.taxa) && length(tree$tip.taxa) == n) {
    tips <- paste_na(tips, tree$tip.taxa)
  }
  out <- tibble::tibble(accession = tree$tip.label)
  parts <- strsplit(ifelse(is.na(tips), "", tips), ";\\s*")
  for (i in seq_along(gtdb_ranks)) {
    prefix <- paste0(names(gtdb_rank_names)[i], "__")
    out[[gtdb_ranks[i]]] <- vapply(parts, function(p) {
      hit <- p[startsWith(p, prefix)]
      if (length(hit) == 0) NA_character_ else
        sub("^[a-z]__", "", hit[length(hit)])
    }, character(1))
  }
  out$gtdb_lineage <- tips
  out
}

#' Phylogenetic covariance matrix of a tree
#'
#' The covariance (or correlation) matrix implied by Brownian motion on the
#' tree: the entry for two taxa is the branch length they share from the
#' root. It is the matrix a phylogenetic random effect needs in a model
#' fitted elsewhere, e.g. `(1 | gr(accession, cov = A))` with
#' `data2 = list(A = A)` in `brms::brm()`, and its row and column names are
#' the tree's accessions.
#'
#' The matrix has `Ntip(tree)^2` entries, so prune the tree to the genomes
#' in your data first ([gtdb_tree_prune()]).
#'
#' @param tree A GTDB tree, pruned with [gtdb_tree_prune()].
#' @param corr If `TRUE` (the default), the correlation matrix, with 1 on the
#'   diagonal, which keeps the scale of the random effect's standard
#'   deviation interpretable; if `FALSE`, the covariance matrix.
#'
#' @return A square numeric matrix named by accession.
#' @seealso `vignette("gtdb-workflow", package = "gtdb3h")` for its use in a
#'   model.
#' @export
#' @examples
#' tree <- gtdb_tree_read(gtdb_example("tree"))
#' A <- gtdb_tree_vcv(tree)
#' dim(A)
#' A[1:3, 1:3]
gtdb_tree_vcv <- function(tree, corr = TRUE) {
  check_phylo(tree)
  check_flag(corr, "corr")
  if (is.null(tree$edge.length)) {
    stop("`tree` has no branch lengths.", call. = FALSE)
  }
  if (ape::Ntip(tree) > 10000) {
    stop("`tree` has ", ape::Ntip(tree), " tips; prune it to the genomes ",
         "in your data with gtdb_tree_prune() first.", call. = FALSE)
  }
  ape::vcv.phylo(tree, corr = corr)
}

# Internal helpers ---------------------------------------------------------

paste_na <- function(a, b) {
  ifelse(is.na(a), b, ifelse(is.na(b), a, paste(a, b, sep = "; ")))
}

# A tree of one tip, e.g. the only archaeon in a cohort: its root carries
# the tip's whole GTDB lineage, and its edge the root-to-tip distance.
one_tip_tree <- function(tree, tip) {
  i <- match(tip, tree$tip.label)
  depth <- if (is.null(tree$edge.length)) 1 else
    ape::node.depth.edgelength(tree)[i]
  lineage <- gtdb_tip_taxonomy(tree)$gtdb_lineage[i]
  structure(list(
    edge = matrix(c(2L, 1L), nrow = 1),
    tip.label = tip,
    Nnode = 1L,
    edge.length = depth,
    node.label = format_node_label(NA_real_, lineage),
    tip.taxa = NA_character_
  ), class = "phylo", order = "cladewise")
}

# Remove single-child internal nodes, moving their clade names to their
# child node first (when the child is an internal node).
collapse_singles_keep_taxa <- function(tree) {
  n <- ape::Ntip(tree)
  if (n == 1) return(tree)
  n_children <- tabulate(tree$edge[, 1], nbins = n + tree$Nnode)
  if (!any(n_children == 1)) return(tree)
  if (!is.null(tree$node.label)) {
    parsed <- parse_node_label(tree$node.label)
    taxa <- parsed$taxa
    support <- parsed$support
    tip_taxa <- tree$tip.taxa %||% rep(NA_character_, n)
    edge <- ape::reorder.phylo(tree, "cladewise")$edge
    for (i in seq_len(nrow(edge))) {
      parent <- edge[i, 1]
      child <- edge[i, 2]
      if (n_children[parent] != 1) next
      if (child > n) {
        taxa[child - n] <- paste_na(taxa[parent - n], taxa[child - n])
      } else {
        tip_taxa[child] <- paste_na(taxa[parent - n], tip_taxa[child])
      }
    }
    tree$node.label <- format_node_label(support, taxa)
  }
  out <- ape::collapse.singles(tree)
  out$root.edge <- NULL
  # collapse.singles() keeps tip order; carry the tips' clade names
  if (!is.null(tree$node.label)) {
    out$tip.taxa <- unname(stats::setNames(tip_taxa, tree$tip.label)[
      out$tip.label])
    if (all(is.na(out$tip.taxa))) out$tip.taxa <- NULL
  }
  out
}
