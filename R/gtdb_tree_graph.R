#' Join taxon-level data to a GTDB tree, as a graph
#'
#' Converts a tree to an igraph graph, with the tree's nodes as vertices and
#' its branches as edges, and attaches to each tip the row of `data` with
#' the same accession. This is what [gtdb_tree_plot()] draws; use it
#' directly to build your own figure with `ggraph::ggraph()`.
#'
#' Vertex attributes:
#' \describe{
#'   \item{`name`}{the accession (tips) or `"node<number>"` (internal nodes).}
#'   \item{`node`, `is_tip`}{the node number in `tree`, and whether it is a
#'     tip. (ggraph layouts add `leaf`, which is the same as `is_tip`.)}
#'   \item{`node_support`, `node_taxa`}{for internal nodes, the GTDB support
#'     value and clade names (see [gtdb_node_labels()]).}
#'   \item{`n_tips`}{the number of tips descending from the node (1 for tips).}
#'   \item{`domain` ... `genus`}{with `taxonomy = TRUE`, each tip's GTDB
#'     lineage from [gtdb_tip_taxonomy()], for the ranks `data` does not
#'     already have.}
#'   \item{the columns of `data`}{for tips with a row in `data`; `NA`
#'     otherwise. Columns whose names clash with the attributes above (or
#'     with `x`, `y`, `leaf` and `circular`, which layouts add) get a `_data`
#'     suffix.}
#' }
#' The edge attribute `branch_length` holds the branch lengths.
#'
#' @param tree A GTDB tree, usually pruned with [gtdb_tree_prune()].
#' @param data Optional data frame with at most one row per taxon, e.g. the
#'   output of [gtdb_summarise_draws()].
#' @param taxon Column of `data` holding the accessions that match the tips.
#' @param taxonomy If `TRUE` (the default), add the tips' GTDB lineage read
#'   from the tree.
#'
#' @return An igraph graph.
#' @export
#' @examples
#' tree <- gtdb_tree_read(gtdb_example("tree"))
#' estimates <- gtdb_summarise_draws(read.csv(gtdb_example("draws")),
#'                                   value = "effect")
#' g <- gtdb_tree_graph(tree, estimates)
#' g
#'
#' # a figure of your own with ggraph
#' library(ggraph)
#' ggraph(g, layout = "dendrogram", circular = TRUE) +
#'   geom_edge_elbow(colour = "grey70") +
#'   geom_node_point(aes(filter = is_tip, colour = phylum), size = 0.8) +
#'   coord_fixed() +
#'   theme_void()
gtdb_tree_graph <- function(tree, data = NULL, taxon = "accession",
                            taxonomy = TRUE) {
  check_phylo(tree)
  check_flag(taxonomy, "taxonomy")
  n <- ape::Ntip(tree)
  n_nodes <- n + tree$Nnode
  if (anyDuplicated(tree$tip.label)) {
    stop("`tree` has duplicated tip labels.", call. = FALSE)
  }
  nodes <- gtdb_node_labels(tree)
  vertices <- tibble::tibble(
    name = c(tree$tip.label, paste0("node", nodes$node)),
    node = seq_len(n_nodes),
    is_tip = seq_len(n_nodes) <= n,
    node_support = c(rep(NA_real_, n), nodes$support),
    node_taxa = c(rep(NA_character_, n), nodes$taxa),
    n_tips = count_tips(tree)
  )
  node_names <- vertices$name
  # root first: ggraph's unrooted layout starts from the first vertex
  vertices <- vertices[c(seq(n + 1, n_nodes), seq_len(n)), ]
  reserved <- c(names(vertices), "x", "y", "circular", "leaf")

  if (!is.null(data)) {
    check_data(data)
    check_string(taxon, "taxon")
    check_cols(data, taxon)
    data <- tibble::as_tibble(data)
    data[[taxon]] <- strip_gtdb_prefix(as.character(data[[taxon]]))
    ids <- data[[taxon]][!is.na(data[[taxon]])]
    if (anyDuplicated(ids)) {
      stop("`data` has more than one row for some `", taxon, "` values; ",
           "it must have one row per taxon. Summarise posterior draws with ",
           "gtdb_summarise_draws() first.", call. = FALSE)
    }
    unmatched <- setdiff(ids, tree$tip.label)
    if (length(unmatched) > 0) {
      warning(length(unmatched), " taxa in `data` are not tips of `tree`, ",
              "e.g. ", paste(utils::head(unmatched, 3), collapse = ", "),
              "; they are not drawn.", call. = FALSE)
    }
    clash <- intersect(setdiff(names(data), taxon), reserved)
    if (length(clash) > 0) {
      names(data)[match(clash, names(data))] <- paste0(clash, "_data")
    }
  }

  if (taxonomy) {
    tax <- gtdb_tip_taxonomy(tree)
    tax$gtdb_lineage <- NULL
    tax <- tax[c("accession",
                 setdiff(names(tax), c("accession", names(data))))]
    tax <- tax[vapply(tax, function(x) !all(is.na(x)), logical(1))]
    vertices <- dplyr::left_join(vertices, tax,
                                 by = c(name = "accession"))
  }
  if (!is.null(data)) {
    data <- data[!is.na(data[[taxon]]), ]
    if (taxon != "name") {
      keep_id <- if (taxon %in% reserved) NULL else taxon
      data$.join_id <- data[[taxon]]
      data <- data[c(".join_id", keep_id, setdiff(names(data),
                                                  c(".join_id", taxon)))]
    } else {
      data$.join_id <- data$name
      data$name <- NULL
    }
    vertices <- dplyr::left_join(vertices, data,
                                 by = c(name = ".join_id"))
  }

  edges <- tibble::tibble(
    from = node_names[tree$edge[, 1]],
    to = node_names[tree$edge[, 2]],
    branch_length = tree$edge.length %||% rep(1, nrow(tree$edge))
  )
  igraph::graph_from_data_frame(edges, directed = TRUE,
                                vertices = as.data.frame(vertices))
}

# Number of tips below each node (1 for each tip).
count_tips <- function(tree) {
  n <- ape::Ntip(tree)
  counts <- c(rep(1L, n), rep(0L, tree$Nnode))
  edge <- ape::reorder.phylo(tree, "postorder")$edge
  for (i in seq_len(nrow(edge))) {
    counts[edge[i, 1]] <- counts[edge[i, 1]] + counts[edge[i, 2]]
  }
  counts
}
