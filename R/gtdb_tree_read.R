#' URLs of the GTDB reference trees
#'
#' GTDB publishes, for each release, a bacterial tree (`bac120`, inferred from
#' 120 marker genes) and an archaeal tree (`ar53`, 53 marker genes; `ar122`
#' before release 207), with one tip per GTDB species representative genome.
#' These are the genomes in the sylph GTDB databases, so every genome sylph
#' detects against a GTDB database is a tip of that release's trees.
#'
#' The files are in
#' `https://data.gtdb.ecogenomic.org/releases/release<R>/<R>.0/`, e.g.
#' `bac120_r232.tree.gz` (2.3 MB) and `ar53_r232.tree.gz` (0.15 MB) for
#' release 232. Use the release your sylph database was built from: the
#' sylph database `gtdb-r232-c200-dbv2.syl2db` goes with release 232.
#'
#' @param release GTDB release, as a number or string: `232`, `"r232"` or
#'   `"release232"`.
#' @param domain `"bacteria"`, `"archaea"`, or both (the default).
#' @param version Release subdirectory. Defaults to `"<release>.0"`, e.g.
#'   `"232.0"`.
#' @param compressed If `TRUE` (the default), the gzip-compressed
#'   `.tree.gz` file; otherwise the plain `.tree` file.
#' @param base_url Base URL of the GTDB releases.
#'
#' @return A named character vector of URLs, one per domain.
#' @seealso [gtdb_tree_download()] to download them.
#' @export
#' @examples
#' gtdb_tree_url(232)
#' gtdb_tree_url("r220", domain = "archaea")
gtdb_tree_url <- function(release = 232,
                          domain = c("bacteria", "archaea"),
                          version = NULL, compressed = TRUE,
                          base_url = "https://data.gtdb.ecogenomic.org/releases") {
  num <- gtdb_release_number(release)
  domain <- match.arg(domain, several.ok = TRUE)
  check_flag(compressed, "compressed")
  check_string(version, "version", null_ok = TRUE)
  version <- version %||% paste0(num, ".0")
  marker <- ifelse(domain == "bacteria", "bac120",
                   if (num >= 207) "ar53" else "ar122")
  file <- paste0(marker, "_r", num, ".tree", if (compressed) ".gz")
  stats::setNames(
    paste(sub("/+$", "", base_url), paste0("release", num), version, file,
          sep = "/"),
    domain
  )
}

#' Download the GTDB reference trees
#'
#' Downloads the bacterial and/or archaeal tree of a GTDB release (see
#' [gtdb_tree_url()]) into `dest_dir`. Files already there are not
#' downloaded again unless `overwrite = TRUE`. Download them once, next to
#' the GTDB taxonomy files, and share them between projects.
#'
#' @inheritParams gtdb_tree_url
#' @param dest_dir Directory to save the trees in. Created if needed.
#' @param overwrite If `TRUE`, download files that already exist again.
#' @param quiet If `TRUE`, no progress bar or messages.
#'
#' @return The paths of the tree files, named by domain, invisibly. Pass them
#'   to [gtdb_tree_read()].
#' @export
#' @examples
#' \dontrun{
#' trees <- gtdb_tree_download(232, dest_dir = "~/projects/gtdb")
#' tree <- gtdb_tree_read(trees)
#' }
gtdb_tree_download <- function(release = 232,
                               domain = c("bacteria", "archaea"),
                               dest_dir = ".", version = NULL,
                               compressed = TRUE, overwrite = FALSE,
                               quiet = FALSE) {
  check_string(dest_dir, "dest_dir")
  check_flag(overwrite, "overwrite")
  check_flag(quiet, "quiet")
  urls <- gtdb_tree_url(release, domain = domain, version = version,
                        compressed = compressed)
  dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
  paths <- file.path(dest_dir, basename(urls))
  names(paths) <- names(urls)

  old <- options(timeout = max(600, getOption("timeout")))
  on.exit(options(old), add = TRUE)
  for (i in seq_along(urls)) {
    if (file.exists(paths[i]) && !overwrite) {
      if (!quiet) message(paths[i], " already exists; not downloaded again.")
      next
    }
    status <- utils::download.file(urls[i], paths[i], mode = "wb",
                                   quiet = quiet)
    if (status != 0) {
      stop("Downloading ", urls[i], " failed.", call. = FALSE)
    }
  }
  invisible(paths)
}

#' Read GTDB reference trees
#'
#' Reads one or more GTDB tree files (Newick, plain or gzip-compressed) and
#' tidies their labels:
#' \itemize{
#'   \item **Tips** are GTDB accessions such as `RS_GCF_003697165.2`. The
#'     `RS_` or `GB_` prefix is removed, so the tips match the `accession`
#'     column of `sylph2lab::sylph_aggregate()` (`GCF_003697165.2`).
#'   \item **Internal nodes** are labelled with their bootstrap support and,
#'     where a GTDB taxon starts, its name, e.g. `'100:f__Enterobacteriaceae'`
#'     or `'99.0:c__Bacilli; o__Lactobacillales'`. The quotes are removed;
#'     [gtdb_node_labels()] splits them into support and taxa.
#' }
#' Internal nodes with a single child (which the full GTDB trees do not
#' have, but trees pruned elsewhere with their clade names kept may) are
#' removed as in [gtdb_tree_prune()], keeping their clade names.
#'
#' With more than one file and `combine = TRUE` (the default), the trees are
#' joined into one by [gtdb_tree_combine()], so bacteria and archaea can be
#' plotted together.
#'
#' The full bacterial tree has about 190,000 tips (release 232); prune it to
#' the genomes in your data with [gtdb_tree_prune()] before plotting.
#'
#' @param file Path(s) to GTDB tree files, e.g. the result of
#'   [gtdb_tree_download()].
#' @param combine If `TRUE` and there is more than one file, join the trees
#'   into one; otherwise return a list of trees.
#' @param root_edge Passed to [gtdb_tree_combine()].
#'
#' @return A tree (an `ape` "phylo" object), or with `combine = FALSE` and
#'   several files a list of trees named by file.
#' @seealso [gtdb_tree_prune()], [gtdb_node_labels()]
#' @export
#' @examples
#' tree <- gtdb_tree_read(gtdb_example("tree"))
#' tree
#' head(tree$tip.label)
#' head(gtdb_node_labels(tree))
gtdb_tree_read <- function(file, combine = TRUE, root_edge = 1) {
  if (!is.character(file) || length(file) == 0 || anyNA(file)) {
    stop("`file` must be one or more tree file paths.", call. = FALSE)
  }
  check_flag(combine, "combine")
  missing <- file[!file.exists(file)]
  if (length(missing) > 0) {
    stop("Tree file", if (length(missing) > 1) "s", " not found: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  trees <- lapply(file, read_one_tree)
  names(trees) <- names(file) %||% basename(file)
  if (length(trees) == 1) return(trees[[1]])
  if (!combine) return(trees)
  do.call(gtdb_tree_combine, c(unname(trees), list(root_edge = root_edge)))
}

#' Join GTDB trees into one
#'
#' Joins trees (usually the bacterial and archaeal GTDB trees) as sister
#' clades under a new root. Each tree's root is attached to the new root by
#' an edge of length `root_edge`. GTDB infers the two domains' trees
#' separately, so the distance between them is not estimated: `root_edge`
#' only sets how far apart the domains are drawn, and affects
#' [gtdb_tree_vcv()] only in that taxa in different domains share no
#' branch length.
#'
#' @param ... Trees ("phylo" objects), e.g. from [gtdb_tree_read()].
#' @param root_edge Length of the edge from the new root to each tree's root.
#'
#' @return One tree.
#' @export
#' @examples
#' files <- gtdb_example("tree")
#' bacteria <- gtdb_tree_read(files[1])
#' archaea <- gtdb_tree_read(files[2])
#' gtdb_tree_combine(bacteria, archaea)
gtdb_tree_combine <- function(..., root_edge = 1) {
  trees <- list(...)
  if (length(trees) == 1 && is.list(trees[[1]]) &&
      !inherits(trees[[1]], "phylo")) {
    trees <- trees[[1]]
  }
  for (i in seq_along(trees)) check_phylo(trees[[i]], "...")
  check_number(root_edge, "root_edge")
  if (root_edge <= 0) stop("`root_edge` must be positive.", call. = FALSE)
  if (length(trees) == 1) return(trees[[1]])

  tips <- unlist(lapply(trees, `[[`, "tip.label"))
  if (anyDuplicated(tips)) {
    stop("The trees share tip labels, e.g. ", tips[duplicated(tips)][1],
         "; they cannot be combined.", call. = FALSE)
  }
  out <- trees[[1]]
  for (i in seq_along(trees)[-1]) {
    out$root.edge <- root_edge
    y <- trees[[i]]
    y$root.edge <- root_edge
    # a new root, with `out` and `y` as its two children
    out <- ape::bind.tree(out, y, where = "root", position = root_edge)
  }
  out$root.edge <- NULL
  if (!is.null(out$node.label)) {
    out$node.label[is.na(out$node.label)] <- ""
  }
  tip_taxa <- unlist(lapply(trees, function(t) {
    stats::setNames(t$tip.taxa %||% rep(NA_character_, ape::Ntip(t)),
                    t$tip.label)
  }))
  out$tip.taxa <- if (all(is.na(tip_taxa))) NULL else
    unname(tip_taxa[out$tip.label])
  out
}

#' Split GTDB node labels into support and taxa
#'
#' GTDB labels internal nodes with their support value and, where one or
#' more GTDB taxa start, their names (`"100:f__Enterobacteriaceae"`,
#' `"99.0:c__Bacilli; o__Lactobacillales"`, or just `"49.0"`). This
#' splits them.
#'
#' @param tree A tree from [gtdb_tree_read()] or [gtdb_tree_prune()].
#'
#' @return A tibble with one row per internal node: `node` (its number in
#'   `tree`), `label` (as in the tree), `support` (numeric), `taxa` (e.g.
#'   `"c__Bacilli; o__Lactobacillales"`, `NA` if none), `taxon` (the lowest of
#'   them, without its prefix, e.g. `"Lactobacillales"`) and `rank` (its
#'   rank, e.g. `"order"`).
#' @export
#' @examples
#' tree <- gtdb_tree_read(gtdb_example("tree"))
#' nodes <- gtdb_node_labels(tree)
#' nodes[!is.na(nodes$taxa), ]
gtdb_node_labels <- function(tree) {
  check_phylo(tree)
  n <- ape::Ntip(tree)
  label <- tree$node.label %||% rep("", tree$Nnode)
  parsed <- parse_node_label(label)
  lowest <- vapply(strsplit(parsed$taxa, ";\\s*"), function(x) {
    if (length(x) == 0 || all(is.na(x))) NA_character_ else x[length(x)]
  }, character(1))
  tibble::tibble(
    node = n + seq_len(tree$Nnode),
    label = label,
    support = parsed$support,
    taxa = parsed$taxa,
    taxon = sub("^[a-z]__", "", lowest),
    rank = unname(gtdb_rank_names[substr(lowest, 1, 1)])
  )
}

# Internal helpers ---------------------------------------------------------

gtdb_ranks <- c("domain", "phylum", "class", "order", "family", "genus",
                "species")
gtdb_rank_names <- stats::setNames(gtdb_ranks,
                                   c("d", "p", "c", "o", "f", "g", "s"))

gtdb_release_number <- function(release) {
  if (length(release) != 1 || is.na(release)) {
    stop("`release` must be one GTDB release, e.g. 232.", call. = FALSE)
  }
  num <- suppressWarnings(as.numeric(
    sub("^(release|r)", "", tolower(as.character(release)))
  ))
  if (is.na(num) || num != round(num) || num < 80) {
    stop("`release` must be a GTDB release number such as 232 or \"r232\".",
         call. = FALSE)
  }
  num
}

read_one_tree <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path) else path
  tree <- ape::read.tree(file = con)
  if (is.null(tree)) stop("No tree found in ", path, ".", call. = FALSE)
  if (inherits(tree, "multiPhylo")) {
    stop(path, " holds more than one tree.", call. = FALSE)
  }
  collapse_singles_keep_taxa(tidy_tree_labels(tree))
}

# Remove GTDB accession prefixes from tips, and quotes from node labels.
tidy_tree_labels <- function(tree) {
  tree$tip.label <- strip_gtdb_prefix(gsub("^'|'$", "", tree$tip.label))
  if (!is.null(tree$node.label)) {
    lab <- gsub("^'|'$", "", tree$node.label)
    lab[is.na(lab)] <- ""
    tree$node.label <- trimws(lab)
  }
  tree
}

# "100:f__X" -> support 100, taxa "f__X"; "49.0" -> 49, NA; "f__X" -> NA, f__X
parse_node_label <- function(label) {
  label <- trimws(ifelse(is.na(label), "", label))
  has_colon <- grepl(":", label, fixed = TRUE)
  support_part <- ifelse(has_colon, sub(":.*$", "", label), label)
  taxa_part <- ifelse(has_colon, sub("^[^:]*:", "", label), "")
  support <- suppressWarnings(as.numeric(support_part))
  # a label without support, e.g. "f__X"
  no_support <- !has_colon & is.na(support) & nzchar(label)
  taxa_part[no_support] <- label[no_support]
  taxa <- trimws(taxa_part)
  taxa[!nzchar(taxa)] <- NA_character_
  list(support = support, taxa = taxa)
}

format_node_label <- function(support, taxa) {
  s <- ifelse(is.na(support), "", format_support(support))
  ifelse(is.na(taxa), s, ifelse(nzchar(s), paste0(s, ":", taxa), taxa))
}

format_support <- function(x) {
  out <- as.character(x)
  out[is.na(x)] <- ""
  out
}
