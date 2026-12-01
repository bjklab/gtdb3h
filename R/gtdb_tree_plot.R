#' Plot taxon-level estimates on the GTDB tree
#'
#' Draws the tree with each tip that has a row in `data` as a point filled by
#' `value`, for example the posterior median of a taxon-level contrast from
#' a phylogenetic model fitted elsewhere (see [gtdb_summarise_draws()]).
#' Taxa above (or below) a `threshold` can be highlighted with a dark
#' outline and labelled, and GTDB clades named.
#'
#' **Layouts.** `"unrooted"` (the default) spreads the tree out from its
#' centre, with no root, which suits trees of hundreds of taxa from many
#' phyla. `"rectangular"` draws a rooted tree with the root on the left and
#' the tips on the right, and `"circular"` the same tree around a circle.
#' With `branch_lengths = TRUE`, branch lengths are drawn to scale (expected
#' substitutions per site in the GTDB marker alignment); otherwise only the
#' branching order is shown. Arguments of the ggraph layout (e.g.
#' `daylight = FALSE` for a faster unrooted layout) go in `layout_args`.
#'
#' **Highlighting.** With `highlight = "above"`, tips with `value >=
#' threshold` are outlined in `highlight_colour` and labelled; with
#' `"below"`, tips with `value <= threshold`. With `highlight_by =
#' "interval"`, a tip is highlighted only if its whole credible interval
#' (`lower` to `upper`) is above (or below) `threshold`, so highlighting
#' reflects posterior certainty rather than the point estimate alone. With
#' `alpha = TRUE`, the points' transparency also follows `value`, so the
#' highlighted end of the scale stands out: high values are opaque with
#' `"above"` (and `"none"`), low values with `"below"`.
#'
#' **Labels.** `label` is a template in which `{column}` is replaced by the
#' tip's value of that column of `data` or, for the ranks `domain` to
#' `genus`, of the GTDB lineage read from the tree (see
#' [gtdb_tree_graph()]). The default, `"{genus}\n({accession})"`, gives the
#' genus with the accession below it. Labels are placed with ggrepel to
#' avoid overlaps; labels that cannot be placed are dropped (raise
#' `max_overlaps` to keep more).
#'
#' **Clades.** `clade_rank = "phylum"` names each GTDB phylum with at least
#' `clade_min_tips` tips in the tree: at the node where it starts, or, in
#' the unrooted layout (where those nodes crowd the centre), at the centre
#' of its tips.
#'
#' The result is an ordinary ggplot object: change it with `+`, e.g.
#' `+ ggplot2::scale_fill_distiller(palette = "RdBu")` for a diverging fill
#' scale (ggplot2 notes that it replaces the existing scale), and save it
#' with `ggplot2::ggsave()`.
#'
#' @inheritParams gtdb_tree_graph
#' @param data A data frame with one row per taxon, holding `taxon` and
#'   `value`, e.g. from [gtdb_summarise_draws()].
#' @param value Column of `data` to fill the tips by. Defaults to
#'   `"estimate"`, the point estimate from [gtdb_summarise_draws()].
#' @param layout `"unrooted"`, `"rectangular"` or `"circular"`.
#' @param branch_lengths If `TRUE` (the default), draw branch lengths to
#'   scale.
#' @param highlight `"none"` (the default), `"above"` or `"below"`: which
#'   tips to outline and label, relative to `threshold`.
#' @param threshold Value of `value` (or of the interval, see
#'   `highlight_by`) that tips must reach to be highlighted. Required unless
#'   `highlight = "none"`.
#' @param highlight_by `"estimate"` (compare `value` with `threshold`) or
#'   `"interval"` (compare the credible interval, columns `lower` and
#'   `upper`).
#' @param lower,upper Columns of `data` holding the credible interval, for
#'   `highlight_by = "interval"`.
#' @param label Template for the tip labels; see Details. `NULL` for none.
#' @param label_tips Which tips to label: `"highlighted"` (the default),
#'   `"all"` tips with a value, or `"none"`.
#' @param label_size Text size of the tip labels.
#' @param max_overlaps Passed to ggrepel: labels that would overlap more than
#'   this many others are dropped.
#' @param clade_rank Optional GTDB rank to name clades at: `"phylum"`,
#'   `"class"`, `"order"`, `"family"` or `"genus"`.
#' @param clade_min_tips Only name clades with at least this many tips.
#' @param clade_label_size Text size of the clade names.
#' @param palette A viridis palette option for the fill scale, e.g.
#'   `"plasma"` (the default), `"viridis"` or `"turbo"`.
#' @param transform Transformation of the fill scale, e.g. `"identity"` (the
#'   default), `"sqrt"` or `"log10"`, or a `scales` transformation object.
#' @param breaks,limits Breaks and limits of the fill scale.
#' @param point_size Size of the tip points.
#' @param alpha If `TRUE` (the default), make tip transparency follow
#'   `value`; see Details.
#' @param show_missing If `TRUE`, draw tips without a value as small grey
#'   points.
#' @param highlight_colour Outline colour of highlighted tips.
#' @param edge_colour,edge_width Colour and width of the branches.
#' @param fill_label Title of the fill legend (Markdown, via ggtext; use
#'   `<br>` for line breaks). Defaults to a title made from `value`.
#' @param legend_position Where to put the legend: two numbers between 0 and
#'   1 to place it inside the plot (the default, `c(0.12, 0.85)`, is the top
#'   left), or `"right"`, `"bottom"`, `"none"`, etc.
#' @param layout_args A list of further arguments for the ggraph layout.
#'
#' @return A ggplot object. Its `data` element holds the layout: one row
#'   per node, with its coordinates and the attributes described in
#'   [gtdb_tree_graph()], plus `.value`, `.highlight`, `.tip_label` and
#'   `.clade_label`.
#' @seealso [gtdb_summarise_draws()] for the estimates,
#'   [gtdb_tree_prune()] for the tree, and [gtdb_tree_graph()] to build
#'   other figures.
#' @export
#' @examples
#' tree <- gtdb_tree_read(gtdb_example("tree"))
#' draws <- read.csv(gtdb_example("draws"))
#' estimates <- gtdb_summarise_draws(draws, value = "effect")
#'
#' # taxa whose estimate is at least 0.2, highlighted and labelled
#' gtdb_tree_plot(tree, estimates, highlight = "above", threshold = 0.2,
#'                fill_label = "Simulated<br>effect")
#'
#' # taxa whose 95% interval lies below 0.01, on a rectangular tree
#' gtdb_tree_plot(tree, estimates, layout = "rectangular",
#'                highlight = "below", threshold = 0.01,
#'                highlight_by = "interval", clade_rank = "phylum",
#'                legend_position = "right")
gtdb_tree_plot <- function(tree, data, value = "estimate",
                           taxon = "accession",
                           layout = c("unrooted", "rectangular", "circular"),
                           branch_lengths = TRUE,
                           highlight = c("none", "above", "below"),
                           threshold = NULL,
                           highlight_by = c("estimate", "interval"),
                           lower = ".lower", upper = ".upper",
                           label = "{genus}\n({accession})",
                           label_tips = c("highlighted", "all", "none"),
                           label_size = 2, max_overlaps = 30,
                           clade_rank = NULL, clade_min_tips = 10,
                           clade_label_size = 2.5,
                           palette = "plasma", transform = "identity",
                           breaks = ggplot2::waiver(), limits = NULL,
                           point_size = 2, alpha = TRUE,
                           show_missing = FALSE,
                           highlight_colour = "grey20",
                           edge_colour = "grey70", edge_width = 0.3,
                           fill_label = NULL,
                           legend_position = c(0.12, 0.85),
                           layout_args = list()) {
  check_data(data)
  check_string(value, "value")
  check_cols(data, list(taxon, value))
  if (!is.numeric(data[[value]])) {
    stop("`", value, "` must be numeric.", call. = FALSE)
  }
  layout <- match.arg(layout)
  highlight <- match.arg(highlight)
  highlight_by <- match.arg(highlight_by)
  label_tips <- match.arg(label_tips)
  check_flag(branch_lengths, "branch_lengths")
  check_flag(alpha, "alpha")
  check_flag(show_missing, "show_missing")
  check_number(threshold, "threshold", null_ok = TRUE)
  check_string(label, "label", null_ok = TRUE)
  check_string(clade_rank, "clade_rank", null_ok = TRUE)
  check_string(fill_label, "fill_label", null_ok = TRUE)
  if (!is.list(layout_args)) {
    stop("`layout_args` must be a list.", call. = FALSE)
  }
  if (highlight != "none" && is.null(threshold)) {
    stop("`highlight = \"", highlight, "\"` needs a `threshold`.",
         call. = FALSE)
  }
  if (highlight != "none" && highlight_by == "interval") {
    check_cols(data, list(lower, upper))
  }

  g <- gtdb_tree_graph(tree, data, taxon = taxon)
  v <- tibble::as_tibble(igraph::as_data_frame(g, what = "vertices"))
  value_col <- if (value %in% names(v)) value else paste0(value, "_data")
  vals <- v[[value_col]]
  if (all(is.na(vals[v$is_tip]))) {
    stop("No taxon in `data` is a tip of `tree`; check `taxon` and that ",
         "the tree is from the matching GTDB release.", call. = FALSE)
  }

  # highlighted tips
  hl <- rep(FALSE, nrow(v))
  if (highlight != "none") {
    test <- if (highlight_by == "estimate") vals else
      if (highlight == "above") v[[lower]] else v[[upper]]
    hl <- if (highlight == "above") {
      if (highlight_by == "estimate") test >= threshold else test > threshold
    } else {
      if (highlight_by == "estimate") test <= threshold else test < threshold
    }
    hl <- !is.na(hl) & hl & v$is_tip
  }

  # tip labels; "" (not NA) on unlabelled tips, so ggrepel keeps the labels
  # clear of every tip point
  tip_label <- ifelse(v$is_tip, "", NA_character_)
  to_label <- switch(label_tips,
    highlighted = hl,
    all = v$is_tip & !is.na(vals),
    none = rep(FALSE, nrow(v))
  )
  if (!is.null(label) && any(to_label)) {
    filled <- fill_template(label, v[to_label, ])
    filled[is.na(filled)] <- v$name[to_label][is.na(filled)]
    tip_label[to_label] <- filled
  }

  # clade names
  clade_label <- rep(NA_character_, nrow(v))
  if (!is.null(clade_rank)) {
    prefix <- clade_prefix(clade_rank)
    pattern <- paste0("(^|;\\s*)", prefix, "__[^;]+")
    hit <- regmatches(v$node_taxa, regexpr(pattern, v$node_taxa))
    has <- !is.na(v$node_taxa) & grepl(pattern, v$node_taxa)
    clade_label[has] <- sub(paste0("^.*", prefix, "__"), "", hit)
    clade_label[v$n_tips < clade_min_tips] <- NA_character_
  }

  g <- igraph::set_vertex_attr(g, ".value", value = vals)
  g <- igraph::set_vertex_attr(g, ".highlight", value = hl)
  g <- igraph::set_vertex_attr(g, ".tip_label", value = tip_label)
  g <- igraph::set_vertex_attr(g, ".clade_label", value = clade_label)

  # layout
  args <- list(g, layout = if (layout == "unrooted") "unrooted" else
    "dendrogram")
  if (layout == "circular") args$circular <- TRUE
  if (branch_lengths) args$length <- rlang::sym("branch_length")
  lay <- rlang::inject(ggraph::create_layout(!!!args, !!!layout_args))
  p <- ggraph::ggraph(lay)

  edge_layer <- if (layout == "unrooted") {
    ggraph::geom_edge_link(colour = edge_colour, edge_width = edge_width)
  } else {
    ggraph::geom_edge_elbow(colour = edge_colour, edge_width = edge_width)
  }
  p <- p + edge_layer

  if (show_missing) {
    p <- p + ggraph::geom_node_point(
      ggplot2::aes(filter = .data$is_tip & is.na(.data$.value)),
      colour = "grey60", size = point_size / 3
    )
  }
  point_aes <- ggplot2::aes(filter = .data$is_tip & !is.na(.data$.value),
                            fill = .data$.value, colour = .data$.highlight)
  if (alpha) point_aes$alpha <- quote(.data$.value)
  p <- p +
    ggraph::geom_node_point(point_aes, shape = 21, size = point_size,
                            stroke = 0.5) +
    ggplot2::scale_colour_manual(
      values = c("FALSE" = "white", "TRUE" = highlight_colour),
      guide = "none"
    ) +
    ggplot2::scale_fill_viridis_c(
      option = palette, transform = transform, breaks = breaks,
      limits = limits,
      name = fill_label %||% default_fill_label(value)
    )
  if (alpha) {
    p <- p + ggplot2::scale_alpha_continuous(
      range = if (highlight == "below") c(1, 0.35) else c(0.35, 1),
      guide = "none"
    )
  }

  if (any(nzchar(tip_label), na.rm = TRUE)) {
    p <- p + ggraph::geom_node_text(
      ggplot2::aes(label = .data$.tip_label, filter = .data$is_tip),
      repel = TRUE, size = label_size, max.overlaps = max_overlaps,
      min.segment.length = grid::unit(0.5, "lines"),
      segment.colour = "grey40", segment.size = 0.2, lineheight = 0.9,
      seed = 16
    )
  }
  if (any(!is.na(clade_label))) {
    clades <- clade_positions(lay, g, centroid = layout == "unrooted")
    p <- p + ggrepel::geom_label_repel(
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$.clade_label),
      data = clades, size = clade_label_size, fill = "white", alpha = 0.85,
      label.padding = grid::unit(0.12, "lines"), min.segment.length = Inf,
      seed = 16, inherit.aes = FALSE
    )
  }

  if (layout == "rectangular") {
    # root on the left, tips on the right
    p <- p + ggplot2::coord_flip() + ggplot2::scale_y_reverse()
  } else {
    p <- p + ggplot2::coord_fixed()
  }
  p + tree_theme(legend_position)
}

# Internal helpers ---------------------------------------------------------

# Where to put each clade name: at the clade's node, or (for the unrooted
# layout, where clade nodes crowd the centre) at the centre of its tips.
clade_positions <- function(lay, g, centroid) {
  lay <- as.data.frame(lay)
  clades <- lay[!is.na(lay$.clade_label), c("name", "x", "y", ".clade_label")]
  if (!centroid || nrow(clades) == 0) return(clades)
  for (i in seq_len(nrow(clades))) {
    below <- igraph::subcomponent(g, clades$name[i], mode = "out")$name
    tips <- lay$is_tip & lay$name %in% below
    clades$x[i] <- mean(lay$x[tips])
    clades$y[i] <- mean(lay$y[tips])
  }
  clades
}

default_fill_label <- function(value) {
  if (value == "estimate") "Estimate" else pretty_name(value)
}

clade_prefix <- function(rank) {
  rank <- tolower(rank)
  if (rank %in% names(gtdb_rank_names)) return(rank)
  hit <- names(gtdb_rank_names)[gtdb_rank_names == rank]
  if (length(hit) == 0 || rank %in% c("species", "domain")) {
    stop("`clade_rank` must be one of \"phylum\", \"class\", \"order\", ",
         "\"family\" or \"genus\".", call. = FALSE)
  }
  hit
}

tree_theme <- function(legend_position) {
  inside <- is.numeric(legend_position)
  if (inside && (length(legend_position) != 2 || anyNA(legend_position))) {
    stop("`legend_position` must be two numbers or a position such as ",
         "\"right\".", call. = FALSE)
  }
  ggplot2::theme_void() +
    ggplot2::theme(
      legend.position = if (inside) "inside" else legend_position,
      legend.position.inside = if (inside) legend_position else NULL,
      legend.direction = "vertical",
      legend.title.position = "top",
      legend.title = ggtext::element_markdown(colour = "black", size = 8),
      legend.text = ggplot2::element_text(colour = "black", size = 7)
    )
}
