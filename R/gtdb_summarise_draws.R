#' Summarise posterior draws per taxon
#'
#' Turns posterior draws of a taxon-level quantity (one row per draw and
#' taxon, as from `tidybayes::add_epred_draws()` and a contrast computed from
#' it) into one row per taxon: a point estimate, a credible interval and,
#' with `threshold`, the posterior probability of being above it. This is
#' the shape [gtdb_tree_plot()] takes.
#'
#' Draws are summarised over every row of a taxon, so if `draws` holds
#' several values per draw and taxon (e.g. predictions over a grid of
#' abundances, or per donor), the summary pools them. To keep them apart,
#' name the columns in `by`; to average them first, summarise `draws`
#' before calling this function.
#'
#' @param draws A data frame of draws, one row per draw and taxon.
#' @param value Column of `draws` holding the drawn values.
#' @param taxon Column of `draws` identifying the taxon, matching the tree's
#'   tips. Defaults to `"accession"`.
#' @param by Optional other columns to summarise within, e.g. `"donor_id"`.
#' @param width Width of the central credible interval. Defaults to 0.95.
#' @param point `"median"` (the default) or `"mean"`.
#' @param threshold Optional value: adds `prob_above`, the proportion of
#'   draws above it (and so `1 - prob_above` below it).
#'
#' @return A tibble with one row per taxon (and `by` group): the `taxon` and
#'   `by` columns, `estimate`, `.lower`, `.upper`, `.width`, `n_draws`, and
#'   with `threshold`, `prob_above`.
#' @export
#' @examples
#' draws <- read.csv(gtdb_example("draws"))
#' head(draws)
#'
#' estimates <- gtdb_summarise_draws(draws, value = "effect",
#'                                   threshold = 0)
#' estimates
gtdb_summarise_draws <- function(draws, value, taxon = "accession",
                                 by = NULL, width = 0.95,
                                 point = c("median", "mean"),
                                 threshold = NULL) {
  check_data(draws, "draws")
  check_string(value, "value")
  check_string(taxon, "taxon")
  if (!is.null(by) && !is.character(by)) {
    stop("`by` must be a character vector of column names.", call. = FALSE)
  }
  check_cols(draws, list(value, taxon, by), "draws")
  check_number(width, "width")
  if (width <= 0 || width >= 1) {
    stop("`width` must be between 0 and 1.", call. = FALSE)
  }
  check_number(threshold, "threshold", null_ok = TRUE)
  point <- match.arg(point)
  if (!is.numeric(draws[[value]])) {
    stop("`", value, "` must be numeric.", call. = FALSE)
  }

  point_fn <- if (point == "median") stats::median else mean
  probs <- c((1 - width) / 2, 1 - (1 - width) / 2)
  d <- tibble::as_tibble(draws)[c(taxon, by, value)]
  names(d)[ncol(d)] <- ".value"
  out <- dplyr::summarise(
    d,
    estimate = point_fn(.data$.value, na.rm = TRUE),
    .lower = unname(stats::quantile(.data$.value, probs[1], na.rm = TRUE)),
    .upper = unname(stats::quantile(.data$.value, probs[2], na.rm = TRUE)),
    .width = width,
    n_draws = sum(!is.na(.data$.value)),
    prob_above = if (is.null(threshold)) NA_real_ else
      mean(.data$.value > threshold, na.rm = TRUE),
    .by = dplyr::all_of(c(taxon, by))
  )
  if (is.null(threshold)) out$prob_above <- NULL
  dplyr::arrange(out, dplyr::desc(.data$estimate))
}
