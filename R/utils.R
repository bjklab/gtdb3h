# Internal helpers -----------------------------------------------------------

check_data <- function(data, arg = "data") {
  if (!is.data.frame(data)) {
    stop("`", arg, "` must be a data frame.", call. = FALSE)
  }
  invisible(data)
}

check_cols <- function(data, cols, arg = "data") {
  cols <- cols[!vapply(cols, is.null, logical(1))]
  cols <- unlist(cols)
  missing <- setdiff(cols, names(data))
  if (length(missing) > 0) {
    stop("Column", if (length(missing) > 1) "s", " not found in `", arg,
         "`: ", paste0("`", missing, "`", collapse = ", "), ".",
         call. = FALSE)
  }
  invisible(cols)
}

check_string <- function(x, arg, null_ok = FALSE) {
  if (null_ok && is.null(x)) return(invisible(x))
  if (!is.character(x) || length(x) != 1 || is.na(x) || !nzchar(x)) {
    stop("`", arg, "` must be a single string", if (null_ok) " or NULL",
         ".", call. = FALSE)
  }
  invisible(x)
}

check_flag <- function(x, arg) {
  if (!is.logical(x) || length(x) != 1 || is.na(x)) {
    stop("`", arg, "` must be TRUE or FALSE.", call. = FALSE)
  }
  invisible(x)
}

check_number <- function(x, arg, null_ok = FALSE) {
  if (null_ok && is.null(x)) return(invisible(x))
  if (!is.numeric(x) || length(x) != 1 || is.na(x)) {
    stop("`", arg, "` must be a single number", if (null_ok) " or NULL",
         ".", call. = FALSE)
  }
  invisible(x)
}

check_phylo <- function(tree, arg = "tree") {
  if (!inherits(tree, "phylo")) {
    stop("`", arg, "` must be a tree (class \"phylo\"), e.g. from ",
         "gtdb_tree_read().", call. = FALSE)
  }
  invisible(tree)
}

# GTDB lists accessions with an RS_ (RefSeq) or GB_ (GenBank) prefix; sylph
# and NCBI do not.
strip_gtdb_prefix <- function(x) sub("^(RS_|GB_)", "", x)

# "collection_date" -> "Collection date"
pretty_name <- function(x) {
  x <- gsub("[._]+", " ", x)
  x <- trimws(x)
  paste0(toupper(substr(x, 1, 1)), substring(x, 2))
}

# Fill a "{column}" template from the columns of a data frame, one string per
# row. Rows where any referenced column is NA give NA.
fill_template <- function(template, df) {
  fields <- regmatches(template, gregexpr("\\{[^{}]+\\}", template))[[1]]
  cols <- unique(gsub("^\\{|\\}$", "", fields))
  check_cols(df, cols, "data (for `label`)")
  out <- rep(template, nrow(df))
  any_na <- rep(FALSE, nrow(df))
  for (col in cols) {
    value <- as.character(df[[col]])
    any_na <- any_na | is.na(value)
    value[is.na(value)] <- ""
    out <- vapply(seq_along(out), function(i) {
      gsub(paste0("{", col, "}"), value[i], out[i], fixed = TRUE)
    }, character(1))
  }
  out[any_na] <- NA_character_
  out
}
