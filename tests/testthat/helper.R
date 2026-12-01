# A tiny tree in GTDB's format: RS_/GB_ tip prefixes, quoted
# "support:taxa" node labels, and bare support values.
toy_newick <- paste0(
  "(((RS_GCF_1.1:0.1,RS_GCF_2.1:0.2)'90:g__Alpha':0.1,",
  "(GB_GCA_3.1:0.1,RS_GCF_4.1:0.1)80:0.2)'100:p__Pfirst; c__Cfirst':0.3,",
  "((RS_GCF_5.1:0.1,RS_GCF_6.1:0.1)'95:f__Fsecond; g__Beta':0.2,",
  "RS_GCF_7.1:0.4)'100:p__Psecond':0.3)'100:d__Bacteria';"
)

toy_tree_file <- function(newick = toy_newick, gz = FALSE) {
  path <- tempfile(fileext = if (gz) ".tree.gz" else ".tree")
  con <- if (gz) gzfile(path, "w") else file(path, "w")
  writeLines(newick, con)
  close(con)
  path
}

toy_tree <- function() gtdb_tree_read(toy_tree_file())

toy_estimates <- function() {
  tibble::tibble(
    accession = paste0("GCF_", c(1, 2, 4, 5, 6, 7), ".1"),
    estimate = c(0.30, 0.25, 0.05, -0.02, 0.00, 0.12),
    .lower = c(0.20, -0.05, 0.01, -0.06, -0.04, 0.02),
    .upper = c(0.40, 0.50, 0.09, 0.005, 0.03, 0.30)
  )
}

example_tree <- function() gtdb_tree_read(gtdb_example("tree"))
