# Build the example data in inst/extdata from the sylph2lab example profiles
# and the full GTDB r232 trees.
#
# Run from the package root, with the GTDB trees downloaded to `gtdb_dir`:
#   gtdb3h::gtdb_tree_download(232, dest_dir = gtdb_dir)

devtools::load_all()
set.seed(16)

gtdb_dir <- Sys.getenv("GTDB_DIR", "~/projects/gtdb")

# 1. Detections: sylph2lab example profiles with metadata and GTDB taxonomy
profiles <- suppressWarnings(sylph2lab::sylph_aggregate(
  sylph2lab::sylph_example("profiles"),
  metadata = sylph2lab::sylph_example("runs"),
  taxonomy = sylph2lab::sylph_example("taxonomy")
))
detections <- profiles[c(
  "sample_id", "accession", "domain", "phylum", "class", "order", "family",
  "genus", "species", "taxonomic_abundance", "host_subject_id",
  "isolation_source", "collection_date"
)]
write.csv(detections, "inst/extdata/sylph_example_detections.csv",
          row.names = FALSE)

# 2. Trees: the full GTDB r232 trees pruned to the detected genomes, written
#    back in GTDB's own format (RS_/GB_ tip prefixes, quoted node labels).
#    Single-child nodes are kept, so the file keeps every clade name above
#    the detected genomes; gtdb_tree_read() removes them, as it would after
#    gtdb_tree_prune() on the full tree.
write_gtdb_format <- function(full_file, accessions, out_file) {
  raw_tips <- ape::read.tree(gzfile(full_file))$tip.label
  prefix <- stats::setNames(raw_tips, strip_gtdb_prefix(raw_tips))
  tree <- gtdb_tree_read(full_file)
  keep <- intersect(accessions, tree$tip.label)
  pruned <- gtdb_tree_prune(tree, keep, collapse_singles = FALSE)
  pruned$tip.label <- unname(prefix[pruned$tip.label])
  # write.tree() mangles ":" in labels, so write placeholders and swap
  labels <- pruned$node.label
  pruned$node.label <- paste0("NODELABEL", seq_along(labels), "X")
  newick <- ape::write.tree(pruned)
  quoted <- ifelse(grepl("[:; ]", labels), paste0("'", labels, "'"), labels)
  for (i in rev(seq_along(labels))) {
    newick <- sub(paste0("NODELABEL", i, "X"), quoted[i], newick,
                  fixed = TRUE)
  }
  writeLines(newick, out_file)
  out_file
}
acc <- unique(detections$accession)
write_gtdb_format(file.path(gtdb_dir, "bac120_r232.tree.gz"), acc,
                  "inst/extdata/gtdb/bac120_r232_example.tree")
write_gtdb_format(file.path(gtdb_dir, "ar53_r232.tree.gz"), acc,
                  "inst/extdata/gtdb/ar53_r232_example.tree")

# 3. Simulated posterior draws of a taxon-level effect
tree <- gtdb_tree_read(gtdb_example("tree"))
tree <- ape::compute.brlen(tree, power = 0.5)  # smoother signal over clades
latent <- ape::rTraitCont(tree, sigma = 1, root.value = 0)
latent <- as.numeric(scale(latent))
baseline <- stats::plogis(-3)
true_effect <- stats::plogis(-3 + 1.1 * latent) - baseline
names(true_effect) <- tree$tip.label
n_draws <- 100
draws <- do.call(rbind, lapply(names(true_effect), function(a) {
  sd <- 0.01 + 0.04 * stats::runif(1)
  data.frame(.draw = seq_len(n_draws), accession = a,
             effect = round(true_effect[[a]] + stats::rnorm(n_draws, 0, sd),
                            4))
}))
con <- gzfile("inst/extdata/example_draws.csv.gz", "w")
write.csv(draws, con, row.names = FALSE)
close(con)
