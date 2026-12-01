test_that("gtdb_tree_url() builds release URLs", {
  urls <- gtdb_tree_url(232)
  expect_equal(names(urls), c("bacteria", "archaea"))
  expect_equal(
    unname(urls),
    c("https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_r232.tree.gz",
      "https://data.gtdb.ecogenomic.org/releases/release232/232.0/ar53_r232.tree.gz")
  )
  expect_equal(gtdb_tree_url("r220", "archaea"),
               gtdb_tree_url("release220", "archaea"))
  expect_match(gtdb_tree_url(202, "archaea"), "ar122_r202.tree.gz$")
  expect_match(gtdb_tree_url("r220", "bacteria", compressed = FALSE),
               "release220/220.0/bac120_r220.tree$")
  expect_error(gtdb_tree_url("latest"), "release number")
  expect_error(gtdb_tree_url(232, "viruses"), "should be one of")
})

test_that("gtdb_tree_download() skips existing files", {
  dir <- tempfile("gtdb")
  dir.create(dir)
  existing <- file.path(dir, "ar53_r232.tree.gz")
  writeLines("x", existing)
  expect_message(
    paths <- gtdb_tree_download(232, "archaea", dest_dir = dir),
    "already exists"
  )
  expect_equal(unname(paths), existing)
})

test_that("gtdb_tree_read() tidies tips and node labels", {
  tree <- toy_tree()
  expect_s3_class(tree, "phylo")
  expect_equal(tree$tip.label,
               paste0(c(rep("GCF_", 2), "GCA_", rep("GCF_", 4)),
                      1:7, ".1"))
  expect_false(any(grepl("'", tree$node.label)))

  gz <- gtdb_tree_read(toy_tree_file(gz = TRUE))
  expect_equal(gz$tip.label, tree$tip.label)
  expect_error(gtdb_tree_read("nope.tree"), "not found")
})

test_that("gtdb_node_labels() splits support and taxa", {
  nodes <- gtdb_node_labels(toy_tree())
  expect_equal(nrow(nodes), 6)
  hit <- nodes[!is.na(nodes$taxa) & nodes$taxa == "p__Pfirst; c__Cfirst", ]
  expect_equal(hit$support, 100)
  expect_equal(hit$taxon, "Cfirst")
  expect_equal(hit$rank, "class")
  bare <- nodes[!is.na(nodes$support) & nodes$support == 80, ]
  expect_true(is.na(bare$taxa))

  parsed <- parse_node_label(c("100:f__X", "49.0", "g__Y", "", NA))
  expect_equal(parsed$support, c(100, 49, NA, NA, NA))
  expect_equal(parsed$taxa, c("f__X", NA, "g__Y", NA, NA))
})

test_that("gtdb_tree_combine() joins domains under a new root", {
  files <- gtdb_example("tree")
  bac <- gtdb_tree_read(files[["bacteria"]])
  arc <- gtdb_tree_read(files[["archaea"]])
  both <- gtdb_tree_combine(bac, arc, root_edge = 2)
  expect_equal(ape::Ntip(both), ape::Ntip(bac) + 1)
  expect_true(ape::is.rooted(both))
  root_edges <- both$edge.length[both$edge[, 1] == ape::Ntip(both) + 1]
  expect_equal(root_edges, c(2, 2))
  expect_equal(both, gtdb_tree_read(files, root_edge = 2))
  expect_error(gtdb_tree_combine(bac, bac), "share tip labels")
})

test_that("gtdb_tree_prune() keeps clade names of removed nodes", {
  tree <- toy_tree()
  # keeping GCF_1, GCF_5 and GCF_7 leaves g__Alpha, p__Pfirst; c__Cfirst and
  # f__Fsecond; g__Beta with one child each
  expect_message(
    pruned <- gtdb_tree_prune(tree, c("RS_GCF_1.1", "GCF_5.1", "GCF_7.1")),
    "Kept 3 of 7 tips"
  )
  expect_equal(ape::Ntip(pruned), 3)
  expect_equal(pruned$Nnode, 2)   # root and p__Psecond
  tax <- gtdb_tip_taxonomy(pruned)
  expect_equal(tax$phylum, c("Pfirst", "Psecond", "Psecond"))
  expect_equal(tax$class, c("Cfirst", NA, NA))
  expect_equal(tax$genus, c("Alpha", "Beta", NA))
  expect_equal(tax$family, c(NA, "Fsecond", NA))
  # the tree's total root-to-tip depths are unchanged
  depth <- function(t) {
    d <- ape::node.depth.edgelength(t)[seq_len(ape::Ntip(t))]
    stats::setNames(d, t$tip.label)
  }
  expect_equal(depth(pruned), depth(tree)[pruned$tip.label])

  # a data frame, missing accessions, and a single tip
  df <- data.frame(acc = c("GCF_1.1", "GCF_2.1", "GCF_99.1"))
  expect_warning(p2 <- gtdb_tree_prune(tree, df, accession = "acc",
                                       quiet = TRUE),
                 "1 of 3 accession")
  expect_equal(sort(p2$tip.label), c("GCF_1.1", "GCF_2.1"))
  one <- gtdb_tree_prune(tree, "GCF_7.1", quiet = TRUE)
  expect_equal(ape::Ntip(one), 1)
  expect_equal(gtdb_tip_taxonomy(one)$phylum, "Psecond")
  expect_error(suppressWarnings(gtdb_tree_prune(tree, "GCF_99.1")),
               "No accession")
})

test_that("pruning a pruned tree keeps names moved to tips", {
  tree <- toy_tree()
  p1 <- gtdb_tree_prune(tree, paste0("GCF_", c(1, 2, 5, 7), ".1"),
                        quiet = TRUE)
  p2 <- gtdb_tree_prune(p1, paste0("GCF_", c(1, 5, 7), ".1"), quiet = TRUE)
  expect_equal(gtdb_tip_taxonomy(p2)$genus, c("Alpha", "Beta", NA))
})

test_that("the example tree recovers the GTDB taxonomy files' ranks", {
  tree <- example_tree()
  expect_equal(ape::Ntip(tree), 560)
  tax <- gtdb_tip_taxonomy(tree)
  det <- utils::read.csv(gtdb_example("detections"))
  det <- unique(det[c("accession", "phylum", "family", "genus")])
  m <- merge(tax, det, by = "accession", suffixes = c("", ".files"))
  expect_equal(nrow(m), 560)
  expect_equal(m$phylum, m$phylum.files)
  ok <- !is.na(m$genus)
  expect_gt(mean(ok), 0.95)
  expect_equal(m$genus[ok], m$genus.files[ok])
})

test_that("gtdb_tree_vcv() gives the phylogenetic correlation", {
  tree <- toy_tree()
  A <- gtdb_tree_vcv(tree)
  expect_equal(dim(A), c(7, 7))
  expect_equal(unname(diag(A)), rep(1, 7))
  expect_equal(rownames(A), tree$tip.label)
  # GCF_1 and GCF_2 share 0.3 + 0.1 of depths 0.5 and 0.6
  expect_equal(A["GCF_1.1", "GCF_2.1"], 0.4 / sqrt(0.5 * 0.6))
  expect_equal(A["GCF_1.1", "GCF_7.1"], 0)
  V <- gtdb_tree_vcv(tree, corr = FALSE)
  expect_equal(V["GCF_1.1", "GCF_2.1"], 0.4)
})
