test_that("gtdb_summarise_draws() gives one row per taxon", {
  draws <- tibble::tibble(
    accession = rep(c("A", "B"), each = 101),
    donor = "d1",
    effect = c(seq(0, 1, length.out = 101), seq(-1, 0, length.out = 101))
  )
  out <- gtdb_summarise_draws(draws, "effect", threshold = 0.5)
  expect_equal(out$accession, c("A", "B"))
  expect_equal(out$estimate, c(0.5, -0.5))
  expect_equal(out$.lower, c(0.025, -0.975))
  expect_equal(out$.upper, c(0.975, -0.025))
  expect_equal(out$n_draws, c(101L, 101L))
  expect_equal(out$prob_above, c(50 / 101, 0))
  expect_false("prob_above" %in% names(gtdb_summarise_draws(draws, "effect")))

  by_donor <- gtdb_summarise_draws(draws, "effect", by = "donor",
                                   point = "mean", width = 0.5)
  expect_equal(names(by_donor)[1:3], c("accession", "donor", "estimate"))
  expect_equal(by_donor$.width, c(0.5, 0.5))
  expect_error(gtdb_summarise_draws(draws, "nope"), "not found")
  expect_error(gtdb_summarise_draws(draws, "effect", width = 1), "between")
})

test_that("gtdb_tree_graph() attaches data and lineage to tips", {
  tree <- toy_tree()
  est <- toy_estimates()
  est$genus <- "Override"
  est$x <- 1
  g <- gtdb_tree_graph(tree, est)
  v <- igraph::as_data_frame(g, "vertices")
  expect_equal(nrow(v), 13)
  expect_equal(v$name[1], "node8")   # root first
  expect_equal(sum(v$is_tip), 7)
  expect_equal(v$estimate[v$name == "GCF_1.1"], 0.30)
  expect_true(is.na(v$estimate[v$name == "GCA_3.1"]))
  expect_equal(v$genus[v$name == "GCF_1.1"], "Override")   # data wins
  expect_equal(v$phylum[v$name == "GCF_7.1"], "Psecond")   # from the tree
  expect_true("x_data" %in% names(v))                       # clash renamed
  expect_equal(v$n_tips[v$name == "node8"], 7)
  expect_equal(sum(igraph::E(g)$branch_length), sum(tree$edge.length))

  dup <- rbind(est, est)
  expect_error(gtdb_tree_graph(tree, dup), "one row per taxon")
  extra <- rbind(est, est[1, ])
  extra$accession[nrow(extra)] <- "GCF_99.1"
  expect_warning(gtdb_tree_graph(tree, extra), "not tips")
})

test_that("gtdb_tree_plot() highlights and labels tips", {
  tree <- toy_tree()
  est <- toy_estimates()

  p <- gtdb_tree_plot(tree, est, highlight = "above", threshold = 0.2)
  expect_s3_class(p, "ggplot")
  d <- p$data
  expect_equal(sort(d$name[d$.highlight]), c("GCF_1.1", "GCF_2.1"))
  expect_equal(d$.tip_label[d$name == "GCF_1.1"], "Alpha\n(GCF_1.1)")
  expect_equal(d$.tip_label[d$name == "GCF_4.1"], "")
  expect_silent(ggplot2::ggplot_build(p))

  # by interval: GCF_2's interval crosses 0.2, so only GCF_1
  p <- gtdb_tree_plot(tree, est, highlight = "above", threshold = 0.15,
                      highlight_by = "interval")
  expect_equal(p$data$name[p$data$.highlight], "GCF_1.1")

  p <- gtdb_tree_plot(tree, est, highlight = "below", threshold = 0,
                      label = "{accession}", layout = "rectangular")
  expect_equal(sort(p$data$name[p$data$.highlight]),
               c("GCF_5.1", "GCF_6.1"))
  expect_equal(p$data$.tip_label[p$data$name == "GCF_5.1"], "GCF_5.1")
  expect_s3_class(p$coordinates, "CoordFlip")
  expect_silent(ggplot2::ggplot_build(p))

  # missing template values fall back to the accession
  p <- gtdb_tree_plot(tree, est, label_tips = "all", label = "{genus}",
                      layout = "circular", show_missing = TRUE)
  expect_equal(p$data$.tip_label[p$data$name == "GCF_7.1"], "GCF_7.1")
  expect_equal(p$data$.tip_label[p$data$name == "GCF_5.1"], "Beta")
  expect_silent(ggplot2::ggplot_build(p))

  expect_error(gtdb_tree_plot(tree, est, highlight = "above"),
               "needs a `threshold`")
  expect_error(gtdb_tree_plot(tree, est, label = "{nope}",
                              label_tips = "all"), "`nope`")
  expect_error(gtdb_tree_plot(tree, est, clade_rank = "species"),
               "clade_rank")
  bad <- est
  bad$accession <- paste0("X", seq_len(nrow(bad)))
  expect_error(suppressWarnings(gtdb_tree_plot(tree, bad)),
               "No taxon in `data`")
})

test_that("gtdb_tree_plot() names clades and draws every layout", {
  tree <- example_tree()
  est <- gtdb_summarise_draws(utils::read.csv(gtdb_example("draws")),
                              "effect")
  for (layout in c("unrooted", "rectangular", "circular")) {
    p <- gtdb_tree_plot(tree, est, layout = layout, clade_rank = "phylum",
                        highlight = "above", threshold = 0.25,
                        layout_args = if (layout == "unrooted")
                          list(daylight = FALSE) else list())
    clades <- p$layers[[length(p$layers)]]$data
    expect_true(all(c("Bacillota", "Bacteroidota", "Pseudomonadota") %in%
                      clades$.clade_label))
    # the unrooted layout puts each name at the centre of its clade's tips
    expect_silent(ggplot2::ggplot_build(p))
  }
  p <- gtdb_tree_plot(tree, est, branch_lengths = FALSE,
                      legend_position = "bottom", alpha = FALSE)
  expect_equal(p$theme$legend.position, "bottom")
  expect_silent(ggplot2::ggplot_build(p))
})

test_that("gtdb_example() finds the installed files", {
  expect_length(gtdb_example("tree"), 2)
  expect_true(all(file.exists(gtdb_example("tree"))))
  draws <- utils::read.csv(gtdb_example("draws"))
  expect_equal(names(draws), c(".draw", "accession", "effect"))
  expect_equal(length(unique(draws$accession)), 560)
})
