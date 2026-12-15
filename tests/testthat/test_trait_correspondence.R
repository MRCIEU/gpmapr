library(testthat)

test_that("trait_correspondence returns classed tables at every level", {
  x <- simulated_correspondence()
  expect_s3_class(x, "gpmap_correspondence")
  expect_equal(x$traits$trait_id, c("9001", "9002"))
  expect_equal(nrow(x$trait_pairs), 1L)
  expect_true(x$trait_pairs$n_loci_shared > 0)
  expect_equal(
    sum(x$trait_pairs[, c("n_high", "n_medium", "n_low", "n_none")]), nrow(x$pairs)
  )
  expect_true(all(c("rg", "direction_check", "top_traits", "trait_name_a", "trait_name_b") %in% names(x$pairs)))
  expect_true(nrow(families(x)) >= 1)
  expect_true(all(c("family", "locus") %in% names(family_loci(x))))
  expect_equal(nrow(family_loci(x, family = "family_1")), sum(x$family_loci$family == "family_1"))
  expect_true(all(x$loci$trait_id %in% c("9001", "9002")))
  expect_identical(summary(x), x$trait_pairs)
  p <- programs(x)
  expect_true("family" %in% names(p))
  expect_setequal(unique(p$trait_id), c("9001", "9002"))
  expect_equal(nrow(excluded(x)), 0L)
})

test_that("phi p-values and the lookup are reported beside the tiers", {
  x <- simulated_correspondence()
  cols <- c("p_phi", "q_phi", paste0("lookup_", rep(c("ab", "ba"), each = 4), "_", c("n", "score", "p", "q")))
  expect_true(all(cols %in% names(x$pairs)))
  has_phi <- is.finite(x$pairs$phi_traits)
  expect_true(all(x$pairs$p_phi[has_phi] >= 1 / (x$settings$n_perm + 1)))
  expect_equal(x$pairs$q_phi[has_phi], stats::p.adjust(x$pairs$p_phi[has_phi], "BH"))
  # The simulated traits are not uploads, so nothing is looked up, and the lookup table says why.
  expect_true(nrow(x$lookup) > 0)
  expect_true(all(x$lookup$reason == "no GPMap summary statistics for both traits"))
  expect_true(all(is.na(x$pairs$lookup_ab_score)))
  expect_equal(names(links(x))[7:11], c("q_phi", "lookup_ab_score", "lookup_ab_q", "lookup_ba_score", "lookup_ba_q"))
  y <- relink(x, list(phi_high = 0.9))
  expect_identical(y$pairs$p_phi, x$pairs$p_phi)
  expect_identical(y$lookup, x$lookup)
})

test_that("links() filters and labels the scored pairs", {
  x <- simulated_correspondence()
  l <- links(x)
  expect_true(nrow(l) >= 1)
  expect_true(all(l$tier %in% c("high", "medium")))
  expect_true(all(l$linked))
  expect_equal(names(l)[1:2], c("label_a", "label_b"))
  expect_true(all(grepl("^Simulated trait 900[12] P[0-9]+$", c(l$label_a, l$label_b))))
  expect_equal(nrow(links(x, tiers = NULL)), nrow(x$pairs))
})

test_that("the planted shared programs are linked", {
  x <- simulated_correspondence()
  truth <- simulated_pair()$ground_truth$correspondence
  expect_true(nrow(links(x)) >= 1)
  expect_true(nrow(links(x)) <= nrow(truth) + 1)
})

test_that("family enrichment is reported per family and trait", {
  x <- simulated_correspondence()
  s <- annotation(x, "summary")
  expect_equal(nrow(s), nrow(x$nodes[!duplicated(x$nodes[, c("family", "trait_id")]), ]))
  expect_true(all(c("family", "trait_name", "programs", "n_snps", "categories", "tissues",
                    "reactome", "kegg") %in% names(s)))
  expect_true(all(c("family", "trait_id", "trait_category", "fdr") %in% names(annotation(x, "categories"))))
})

test_that("relink re-tiers without rescoring and rejects settings that need it", {
  x <- simulated_correspondence()
  same <- relink(x)
  expect_equal(same$pairs, x$pairs)
  expect_equal(same$families, x$families)
  loose <- relink(x, list(phi_high = 0.3, phi_low = 0.2))
  expect_true(sum(loose$pairs$linked) >= sum(x$pairs$linked))
  expect_equal(loose$settings$phi_high, 0.3)
  expect_equal(loose$pairs$p_concordance, x$pairs$p_concordance)
  expect_error(relink(x, list(n_perm = 10)), "trait_correspondence\\(x\\$decompositions")
  expect_error(relink(x, list(ebmf_prior = "point_normal")), "decompose_trait")
  mutual <- relink(x, gpmap_settings(unclass(x$settings), mutual_best = TRUE))
  expect_true(mutual$settings$mutual_best)
})

test_that("trait_correspondence checks its inputs", {
  ds <- simulated_decompositions()
  expect_error(trait_correspondence(ds[1], verbose = FALSE), "two traits")
  expect_error(trait_correspondence(list(ds[[1]], ds[[1]]), verbose = FALSE), "only once")
  other <- ds[[2]]
  other$settings$ebmf_prior <- "point_normal"
  expect_error(
    trait_correspondence(list(ds[[1]], other), settings = fast_settings(), annotate = FALSE, verbose = FALSE),
    "different EBMF settings"
  )
})

test_that("a permutation floor close to the FDR threshold warns", {
  ds <- simulated_decompositions()
  expect_warning(
    x <- trait_correspondence(ds, settings = fast_settings(n_perm = 10), annotate = FALSE, verbose = FALSE),
    "increase n_perm"
  )
  expect_true(is.finite(x$q_floor))
  expect_output(print(x), "permutation floor")
})

test_that("a trait pair with few shared high-confidence loci is flagged and warned about", {
  x <- simulated_correspondence()
  expect_true(all(c("n_hc_loci_shared", "frac_loci_shared", "low_overlap") %in% names(x$trait_pairs)))
  expect_true(x$trait_pairs$n_hc_loci_shared <= x$trait_pairs$n_loci_shared)
  expect_equal(x$trait_pairs$frac_loci_shared, x$trait_pairs$n_loci_shared / 200)
  expect_false(any(x$trait_pairs$low_overlap))
  expect_no_warning(print(x))
  expect_false(any(grepl("LOW OVERLAP", capture.output(print(x)))))

  n_hc <- x$trait_pairs$n_hc_loci_shared
  expect_warning(
    y <- relink(x, list(min_shared_loci = n_hc + 1L)),
    "share few colocalising loci"
  )
  expect_true(y$trait_pairs$low_overlap)
  expect_output(print(y), "LOW OVERLAP")

  # Exactly min_shared_loci shared loci is enough
  z <- relink(x, list(min_shared_loci = n_hc))
  expect_false(z$trait_pairs$low_overlap)
})

test_that("print and plots of a correspondence", {
  x <- simulated_correspondence()
  expect_snapshot(print(x))
  for (type in c("families", "phi")) {
    expect_s3_class(plot(x, type = type), "ggplot")
  }
  l <- links(x)
  expect_s3_class(plot_link(x, l$program_id_a[1], l$program_id_b[1]), "ggplot")
  expect_s3_class(plot_family_loci(x, "family_1"), "ggplot")
  expect_s3_class(plot_program_profile(x, l$program_id_a[1]), "ggplot")
  expect_s3_class(program_cards(x), "data.frame")
  expect_error(plot_programs(x), "decompose_trait")
})

test_that("single_trait programs are scored apart, as a check to use with caution", {
  ds <- simulated_decompositions()
  # Relabel the first trait's first valid program single_trait, as decompose_trait() would,
  # and take it out of the extraction the links are built from.
  d <- ds[[1]]
  valid <- d$programs$program_id[d$programs$confidence_tier %in% c("high", "medium")]
  pid <- valid[1]
  d$programs$confidence_tier[d$programs$program_id == pid] <- "single_trait"
  for (part in c("loadings", "profiles", "programs")) {
    d$extraction[[part]] <- d$extraction[[part]][d$extraction[[part]]$program_id != pid, , drop = FALSE]
  }
  d$loadings <- d$extraction$loadings
  d$profiles <- d$extraction$profiles
  traits <- list(d, ds[[2]])
  with_st <- trait_correspondence(traits, settings = fast_settings(), annotate = FALSE, lookup = FALSE, verbose = FALSE)
  without <- trait_correspondence(traits, settings = fast_settings(), annotate = FALSE, lookup = FALSE,
                                  single_trait = FALSE, verbose = FALSE)

  # Nothing else changes.
  expect_identical(with_st$pairs, without$pairs)
  expect_identical(with_st$families, without$families)
  expect_null(without$single_trait_pairs)

  st <- with_st$single_trait_pairs
  partners <- ds[[2]]$programs$program_id[ds[[2]]$programs$confidence_tier %in% c("high", "medium", "single_trait")]
  expect_equal(nrow(st), length(partners))
  expect_true(all(st$program_id_a == pid | st$program_id_b == pid))
  expect_true(all(st$evidence %in% c("loci agree", "shared loci", "lookup", "loci disagree", "profile only")))
  expect_identical(st$caution_link, st$tier %in% c("high", "medium") | st$evidence == "shared loci")
  expect_identical(is.na(st$match_basis), !st$caution_link)
  expect_true(all(st$overlap_k <= pmin(st$n_claimed_a, st$n_claimed_b)))
  expect_equal(st$overlap_q, stats::p.adjust(st$overlap_p, "BH"))
  expect_s3_class(with_st$single_trait_coanchor, "data.frame")
  expect_true(all(c("anchor_id", "anchor_share", "main_link", "evidence", "caution_link") %in%
                    names(with_st$single_trait_coanchor)))
  expect_true(all(st$single_trait_a[st$program_id_a == pid]))
  eligible <- is.finite(st$phi_traits) & abs(st$phi_traits) >= with_st$settings$phi_low & is.finite(st$p_concordance)
  expect_equal(st$q_concordance[eligible], stats::p.adjust(st$p_concordance[eligible], "BH"))

  # The same from a saved result, and through relink().
  added <- add_single_trait_pairs(without, lookup = FALSE, verbose = FALSE)
  expect_identical(added$pairs, without$pairs)
  expect_equal(added$single_trait_pairs, st)
  expect_equal(relink(with_st)$single_trait_pairs, st)
  loose <- relink(with_st, list(phi_high = 0.3, phi_low = 0.2))
  expect_true(sum(loose$single_trait_pairs$caution_link) >= sum(st$caution_link))

  l <- links(with_st, tiers = NULL, single_trait = TRUE)
  expect_equal(sum(l$single_trait), nrow(st))
  expect_equal(names(l)[4:5], c("single_trait", "evidence"))
  expect_false("single_trait" %in% names(links(with_st)))
  expect_output(print(with_st), "Single-trait programs \\(use with caution\\)")
  expect_error(add_single_trait_pairs(list()), "trait_correspondence")
})

test_that("the claimed-locus overlap is a hypergeometric test over the loci both traits carry", {
  loci <- list(
    claimed = list("a:1" = c("l1", "l2", "l3", "x9"), "b:1" = c("l1", "l2", "l3", "l4")),
    universe = list(a = paste0("l", 1:10), b = c(paste0("l", 1:10), "y1"))
  )
  o <- gpmapr:::.claimed_locus_overlap(loci, "a:1", "b:1", "a", "b")
  expect_equal(o$n_loci_universe, 10L)
  expect_equal(c(o$n_claimed_a, o$n_claimed_b, o$overlap_k), c(3L, 4L, 3L))
  expect_equal(o$overlap_p, stats::phyper(2, 3, 7, 4, lower.tail = FALSE))
  none <- gpmapr:::.claimed_locus_overlap(loci, "a:1", "missing", "a", "b")
  expect_equal(none$overlap_p, 1)
})
