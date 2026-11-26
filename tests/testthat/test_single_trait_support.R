library(testthat)

# Forty background traits whose overlap with the anchor is about a tenth of
# their genome-wide count, and one ("enr") that overlaps at half of it.
overlap_fixture <- function() {
  set.seed(5)
  n <- round(seq(20, 200, length.out = 40))
  k <- stats::rbinom(40, n, 0.1)
  names(n) <- names(k) <- paste0("t", 1:40)
  n <- c(n, enr = 60, small = 3)
  k <- c(k, enr = 30, small = 3)
  return(list(k = k, n = n))
}


test_that("an over-represented trait is enriched and ordinary traits are not", {
  fx <- overlap_fixture()
  e <- gpmapr:::.overlap_enrichment(fx$k, fx$n, min_coloc_groups = 5)
  expect_false("small" %in% e$trait_id)
  expect_equal(nrow(e), 41)
  expect_lt(e$overlap_q[e$trait_id == "enr"], 1e-6)
  expect_true(all(e$overlap_q[e$trait_id != "enr"] >= 0.05))
  # The reference is the median overlap per coloc group, so a typical trait has a ratio near 1.
  expect_equal(stats::median(e$overlap_ratio), 1, tolerance = 0.05)
  expect_equal(e$overlap_q, stats::p.adjust(e$overlap_p, "BH"))
})


test_that("single_trait programs are labelled enriched, not_enriched or untested", {
  fx <- overlap_fixture()
  e <- gpmapr:::.overlap_enrichment(fx$k, fx$n)
  guid <- "aaaaaaaa-0000-0000-0000-000000000001"
  dominant <- data.frame(
    program = 1:4, dominant_trait_id = c("enr", "t5", "unknown", "t7"),
    dominant_trait_name = c("Enriched", "Ordinary", "No count", "Co-anchor"),
    dominant_share = c(1, 0.9, 1, 0.8), stringsAsFactors = FALSE
  )
  out <- gpmapr:::.label_single_trait(dominant, e, target_id = "100", coanchor_ids = c("100", "t7"),
                                      q_threshold = 0.05)
  expect_equal(out$single_trait_support, c("enriched", "not_enriched", "untested", "not_enriched"))
  expect_equal(out$program_id, paste0("100:", 1:4))
  expect_equal(out$coanchor, c(FALSE, FALSE, FALSE, TRUE))
  dominant$dominant_trait_id[2] <- guid
  out <- gpmapr:::.label_single_trait(dominant, e, "100", NULL, 0.05)
  # Another uploaded GWAS counts as a co-anchor.
  expect_true(out$coanchor[2])
  expect_equal(out$single_trait_support[2], "untested")
})


test_that("the dominant trait is the largest loading, the anchor left out", {
  profiles <- data.frame(
    program = c(1, 1, 1, 2, 2), feature_trait_id = c("100", "a", "b", "a", "c"),
    feature_trait_name = c("Anchor", "A", "B", "A", "C"), loading = c(9, -3, 1, 0.5, 2),
    stringsAsFactors = FALSE
  )
  d <- gpmapr:::.dominant_traits(profiles, "100", c(1, 2, 3))
  expect_equal(d$dominant_trait_id, c("a", "c", NA))
  expect_equal(d$dominant_share, c(9 / 10, 4 / 4.25, NA))
})


test_that("overlap counts LD blocks of the anchor's loci, per background trait", {
  fit <- list(
    x_matrix = matrix(0, 3, 1, dimnames = list(c("100", "a", "b"), "s1")),
    snp_info = data.frame(coloc_group_id = c(1, 2, 3)),
    coloc_groups = data.frame(
      coloc_group_id = c(1, 2, 3, 1, 2, 3, 2, 9),
      trait_id = c("100", "100", "100", "a", "a", "a", "b", "b"),
      ld_block = c("B1", "B1", "B2", "B1", "B1", "B2", "B1", "B9"),
      stringsAsFactors = FALSE
    )
  )
  k <- gpmapr:::.anchor_trait_overlap(fit, "100")
  # a is at coloc groups 1-3, but 1 and 2 share an LD block; b's group 9 is not the anchor's.
  expect_equal(k[["a"]], 2)
  expect_equal(k[["b"]], 1)
  expect_false("100" %in% names(k))
})


test_that("coloc-group counts are supplied, fetched or left missing", {
  guid <- "aaaaaaaa-0000-0000-0000-000000000001"
  local_mocked_bindings(
    .gpmap_coloc_counts = function() return(c(`1` = 50, `2` = 70)),
    .upload_coloc_count = function(guid) return(120)
  )
  out <- gpmapr:::.coloc_counts_for(c("1", "2", "3", guid), supplied = c(`2` = 7))
  expect_equal(unname(out), c(50, 7, NA, 120))
  offline <- gpmapr:::.coloc_counts_for(c("1", "2"), supplied = c(`2` = 7), fetch = FALSE)
  expect_equal(unname(offline), c(NA, 7))
})


test_that("an upload's own coloc groups are counted from either kind of result", {
  guid <- "aaaaaaaa-0000-0000-0000-000000000001"
  stamped <- data.frame(coloc_group_id = c(1, 1, 2, 3), trait_id = c(guid, "5", guid, "5"))
  expect_equal(gpmapr:::.own_coloc_group_count(stamped, guid), 2)
  from_gwas <- data.frame(
    coloc_group_id = c(1, 2, 2, 4), trait_id = NA,
    source = c("upload", "upload", "existing", "upload"), gwas_upload_id = c(90, 90, NA, 91)
  )
  expect_equal(gpmapr:::.own_coloc_group_count(from_gwas, c(guid, "90")), 2)
  expect_true(is.na(gpmapr:::.own_coloc_group_count(stamped, "nobody")))
})


test_that("the label is attached to single_trait programs only", {
  programs <- data.frame(program = 1:3, confidence_tier = c("high", "single_trait", "low"))
  support <- data.frame(program = 2, single_trait_support = "enriched", dominant_trait_name = "A",
                        overlap_ratio = 4, overlap_q = 0.001, stringsAsFactors = FALSE)
  out <- gpmapr:::.attach_single_trait_support(programs, support)
  expect_equal(out$single_trait_support, c(NA, "enriched", NA))
  expect_equal(out$overlap_ratio, c(NA, 4, NA))
  none <- gpmapr:::.attach_single_trait_support(programs, NULL)
  expect_true(all(is.na(none$single_trait_support)))
})


fake_support_decomposition <- function(id, dominant_id) {
  support <- data.frame(
    program = 2L, program_id = paste0(id, ":2"), dominant_trait_id = dominant_id, dominant_trait_name = "Dominant",
    dominant_share = 1, coanchor = FALSE, overlap_k = 7, coloc_groups = 144, overlap_expected = 0.8,
    overlap_ratio = 8.6, overlap_p = 1e-5, overlap_q = 0.001, single_trait_support = "enriched",
    stringsAsFactors = FALSE
  )
  return(structure(list(
    trait = list(id = id, name = paste("Trait", id)),
    programs = data.frame(program = 2L, program_label = "2", confidence_tier = "single_trait"),
    single_trait_support = support
  ), class = "gpmap_decomposition"))
}


test_that("a correspondence flags programs carried by another of its anchors", {
  decomps <- list(`11` = fake_support_decomposition("11", "22"), `22` = fake_support_decomposition("22", "33"))
  out <- gpmapr:::.correspondence_single_trait(decomps, verbose = FALSE)
  expect_true(out[["11"]]$single_trait_support$coanchor)
  expect_false(out[["22"]]$single_trait_support$coanchor)
  tab <- gpmapr:::.report_single_trait_table(out)
  expect_equal(tab$trait, c("Trait 11", "Trait 22"))
  expect_equal(tab$co_anchor, c("yes", ""))
  expect_equal(tab$support, c("enriched", "enriched"))
  expect_equal(tab$overlap_q, c("0.001", "0.001"))
})


test_that("the single-trait table keeps tiny q-values instead of rounding them to 0", {
  d <- fake_support_decomposition("11", "22")
  d$single_trait_support$overlap_q <- 3.2e-27
  expect_equal(gpmapr:::.report_single_trait_table(d)$overlap_q, "3.2e-27")
  d$single_trait_support$overlap_q <- NA_real_
  expect_equal(gpmapr:::.report_single_trait_table(d)$overlap_q, "")
})


test_that("uploaded anchors' own counts are keyed by their GUID", {
  guid <- "aaaaaaaa-0000-0000-0000-000000000001"
  decomps <- list(
    list(
      trait = list(id = guid),
      coloc_groups = data.frame(coloc_group_id = c(1, 2, 2, 3), trait_id = c(guid, guid, "5", "5"))
    ),
    list(trait = list(id = "67"), coloc_groups = data.frame(coloc_group_id = 1, trait_id = "67"))
  )
  names(decomps) <- c(guid, "67")
  expect_equal(gpmapr:::.upload_coloc_counts(decomps), stats::setNames(2, guid))
})


test_that("single_trait_support() needs a decomposition", {
  expect_error(single_trait_support(list()), "decompose_trait")
})
