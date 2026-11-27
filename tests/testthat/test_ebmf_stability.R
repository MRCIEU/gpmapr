library(testthat)

# The settings these tests were written against (the pre-YAML defaults of
# run_univariate_clustering()), pinned so the tests keep exercising the same fit.
cluster_for_test <- function(trait_object) {
  return(run_univariate_clustering(
    trait_object,
    include_trans = FALSE,
    trait_subset = "all",
    min_snp_signals = 2,
    compress_method = "none",
    ebmf_lfsr_threshold = 0.01,
    ebmf_magnitude_threshold = 0.25,
    ebmf_prior = "point_normal"
  ))
}

make_ebmf_result <- function() {
  sim <- simulate_trait(
    n_coloc_groups = 40,
    K = 2,
    module_sizes = c(10, 10),
    n_background_snps = 20,
    n_traits_per_module = 4,
    n_background_traits = 12,
    log_se_sd = 0.5,
    seed = 11
  )
  res <- cluster_for_test(sim$trait_object)
  list(sim = sim, res = res)
}

test_that("ebmf_posterior_table returns one row per SNP x program", {
  r <- make_ebmf_result()
  expect_true(is.matrix(r$res$cluster_membership))
  tab <- ebmf_posterior_table(r$res)
  fit <- r$res$cluster_details$flash_fit
  expect_equal(nrow(tab), nrow(fit$F_pm) * fit$n_factors)
  expect_setequal(
    names(tab),
    c("snp_id", "program", "loading", "abs_loading", "lfsr")
  )
  expect_true(all(tab$abs_loading >= 0))
})

test_that("stability scores EBMF programs across trait subsamples", {
  r <- make_ebmf_result()
  out <- stability_ebmf_programs(
    r$res,
    n_rep = 2,
    frac_traits = 0.8,
    top_n = 5,
    verbose = FALSE
  )
  expect_true(all(c("program", "n_ref", "replication", "sd_replication") %in%
                    names(out)))
  expect_true(all(out$replication >= 0 & out$replication <= 1))
  posterior <- ebmf_posterior_table(r$res)
  filtered_counts <- posterior |>
    dplyr::filter(
      is.finite(abs_loading), abs_loading > 0,
      !is.na(lfsr), lfsr < r$res$parameters$ebmf_lfsr_threshold,
      abs_loading > r$res$parameters$ebmf_magnitude_threshold
    ) |>
    dplyr::count(program, name = "n_filtered")
  # The reference set is size-relative: capped at top_n, but never more than
  # half the program's filtered SNPs, so programs are matched on comparable
  # fractions of themselves rather than on a flat top_n that makes replication
  # track program size.
  n_filtered <- filtered_counts$n_filtered[
    match(out$program, filtered_counts$program)
  ]
  expect_equal(
    out$n_ref,
    pmax(1L, pmin(5L, as.integer(ceiling(n_filtered / 2))))
  )
})

test_that("parallel stability replicates match serial results", {
  r <- make_ebmf_result()
  s1 <- stability_ebmf_programs(r$res, n_rep = 3, top_n = 5, cores = 1,
                                verbose = FALSE)
  s5 <- stability_ebmf_programs(r$res, n_rep = 3, top_n = 5, cores = 5,
                                verbose = FALSE)
  expect_identical(s1, s5)
})

test_that("summarise_ebmf_programs reports metrics and a confidence tier", {
  r <- make_ebmf_result()
  ps <- summarise_ebmf_programs(
    r$res,
    min_module_size = 5,
    n_rep = 2,
    verbose = FALSE
  )
  expect_true(all(c(
    "program", "n_snps", "n_snps_filtered", "mean_internal_similarity",
    "connectedness", "similarity_z", "similarity_emp_p",
    "similarity_q", "factor_pve", "replication", "sd_replication",
    "parent_program", "parent_containment", "posterior_evidence",
    "effective_n_traits", "confidence_tier", "depth", "program_label"
  ) %in% names(ps$programs)))
  expect_false(any(c(
    "excess_similarity", "excess_connectedness", "similarity_lift",
    "median_internal_similarity", "max_abs_factor_corr", "redundant",
    "max_pair_redundancy", "most_redundant_program", "loading_mass",
    "n_candidate",
    "weighted_internal", "weighted_quorum", "n_eff", "coherence_q",
    "quorum_q", "factor_strength", "factor_strength_per_snp",
    "raw_factor_signal", "strength_q", "strength_pass", "internal_pass",
    "stability_pass", "stability_checked", "redundancy_pass",
    "internal_similarity_pass", "connectedness_pass", "fail_reason", "status",
    "size_pass", "similarity_pass", "mean_external_similarity", "separation"
  ) %in% names(ps$programs)))
  expect_true(all(ps$programs$n_snps >= ps$programs$n_snps_filtered))
  filtered_counts <- ps$assigned |>
    dplyr::count(program, name = "n")
  expect_equal(
    ps$programs$n_snps_filtered,
    filtered_counts$n[match(ps$programs$program, filtered_counts$program)]
  )
  expect_true(is.ordered(ps$programs$confidence_tier))
  expect_equal(
    as.character(ps$programs$confidence_tier),
    as.character(.program_confidence_tier(
      ps$programs$similarity_q, ps$programs$connectedness,
      ps$settings$similarity_q_threshold, ps$settings$high_similarity_q,
      ps$settings$high_min_connectedness,
      effective_n_traits = ps$programs$effective_n_traits,
      min_effective_traits = ps$settings$min_effective_traits,
      similarity_z = ps$programs$similarity_z,
      high_min_similarity_z = ps$settings$high_min_similarity_z
    ))
  )
  # Programs below the size floor are dropped before any check.
  expect_true(all(ps$programs$n_snps_filtered >= ps$settings$min_module_size))
  expect_true(all(ps$dropped_programs$n_snps_filtered < ps$settings$min_module_size))
  expect_false(any(ps$dropped_programs$program %in% ps$programs$program))
  expect_true(all(ps$assigned$program %in% ps$programs$program))
  expect_true(all(c("mean_similarity", "frac_pairs_edge", "frac_pairs_abs_edge",
                    "median_shared_traits") %in% names(ps$background)))
  fit <- r$res$cluster_details$flash_fit
  expect_equal(ps$programs$factor_pve, as.numeric(fit$pve[ps$programs$program]))
  # Effective number of traits from the trait loadings, target row excluded.
  target_id <- as.character(r$res$parameters$target_trait_id)
  L <- fit$L_pm[rownames(fit$L_pm) != target_id, , drop = FALSE]
  expected_traits <- vapply(ps$programs$program, function(k) {
    p <- L[, k]^2 / sum(L[, k]^2)
    return(1 / sum(p^2))
  }, numeric(1))
  expect_equal(ps$programs$effective_n_traits, expected_traits)
  # Replication is reported for every program with members.
  has_members <- ps$programs$n_snps_filtered > 0
  expect_true(all(is.finite(ps$programs$replication[has_members])))
  expect_true(all(c("similarity_n_perm", "similarity_q_threshold",
                    "high_similarity_q", "high_min_connectedness",
                    "high_min_similarity_z", "min_effective_traits") %in%
                    names(ps$settings)))
  expect_false(any(c("min_excess_similarity", "min_excess_connectedness") %in%
                     names(ps$settings)))
  expect_false(any(c("stability_threshold", "strength_q_threshold",
                     "snp_redundancy_threshold") %in% names(ps$settings)))
  expect_setequal(
    names(ps),
    c("programs", "dropped_programs", "background", "assigned", "settings")
  )
})

test_that("summarise_ebmf_programs rows follow order_programs_by_confidence()", {
  r <- make_ebmf_result()
  ps <- summarise_ebmf_programs(r$res, n_rep = 0, verbose = FALSE)
  reordered <- order_programs_by_confidence(
    ps$programs[rev(seq_len(nrow(ps$programs))), , drop = FALSE]
  )
  expect_equal(reordered$program, ps$programs$program)
})

test_that("the similarity matrix excludes the target row", {
  r <- make_ebmf_result()
  target_id <- as.character(r$sim$trait_object$trait$id)
  scaled <- r$sim$trait_object
  on_target <- as.character(scaled$coloc_groups$trait_id) == target_id
  # Rescaling the target keeps its signs, so orientation and every other row
  # are unchanged; only the target row of X_star moves.
  scaled$coloc_groups$beta[on_target] <- scaled$coloc_groups$beta[on_target] * 3
  res2 <- cluster_for_test(scaled)
  expect_false(isTRUE(all.equal(
    r$res$x_star[target_id, ], res2$x_star[target_id, ]
  )))
  expect_equal(r$res$s_matrix, res2$s_matrix)
  # The target row is not in the EBMF fit either, so the fit does not move.
  expect_equal(r$res$cluster_membership, res2$cluster_membership)
})


test_that("the target row is left out of the EBMF fit and of the program profiles", {
  r <- make_ebmf_result()
  target_id <- as.character(r$sim$trait_object$trait$id)
  expect_true(target_id %in% rownames(r$res$x_star))
  expect_false(target_id %in% rownames(r$res$ebmf_input))
  expect_equal(r$res$ebmf_input, r$res$x_star[rownames(r$res$x_star) != target_id, , drop = FALSE])
  expect_false(target_id %in% rownames(r$res$cluster_details$flash_fit$L_pm))
  ex <- extract_program_loadings(r$res, valid_only = FALSE)
  expect_false(target_id %in% as.character(ex$profiles$feature_trait_id))
})


test_that("programs are oriented so their trait loadings agree with their loci", {
  snps <- paste0("s", 1:4)
  # Oriented z-scores of two background traits: t1 rises with the target's risk
  # allele at s1 and s2, t2 at s3.
  background <- rbind(t1 = c(3, 3, 0, NA), t2 = c(0, 0, 4, 0))
  colnames(background) <- snps
  f_pm <- cbind(c(1, 1, 0, 0), c(0, 0, 1, 0), c(0, 0, 0, 0), c(1, -1, 0, 0))
  l_pm <- cbind(c(-2, 0), c(0, 3), c(0, 0), c(2, 0))
  dimnames(f_pm) <- list(snps, NULL)
  dimnames(l_pm) <- list(c("t1", "t2"), NULL)
  fit <- list(F_pm = f_pm, L_pm = l_pm)
  signs <- gpmapr:::.program_orientation_signs(fit, 1:4, background = background)
  # 1: t1 rises at its SNPs but loads negative, so flip; 2: agrees; 3: no SNP
  # loading, +1; 4: a contrast program, which follows t1, the trait it loads.
  expect_equal(unname(signs), c(-1, 1, 1, 1))
  expect_equal(names(signs), as.character(1:4))
  # Without the background matrix, the largest-|loading| SNP decides.
  signs <- gpmapr:::.program_orientation_signs(fit, 1:4)
  expect_equal(unname(signs), c(1, 1, 1, 1))
})


test_that("extracted programs' trait loadings agree with the loci they summarise", {
  r <- make_ebmf_result()
  ex <- extract_program_loadings(r$res, valid_only = FALSE)
  x <- r$res$ebmf_input
  x[is.na(x)] <- 0
  for (pid in unique(ex$loadings$program_id)) {
    l <- ex$loadings[ex$loadings$program_id == pid, ]
    w <- abs(l$loading) * gpmapr:::.confidence_factor(l$lfsr)
    profile <- as.numeric(x[, l$snp_id, drop = FALSE] %*% w) / sum(w)
    p <- ex$profiles[ex$profiles$program_id == pid, ]
    loading <- p$loading * gpmapr:::.confidence_factor(p$lfsr)
    expect_gte(sum(loading * profile[match(as.character(p$feature_trait_id), rownames(x))], na.rm = TRUE), 0)
  }
})
