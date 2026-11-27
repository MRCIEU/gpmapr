#' @title Simulate a Trait Object With Planted SNP Modules
#' @description Generate a synthetic trait object (same shape as
#' `trait(id, include_associations = TRUE)`) with an optional planted latent
#' module structure over SNPs, for testing the univariate clustering pipeline.
#' The returned object feeds directly into `run_univariate_clustering()`, and
#' the accompanying ground truth supports recovery scoring via
#' `evaluate_univariate_simulation()`.
#'
#' By default the generative parameters are calibrated to the messy marginals
#' of a real pleiotropy matrix: driver effects are heavy-tailed across traits
#' (`effect_tail = 0.4`), background densities are heavy-tailed per trait
#' (`background_sparsity_sd = 1.2`), and the target row is dense and
#' significant at every SNP (`target_pattern = "dense"`). Unstructured
#' background associations are drawn from a standardised heavy-tailed
#' distribution scaled relative to the planted modules by
#' `background_effect_scale` (a relative effect-size parameter, not a
#' significance threshold). Simulations built this way are genuinely hard —
#' recovery is partial and noisy rather than trivially perfect, so the
#' validation gates and parameter trade-offs can actually be tested. Each
#' realism knob can be turned off individually (e.g. `background_effect_scale =
#' 0`).
#'
#' Structure: `n_coloc_groups` SNPs (one coloc group / locus each) define the
#' total number of SNPs (trait x SNP matrix columns). `K` module regions are
#' laid out left-to-right as **disjoint** (non-overlapping) SNP sets by default,
#' or, with `overlap = "nested"`, as a parent module (module 1) containing every
#' other module's SNPs as correlated subsets. SNPs not covered by any module
#' are unstructured background: sparse random pleiotropic profiles with no
#' shared latent structure.
#'
#' Effects: each module has `n_traits_per_module` driver traits with
#' `effect_size`-scale effects on their module's SNPs. A fraction
#' `trait_overlap` of each module's driver traits is **shared with the other
#' modules**: a shared trait drives every module that draws it, with per-module
#' effects that are correlated across modules (`trait_effect_corr`) but not
#' identical. This creates modules with distinct SNP sets but overlapping,
#' correlated trait signatures. Driver support is thinned by
#' `p_structural_zero` (structural zeros inside true support). Cells outside
#' true support receive background-scale noise effects with probability
#' `p_spurious`. Background traits activate on each SNP independently with
#' probability `p_active_background`, giving realistic marginal sparsity
#' without structure.
#'
#' Trait composition: the total number of traits (rows) is
#' `1` (target) + `n_driver_rows` (unique driver traits; fewer than
#' `sum(n_traits_per_module)` when `trait_overlap > 0` because shared traits
#' are counted once) + `n_background_traits`, or is fixed directly via
#' `n_traits`. All non-target traits are phenotype traits at normal density.
#'
#' Annotations: `module_annotations` optionally plants genes / tissues /
#' trait categories on each module's driver traits so enrichment machinery can
#' be verified; unplanted components draw randomly from built-in pools, and
#' `annotation_noise` controls contamination of planted labels.
#' @param n_coloc_groups Integer number of SNPs (= coloc groups) for the target trait.
#' @param K Integer number of planted modules. If `NULL`, `K` is inferred from
#'   the length of `module_sizes`, or set to `0` when `module_sizes` is `NULL`.
#'   `K = 0` gives the pure null (all SNPs unstructured).
#' @param module_sizes Optional integer vector of length `K`: SNPs per module
#'   region (disjoint regions, laid out left-to-right). Defaults to an equal
#'   split of the non-background SNPs.
#' @param n_background_snps Minimum number of trailing SNPs reserved as
#'   unstructured background.
#' @param overlap How the planted modules are arranged in SNP space:
#'   `"disjoint"` (default) gives every module its own contiguous, non-
#'   overlapping SNP set; `"nested"` makes the largest module (module 1) the
#'   parent and samples every other module's SNPs as a subset of it, so the
#'   smaller modules are contained inside the parent and may overlap one
#'   another; `"partial"` keeps disjoint cores but lets each module borrow a
#'   fraction (`overlap_fraction`) of the previous module's SNPs, so adjacent
#'   modules share boundary SNPs.
#' @param nested_effect_corr Correlation between a nested module's effects and
#'   the parent module's effects at SNPs shared by both, used when
#'   `overlap = "nested"`. Effects are generated as
#'   `z_child = corr*z_parent + sqrt(1-corr^2)*N(0,1)` per shared SNP, so a
#'   nested module is a correlated (not arbitrary) subset of the parent.
#'   Default 0.8.
#' @param n_traits_per_module Number of driver traits per module. Either a single
#'   positive integer applied to every module, or an integer vector of length
#'   `K` giving one value per module. Total driver positions =
#'   `sum(n_traits_per_module)`; the number of unique driver trait rows is
#'   smaller when `trait_overlap > 0`.
#' @param trait_overlap Fraction (0–1) of each module's driver traits that are
#'   shared with the other modules. `0` (default) gives every module an
#'   exclusive driver set (independent trait signatures); `0.5` shares half the
#'   drivers; `0.75` gives strongly overlapping signatures; `0.9` almost
#'   identical signatures. Shared traits drive every module that draws them.
#' @param trait_effect_corr Correlation between the effect sizes of a shared
#'   trait across the modules it drives. Effects are generated as
#'   `z1 ~ N(0,1)` and `z2 = corr*z1 + sqrt(1-corr^2)*N(0,1)`, so shared
#'   effects are correlated but identical only when `corr = 1`. Default 0.8.
#' @param driver_sharing Fraction (0–1) of each module's drivers whose support
#'   extends into the previous module's SNP set (a SNP-space mechanism, kept
#'   separate from `trait_overlap`). Zero (default) confines every driver's
#'   support to its own module's SNPs.
#' @param n_background_traits Number of unstructured background traits.
#' @param n_traits Optional total number of traits (rows) in the trait x SNP
#'   matrix, including the target trait. When provided,
#'   `n_background_traits` is derived as
#'   `n_traits - 1 - n_driver_rows` and must be non-negative. When
#'   `NULL` (default), `n_background_traits` is used directly.
#' @param effect_size Mean absolute z-score of driver effects inside their
#'   module. Either a single number applied to every module, or a numeric
#'   vector of length `K` giving one value per module. Varying effect sizes
#'   across modules breaks the exchangeability of same-signature modules so
#'   that methods which operate in trait space (e.g. EBMF) can separate them.
#'   Defaults to `6`, matching the median observed |z| of real coloc cells.
#' @param noise_sd Standard deviation of noise effects added to target,
#'   driver, and background trait observations.
#' @param sign_pattern Driver-sign regime: `"coherent"` (all drivers positive),
#'   `"flipped"` (signs alternate across drivers within a module, so
#'   anti-correlated profiles share a module), `"random"` (independent signs).
#' @param p_structural_zero Probability that a cell inside a module's true
#'   support is absent entirely (structural zero). Either a single number or a
#'   numeric vector of length `K`.
#' @param p_spurious Probability that a cell outside true support carries a
#'   small noise effect rather than being absent.
#' @param p_active_background Per-SNP activation probability for background
#'   trait profiles.
#' @param background_sparsity_sd Standard deviation (on the log scale) of
#'   per-trait multipliers on the background activation probabilities. Zero
#'   gives every background trait the same density; positive values
#'   draw heavy-tailed per-trait rates so most background traits are observed
#'   at only a couple of SNPs while a tail is much denser, matching the
#'   per-trait sparsity distribution of real pleiotropy matrices. The
#'   multipliers are normalised to mean 1, so this varies the *shape* of the
#'   per-trait density distribution at a constant mean density.
#'   Default 1.2.
#' @param background_corr How strongly background traits share low-rank
#'   structure over SNPs, between 0 and 1. At `0` (default) background effects
#'   are independent with random signs, so they contribute nothing to SNP-SNP
#'   similarity and the induced similarity graph sits near zero. Real
#'   pleiotropy matrices have correlated background traits and a similarity
#'   baseline around 0.35 even with the target row removed; raising this is
#'   what reproduces that. See `simulated_graph_diagnostics()`.
#' @param n_bg_factors Number of latent components making up the shared
#'   background structure when `background_corr > 0`. Default 4.
#' @param snp_pleiotropy_sd Standard deviation (on the log scale) of per-SNP
#'   multipliers on the background activation probabilities -- the column-wise
#'   analogue of `background_sparsity_sd`, normalised to mean 1. Zero (default)
#'   observes every SNP at about the same number of traits. Real SNPs vary
#'   widely, and that heterogeneity is what produces both sparse SNPs with high
#'   pairwise cosines and SNP pairs sharing no traits at all. See
#'   `simulated_graph_diagnostics()`.
#' @param background_effect_scale Relative magnitude of unstructured
#'   background (and spurious off-support) associations compared with the
#'   planted module effect size. Background magnitudes are drawn from a
#'   standardised heavy-tailed distribution with typical magnitude ~1 and
#'   scaled by `background_effect_scale * effect_size`, so e.g. with
#'   `effect_size = 6`, `background_effect_scale = 0.75` gives background hits
#'   with typical magnitude ~4.5, some below and some above. This is a
#'   relative effect-size parameter, not a significance threshold: it changes
#'   the *distribution* of background magnitudes without clipping or
#'   guaranteeing significance. Default 0.75.
#' @param effect_tail Standard deviation (on the log scale) of a per-*trait*
#'   lognormal multiplier applied to a driver trait's effects across all of its
#'   module's SNPs. Zero keeps every driver trait at (approximately)
#'   the same `effect_size`; positive values give the heavy-tailed
#'   across-trait heterogeneity of real modules (different driver traits have
#'   different typical effect sizes) while preserving the correlation of a
#'   trait's values across the SNPs it drives. Default 0.4.
#' @param target_pattern Target-trait row regime: `"dense"` (default) gives
#'   the target trait a significant, heavy-tailed positive z-score at **every**
#'   SNP (magnitude `effect_size[1] * lognormal(0, 0.5)`), matching a real
#'   target-trait row in the oriented frame — informative about nothing but its
#'   own strength; `"module"` gives the target trait elevated signal at module
#'   SNPs and noise elsewhere.
#' @param overlap_fraction Fraction of each module's SNPs (for `overlap =
#'   "partial"`) borrowed from the previous module's core, giving modules
#'   soft SNP boundaries and non-empty `multi_module_snps` without full
#'   nesting. Defaults to `0.2`; only used when `overlap = "partial"`.
#' @param snps_per_trait Optional range `c(min, max)`; trait rows exceeding the
#'   maximum have excess observations randomly removed (approximate caps;
#'   minima are not enforced).
#' @param traits_per_snp Optional range `c(min, max)`; SNP columns exceeding the
#'   maximum have excess observations randomly removed.
#' @param module_annotations Optional list of length `K` (shorter lists are
#'   padded with `NULL`). Each element is a list with any of `genes`,
#'   `tissues`, `trait_categories`; these are planted on the module's driver
#'   trait rows (`NULL` elements draw randomly).
#' @param annotation_noise Probability that any single planted annotation is
#'   replaced by a random draw from the corresponding pool.
#' @param log_se_sd Standard deviation (on the log scale) of per-cell standard
#'   errors, drawn as `se = exp(N(0, log_se_sd))`. Zero (default) gives
#'   `se = 1` everywhere, so beta equals the z-score. Positive values emulate
#'   heterogeneous GWAS sample sizes: observed betas keep their raw scale while
#'   z-scores become noisy rescalings of them.
#' @param snp_driver_groups Number of sub-groups (`>= 1`) into which each
#'   module's SNPs are partitioned. Group g responds only to driver-subset g
#'   of the module, so with `snp_driver_groups > 1` SNPs within a module no
#'   longer share one uniform driver pattern: each module becomes several
#'   distinct sub-patterns instead of a single rank-1 axis. This breaks the
#'   exchangeability that lets factor models merge otherwise identical modules
#'   at no cost, and is closer to real biology where variants in a pathway tap
#'   different subsets of it.
#' @param seed Optional RNG seed; a random one is drawn and recorded when `NULL`.
#' @return A list with:
#'   \itemize{
#'     \item trait_object: simulated trait result usable by
#'       `run_univariate_clustering()`
#'     \item ground_truth: list with `module_of_snp` (named vector, `0` =
#'       background; each SNP is labelled by its most specific module), 
#'       `multi_module_snps` (SNP names shared by more than one module; empty
#'       for `overlap = "disjoint"`), `module_memberships` (SNP index list),
#'       `driver_traits` (per-module trait names, including shared traits),
#'       `driver_overlap` (K x K matrix of the fraction of each module's driver
#'       traits shared with every other module), `planted_annotations`, `seed`,
#'       and `parameters`
#'   }
#' @export
simulate_trait <- function(n_coloc_groups = 100,
                           K = NULL,
                           module_sizes = NULL,
                           n_background_snps = 0,
                           overlap = "disjoint",
                           nested_effect_corr = 0.8,
                           n_traits_per_module = NULL,
                           trait_overlap = 0,
                           trait_effect_corr = 0.8,
                           driver_sharing = 0,
                           n_background_traits = 40L,
                           n_traits = NULL,
                           effect_size = 6,
                           noise_sd = 0.5,
                           sign_pattern = c("coherent", "flipped", "random"),
                           p_structural_zero = 0.4,
                           p_spurious = 0.05,
                           p_active_background = 0.08,
                           background_sparsity_sd = 1.2,
                           background_effect_scale = 0.75,
                           background_corr = 0,
                           n_bg_factors = 4L,
                           snp_pleiotropy_sd = 0,
                           effect_tail = 0.4,
                           target_pattern = c("dense", "module"),
                           overlap_fraction = 0.2,
                           snps_per_trait = NULL,
                           traits_per_snp = NULL,
                           module_annotations = NULL,
                           annotation_noise = 0.1,
                           log_se_sd = 0,
                           snp_driver_groups = 1,
                           seed = NULL) {
  sign_pattern <- match.arg(sign_pattern)
  overlap <- match.arg(overlap, c("disjoint", "nested", "partial"))
  target_pattern <- match.arg(target_pattern)

  if (!is.numeric(n_coloc_groups) || length(n_coloc_groups) != 1 ||
        n_coloc_groups < 2 || n_coloc_groups != floor(n_coloc_groups)) {
    stop("n_coloc_groups must be an integer >= 2")
  }
  if (is.null(K)) {
    K <- if (is.null(module_sizes)) 0L else length(module_sizes)
  }
  if (!is.numeric(K) || length(K) != 1 || !is.finite(K) || K < 0 ||
      K != floor(K)) {
    stop("K must be a non-negative integer")
  }
  n_snps <- as.integer(n_coloc_groups)
  K <- as.integer(K)

  if (K == 0) {
    n_traits_per_module <- integer(0)
  } else if (is.null(n_traits_per_module)) {
    n_traits_per_module <- rep(10L, K)
  } else {
    if (length(n_traits_per_module) == 1L) {
      n_traits_per_module <- rep(n_traits_per_module, K)
    }
    if (length(n_traits_per_module) != K) {
      stop("n_traits_per_module must have length 1 or ", K)
    }
    if (any(n_traits_per_module < 1) ||
        any(n_traits_per_module != floor(n_traits_per_module))) {
      stop("n_traits_per_module must be integers >= 1 (single value or one per module)")
    }
    n_traits_per_module <- as.integer(n_traits_per_module)
  }
  if (!is.numeric(trait_overlap) || length(trait_overlap) != 1L ||
      !is.finite(trait_overlap) || trait_overlap < 0 || trait_overlap > 1) {
    stop("trait_overlap must be a number between 0 and 1")
  }
  if (!is.numeric(trait_effect_corr) || length(trait_effect_corr) != 1L ||
      !is.finite(trait_effect_corr) ||
      trait_effect_corr < -1 || trait_effect_corr > 1) {
    stop("trait_effect_corr must be a number between -1 and 1")
  }
  n_shared <- if (K > 0) as.integer(round(n_traits_per_module * trait_overlap)) else integer(0)
  n_specific <- if (K > 0) n_traits_per_module - n_shared else integer(0)
  n_shared_pool <- if (K > 0) max(n_shared) else 0L
  n_driver_rows <- if (K > 0) n_shared_pool + sum(n_specific) else 0L

  if (!is.null(n_traits)) {
    if (!is.numeric(n_traits) || length(n_traits) != 1L || !is.finite(n_traits) ||
        n_traits < 1L + n_driver_rows || n_traits != floor(n_traits)) {
      stop("n_traits must be a single integer >= 1 + n_driver_rows (",
           1L + n_driver_rows, ")")
    }
    n_background_traits <- as.integer(n_traits) - 1L - n_driver_rows
  }
  if (!is.numeric(n_background_traits) || length(n_background_traits) != 1L ||
      !is.finite(n_background_traits) || n_background_traits < 0 ||
      n_background_traits != floor(n_background_traits)) {
    stop("n_background_traits must be a non-negative integer")
  }
  n_background_traits <- as.integer(n_background_traits)
  if (!is.numeric(n_background_snps) || length(n_background_snps) != 1L ||
      !is.finite(n_background_snps) || n_background_snps < 0 ||
      n_background_snps != floor(n_background_snps)) {
    stop("n_background_snps must be a non-negative integer")
  }
  n_background_snps <- as.integer(n_background_snps)
  if (!is.numeric(nested_effect_corr) || length(nested_effect_corr) != 1L ||
      !is.finite(nested_effect_corr) ||
      nested_effect_corr < -1 || nested_effect_corr > 1) {
    stop("nested_effect_corr must be a number between -1 and 1")
  }
  if (!is.numeric(driver_sharing) || length(driver_sharing) != 1L ||
      !is.finite(driver_sharing) || driver_sharing < 0 || driver_sharing > 1) {
    stop("driver_sharing must be a number between 0 and 1")
  }
  if (!is.numeric(snp_driver_groups) || length(snp_driver_groups) != 1L ||
      !is.finite(snp_driver_groups) || snp_driver_groups < 1 ||
      snp_driver_groups != floor(snp_driver_groups) ||
      any(snp_driver_groups > n_traits_per_module)) {
    stop("snp_driver_groups must be an integer between 1 and n_traits_per_module")
  }
  snp_driver_groups <- as.integer(snp_driver_groups)
  if (!is.numeric(noise_sd) || length(noise_sd) != 1L ||
      !is.finite(noise_sd) || noise_sd < 0) {
    stop("noise_sd must be a non-negative finite number")
  }
  if (!is.numeric(log_se_sd) || length(log_se_sd) != 1L ||
      !is.finite(log_se_sd) || log_se_sd < 0) {
    stop("log_se_sd must be a non-negative finite number")
  }
  scalar_nonneg <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0) {
      stop(name, " must be a non-negative finite number")
    }
  }
  scalar_nonneg(effect_tail, "effect_tail")
  scalar_nonneg(background_sparsity_sd, "background_sparsity_sd")
  scalar_nonneg(background_effect_scale, "background_effect_scale")
  if (!is.numeric(overlap_fraction) || length(overlap_fraction) != 1L ||
      !is.finite(overlap_fraction) || overlap_fraction < 0 ||
      overlap_fraction > 1) {
    stop("overlap_fraction must be a number between 0 and 1")
  }
  probabilities <- c(
    p_spurious, p_active_background, annotation_noise
  )
  if (any(!is.finite(probabilities)) || any(probabilities < 0) ||
      any(probabilities > 1)) {
    stop("p_spurious, p_active_background, and annotation_noise must be between 0 and 1")
  }

  effect_size <- .expand_per_module_parameter(
    effect_size, K, "effect_size", allow_empty = TRUE
  )
  p_structural_zero <- .expand_per_module_parameter(
    p_structural_zero, K, "p_structural_zero", allow_empty = TRUE
  )
  if (any(p_structural_zero > 1)) {
    stop("p_structural_zero must be between 0 and 1")
  }

  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1) {
      stop("seed must be a single number")
    }
    seed <- as.integer(seed)
  } else {
    seed <- sample.int(.Machine$integer.max, 1L)
  }
  set.seed(seed)

  geometry <- .plant_module_regions(
    n_snps = n_snps,
    K = K,
    module_sizes = module_sizes,
    n_background_snps = n_background_snps,
    overlap = overlap,
    overlap_fraction = overlap_fraction
  )

  module_of <- rep(0L, n_snps)
  fill_order <- order(
    vapply(geometry$memberships, length, integer(1)),
    seq_len(K)
  )
  for (m in fill_order) {
    unfilled <- module_of[geometry$memberships[[m]]] == 0L
    module_of[geometry$memberships[[m]][unfilled]] <- m
  }

  snp_z <- NULL
  if (identical(overlap, "nested") && K > 0) {
    z_parent <- rep(NA_real_, n_snps)
    parent_idx <- geometry$memberships[[1]]
    z_parent[parent_idx] <- stats::rnorm(length(parent_idx))
    snp_z <- vector("list", K)
    snp_z[[1]] <- z_parent
    for (m in 2:K) {
      idx <- geometry$memberships[[m]]
      snp_z[[m]] <- rep(NA_real_, n_snps)
      snp_z[[m]][idx] <- nested_effect_corr * z_parent[idx] +
        sqrt(1 - nested_effect_corr^2) * stats::rnorm(length(idx))
    }
  }

  n_bg_traits <- n_background_traits
  trait_ids <- 1:(1 + n_driver_rows + n_bg_traits)
  target_tid <- 1L
  driver_tids <- if (n_driver_rows > 0) 2:(1 + n_driver_rows) else integer(0)
  bg_tids <- if (n_bg_traits > 0) seq_len(n_bg_traits) + 1L + n_driver_rows else integer(0)

  roster <- .build_trait_roster(K, n_shared, n_specific)
  driver_module <- roster$module
  trait_first_module <- if (n_driver_rows > 0) {
    vapply(seq_len(n_driver_rows), function(r) {
      min(roster$module[roster$trait_row == r])
    }, integer(1))
  } else {
    integer(0)
  }

  M <- matrix(NA_real_, nrow = length(trait_ids), ncol = n_snps,
              dimnames = list(as.character(trait_ids), .sim_variant_ids(n_snps)))
  snp_module <- module_of

  if (identical(target_pattern, "module")) {
    target_signal <- ifelse(
      snp_module > 0,
      effect_size[pmax(snp_module, 1)] * ifelse(snp_module %% 2 == 1, 1, -1),
      0
    )
    M[as.character(target_tid), ] <- target_signal +
      stats::rnorm(n_snps, 0, noise_sd)
  } else {
    # Dense target: significant, heavy-tailed z at every SNP, positive in the
    # oriented frame (matching a real target-trait row after orientation).
    target_vals <- effect_size[1] * stats::rlnorm(n_snps, 0, 0.5) +
      stats::rnorm(n_snps, 0, noise_sd)
    M[as.character(target_tid), ] <- target_vals
  }

  trait_signs <- switch(sign_pattern,
    coherent = rep(1L, n_driver_rows),
    flipped = vapply(seq_len(n_driver_rows), function(r) {
      slot <- min(roster$slot[roster$trait_row == r])
      ifelse(slot %% 2 == 1, 1L, -1L)
    }, integer(1)),
    random = sample(c(-1L, 1L), n_driver_rows, replace = TRUE)
  )

  roster$effect_mult <- trait_signs[roster$trait_row]
  if (n_driver_rows > 0 && any(roster$is_shared)) {
    for (r in seq_len(n_driver_rows)) {
      pos <- which(roster$trait_row == r)
      if (length(pos) > 1) {
        z <- numeric(length(pos))
        z[1] <- stats::rnorm(1)
        for (k in 2:length(pos)) {
          z[k] <- trait_effect_corr * z[k - 1] +
            sqrt(1 - trait_effect_corr^2) * stats::rnorm(1)
        }
        roster$effect_mult[pos] <- trait_signs[r] * z
      }
    }
  }

  driver_group_of_snp <- NULL
  if (n_driver_rows > 0) {
    n_shared_per_module <- floor(n_traits_per_module * driver_sharing)
    n_groups <- max(1L, as.integer(snp_driver_groups))
    snp_groups <- vector("list", K)
    if (n_groups > 1) {
      for (m in seq_len(K)) {
        idx <- geometry$memberships[[m]]
        g <- cut(seq_along(idx), breaks = n_groups, labels = FALSE)
        snp_groups[[m]] <- stats::setNames(g, colnames(M)[idx])
      }
      # The finer level of the planted truth. With snp_driver_groups > 1 each
      # module is split into sub-groups that different driver traits act on, so
      # the truth is hierarchical and a method that recovers the sub-groups is
      # not wrong -- scoring it only against module_of_snp reports that as a
      # failure. evaluate_univariate_simulation() scores against both levels.
      driver_group_of_snp <- stats::setNames(
        rep(0L, ncol(M)), colnames(M)
      )
      for (m in seq_len(K)) {
        g <- snp_groups[[m]]
        if (!is.null(g)) {
          driver_group_of_snp[names(g)] <- as.integer(m * 100L + g)
        }
      }
    }
    drivers_per_group <- n_traits_per_module / n_groups
    for (r in seq_len(n_driver_rows)) {
      row <- as.character(driver_tids[r])
      pos <- which(roster$trait_row == r)
      filled <- integer(0)
      for (k in seq_along(pos)) {
        m <- roster$module[pos[k]]
        slot0 <- roster$slot[pos[k]] - 1L
        in_module <- geometry$memberships[[m]]
        if (m > 1 && slot0 < n_shared_per_module[m]) {
          in_module <- union(in_module, geometry$memberships[[m - 1]])
        }
        if (n_groups > 1) {
          driver_group <- min(n_groups, floor(slot0 / drivers_per_group[m]) + 1)
          grp <- snp_groups[[m]][as.character(colnames(M)[in_module])]
          keep <- !is.na(grp) & grp == driver_group
          in_module <- in_module[keep]
          if (length(in_module) == 0) {
            in_module <- geometry$memberships[[m]][1]
          }
        }
        in_module <- setdiff(in_module, filled)
        if (length(in_module) > 0) {
          fill_prob <- 1 - p_structural_zero[m]
          effect_z <- if (!is.null(snp_z)) {
            zv <- z_parent[in_module]
            if (m > 1) {
              in_mod <- in_module %in% geometry$memberships[[m]]
              zv[in_mod] <- snp_z[[m]][in_module[in_mod]]
            }
            zv
          } else {
            rep(1, length(in_module))
          }
          n_fill <- length(in_module)
          active <- stats::runif(n_fill) < fill_prob
          # effect_tail is a per-TRAIT-ROW scale (shared across the module's
          # SNPs) so that a driver trait's values stay correlated across the
          # SNPs it drives — an independent per-cell multiplier would destroy
          # that shared signal. Per-cell noise_sd keeps within-module spread.
          trait_scale <- if (effect_tail > 0) {
            stats::rlnorm(1, 0, effect_tail)
          } else {
            1
          }
          vals <- effect_size[m] * roster$effect_mult[pos[k]] * effect_z *
            trait_scale + stats::rnorm(n_fill, 0, noise_sd)
          M[row, in_module] <- ifelse(active, vals, NA_real_)
          filled <- c(filled, in_module)
        }
      }
      off_module <- setdiff(seq_len(n_snps), filled)
      spur <- stats::runif(length(off_module)) < p_spurious
      vals <- rep(NA_real_, length(off_module))
      if (any(spur)) {
        # Spurious associations are background-scale hits with random sign.
        vals[spur] <- .sim_background_effects(
          sum(spur), background_effect_scale, effect_size[1]
        )
      }
      M[row, off_module] <- vals
    }
  }
  if (n_bg_traits > 0) {
    bg_rate_mult <- if (background_sparsity_sd > 0) {
      # Normalised to mean 1. Without dividing by exp(sd^2/2) the lognormal
      # multiplier also raises the *mean* background density (about 2x at
      # sd = 1.2 and 5x at sd = 1.8), so the background_sparsity_sd axis would
      # confound per-trait heterogeneity with overall density instead of
      # varying shape at a constant mean.
      stats::rlnorm(n_bg_traits, 0, background_sparsity_sd) /
        exp(background_sparsity_sd^2 / 2)
    } else {
      NULL
    }
    # Shared low-rank structure across background traits. Drawn once and reused
    # by every background row, so two SNPs loading on the same component are
    # similar to each other. Without this, background effects are independent
    # and random-signed and contribute nothing at all to SNP-SNP similarity,
    # which leaves the simulated similarity graph near zero while a real one
    # sits around 0.35.
    bg_components <- .sim_background_components(
      n_snps = n_snps,
      n_bg_traits = n_bg_traits,
      n_bg_factors = n_bg_factors,
      background_corr = background_corr
    )
    # Per-SNP pleiotropy multiplier, the column-wise analogue of
    # bg_rate_mult. Real SNPs differ enormously in how many traits they
    # associate with, and that heterogeneity is what produces sparse SNPs whose
    # few shared traits give high pairwise cosines, alongside pairs that share
    # no traits at all. Without it every SNP is observed at about the same
    # number of traits and the similarity distribution has no upper tail.
    snp_rate_mult <- if (snp_pleiotropy_sd > 0) {
      stats::rlnorm(n_snps, 0, snp_pleiotropy_sd) /
        exp(snp_pleiotropy_sd^2 / 2)
    } else {
      rep(1, n_snps)
    }
    for (t in seq_along(bg_tids)) {
      row <- as.character(bg_tids[t])
      base_prob <- p_active_background
      act_prob <- if (!is.null(bg_rate_mult)) {
        base_prob * bg_rate_mult[t]
      } else {
        base_prob
      }
      act <- stats::runif(n_snps) < pmin(1, act_prob * snp_rate_mult)
      vals <- rep(NA_real_, n_snps)
      # Background magnitudes come from the standardised heavy-tailed
      # distribution scaled relative to the module effect size; they are not
      # floored at a significance threshold.
      n_act <- sum(act)
      if (n_act > 0) {
        vals[act] <- .sim_background_effects(
          n_act, background_effect_scale, effect_size[1],
          shared = if (is.null(bg_components)) NULL else bg_components[t, act]
        )
      }
      M[row, ] <- vals
    }
  }

  M <- .cap_matrix_density(M, snps_per_trait, traits_per_snp,
                           protected_row = as.character(target_tid))

  annotations <- .sim_trait_annotations(
    trait_ids = trait_ids,
    target_tid = target_tid,
    driver_tids = driver_tids,
    trait_first_module = trait_first_module,
    bg_tids = bg_tids,
    module_annotations = module_annotations,
    annotation_noise = annotation_noise,
    K = K
  )

  se_matrix <- matrix(
    exp(stats::rnorm(length(M), 0, log_se_sd)),
    nrow = nrow(M),
    ncol = ncol(M),
    dimnames = dimnames(M)
  )

  cg <- .sim_coloc_groups_from_matrix(M, annotations, se_matrix)
  trait_object <- list(
    trait = list(
      id = target_tid,
      trait = "SIMULATED",
      trait_name = "Simulated target trait",
      source_url = NA_character_
    ),
    coloc_groups = cg
  )

  memberships_named <- lapply(geometry$memberships, function(idx) colnames(M)[idx])
  multi_snps <- names(which(table(unlist(memberships_named)) > 1))

  driver_names <- lapply(seq_len(K), function(m) {
    rows <- unique(roster$trait_row[roster$module == m])
    return(annotations$trait_name[driver_tids[rows]])
  })

  driver_overlap <- .driver_overlap_matrix(roster, K)

  return(list(
    trait_object = trait_object,
    ground_truth = list(
      module_of_snp = stats::setNames(module_of, colnames(M)),
      # NULL unless snp_driver_groups > 1; otherwise the finer partition, with
      # 0 for background SNPs and m*100 + g for SNP group g of module m.
      driver_group_of_snp = driver_group_of_snp,
      multi_module_snps = multi_snps,
      module_memberships = memberships_named,
      driver_traits = stats::setNames(driver_names, sprintf("module_%d", seq_len(K))),
      driver_overlap = driver_overlap,
      planted_annotations = module_annotations,
      seed = seed,
      parameters = list(
        n_coloc_groups = n_snps,
        K = K,
        module_sizes = geometry$sizes,
        n_background_snps_reserved = n_background_snps,
        n_background_snps_actual = sum(module_of == 0L),
        overlap = overlap,
        nested_effect_corr = nested_effect_corr,
        n_traits_per_module = n_traits_per_module,
        trait_overlap = trait_overlap,
        trait_effect_corr = trait_effect_corr,
        n_shared = n_shared,
        n_specific = n_specific,
        n_driver_rows = n_driver_rows,
        driver_sharing = driver_sharing,
        n_background_traits = n_bg_traits,
        n_traits = as.integer(1L + n_driver_rows + n_bg_traits),
        effect_size = effect_size,
        noise_sd = noise_sd,
        sign_pattern = sign_pattern,
        p_structural_zero = p_structural_zero,
        p_spurious = p_spurious,
        p_active_background = p_active_background,
        background_sparsity_sd = background_sparsity_sd,
        background_effect_scale = background_effect_scale,
        background_corr = background_corr,
        n_bg_factors = as.integer(n_bg_factors),
        snp_pleiotropy_sd = snp_pleiotropy_sd,
        effect_tail = effect_tail,
        target_pattern = target_pattern,
        overlap_fraction = overlap_fraction,
        annotation_noise = annotation_noise,
        log_se_sd = log_se_sd,
        snp_driver_groups = snp_driver_groups
      )
    )
  ))
}


.expand_per_module_parameter <- function(x, K, name, allow_empty = FALSE) {
  if (!is.numeric(x) || length(x) == 0 || anyNA(x) || any(!is.finite(x))) {
    stop(name, " must be a non-NA numeric vector")
  }
  if (length(x) == 1L) {
    x <- rep(x, max(K, 1L))
  } else if (length(x) != K) {
    stop(name, " must have length 1 or ", K)
  }
  if (any(x < 0)) {
    stop(name, " must be non-negative")
  }
  return(x)
}


.sim_background_effects <- function(n, background_effect_scale, effect_size,
                                    shared = NULL) {
  # Relative-to-module background magnitudes. Draws from a standardised
  # heavy-tailed distribution (exponential with mean ~1, independent of the
  # module effect size) and scales it by background_effect_scale * effect_size,
  # so background_effect_scale is interpretable regardless of effect_size.
  # This sets the *distribution* of background magnitudes; it is not a
  # significance floor, so no hard minimum z-score is imposed.
  #
  # `shared` is the trait's value on the low-rank background structure at each
  # active SNP. When supplied it sets the sign (and tilts the magnitude), which
  # is what makes two SNPs loading on the same component similar. When NULL the
  # signs are independent, reproducing the original behaviour exactly.
  if (n <= 0) {
    return(numeric(0))
  }
  mag <- background_effect_scale * effect_size * stats::rexp(n, rate = 1)
  if (is.null(shared)) {
    return(sign(stats::rnorm(n)) * mag)
  }
  signal <- as.numeric(shared) + stats::rnorm(n)
  return(sign(signal) * mag)
}


# Low-rank structure shared across background traits: n_bg_factors latent
# components over SNPs, with each background trait loading on them. Returns a
# n_bg_traits x n_snps matrix scaled so background_corr controls how strongly
# the shared structure dominates the independent noise in
# .sim_background_effects(). background_corr = 0 returns NULL, which restores
# the original independent random-sign background.
.sim_background_components <- function(n_snps, n_bg_traits, n_bg_factors,
                                       background_corr) {
  if (!is.finite(background_corr) || background_corr <= 0 ||
        n_bg_traits <= 0 || n_bg_factors <= 0) {
    return(NULL)
  }
  n_bg_factors <- as.integer(min(n_bg_factors, n_snps))

  # A general pleiotropy axis, positive for every trait and every SNP. After
  # the matrix is oriented to the target trait this is what gives the
  # similarity graph a positive baseline. It is kept separate from, and
  # stronger than, the specific components because a purely random low-rank
  # structure correlates SNP pairs with random sign, so the mean similarity
  # averages to zero -- the regime the simulator was in before, and not the one
  # real data is in.
  general <- outer(
    abs(stats::rnorm(n_bg_traits)) + 0.5,
    abs(stats::rnorm(n_snps)) + 0.5
  )
  general <- general / mean(general)

  # Specific components: block structure that makes particular SNP sets cohere
  # beyond the general axis.
  specific <- (
    matrix(stats::rnorm(n_bg_traits * n_bg_factors), nrow = n_bg_traits) %*%
      matrix(stats::rnorm(n_bg_factors * n_snps), nrow = n_bg_factors)
  ) / sqrt(n_bg_factors)

  # background_corr -> 1 makes the shared structure dominate the unit-variance
  # noise added in .sim_background_effects(), so the sign of a background cell
  # becomes essentially determined by the structure rather than independent.
  strength <- background_corr / sqrt(max(1e-8, 1 - background_corr^2))
  return(strength * (general + specific))
}


.build_trait_roster <- function(K, n_shared, n_specific) {
  if (K == 0) {
    return(data.frame(
      trait_row = integer(0), module = integer(0), slot = integer(0),
      is_shared = logical(0), stringsAsFactors = FALSE
    ))
  }
  rows <- list()
  n_shared_pool <- max(n_shared)
  if (n_shared_pool > 0) {
    for (p in seq_len(n_shared_pool)) {
      for (m in which(n_shared >= p)) {
        rows[[length(rows) + 1L]] <- data.frame(
          trait_row = p, module = m, slot = p, is_shared = TRUE,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  row_counter <- n_shared_pool
  for (m in seq_len(K)) {
    if (n_specific[m] > 0) {
      for (j in seq_len(n_specific[m])) {
        row_counter <- row_counter + 1L
        rows[[length(rows) + 1L]] <- data.frame(
          trait_row = row_counter, module = m,
          slot = n_shared[m] + j, is_shared = FALSE,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(rows) == 0) {
    return(data.frame(
      trait_row = integer(0), module = integer(0), slot = integer(0),
      is_shared = logical(0), stringsAsFactors = FALSE
    ))
  }
  return(do.call(rbind, rows))
}


.driver_overlap_matrix <- function(roster, K) {
  if (K == 0) {
    return(matrix(numeric(0), nrow = 0, ncol = 0))
  }
  traits_by_mod <- lapply(seq_len(K), function(m) {
    unique(roster$trait_row[roster$module == m])
  })
  mat <- matrix(0, nrow = K, ncol = K)
  for (i in seq_len(K)) {
    for (j in seq_len(K)) {
      mat[i, j] <- length(intersect(traits_by_mod[[i]], traits_by_mod[[j]])) /
        length(traits_by_mod[[i]])
    }
  }
  return(mat)
}


.plant_module_regions <- function(n_snps, K, module_sizes, n_background_snps,
                                  overlap = "disjoint", overlap_fraction = 0.2) {
  if (K == 0) {
    return(list(regions = list(), memberships = list(), sizes = integer(0),
                overlap = overlap))
  }
  capacity <- n_snps - max(0L, as.integer(n_background_snps))
  if (capacity < K) {
    stop("not enough SNPs for ", K, " modules given n_background_snps")
  }
  if (is.null(module_sizes)) {
    base <- capacity %/% K
    rem <- capacity %% K
    sizes <- rep(base, K)
    sizes[seq_len(rem)] <- sizes[seq_len(rem)] + 1L
  } else {
    if (!is.numeric(module_sizes) || length(module_sizes) != K ||
          any(module_sizes < 2) || any(module_sizes != floor(module_sizes))) {
      stop("module_sizes must be a vector of ", K, " integers >= 2")
    }
    sizes <- as.integer(module_sizes)
  }

  if (identical(overlap, "nested")) {
    if (any(sizes[1] < sizes[-1])) {
      stop("for overlap = 'nested', module_sizes[1] must be the largest module (the parent)")
    }
    if (sizes[1] > capacity) {
      stop("modules need ", sizes[1], " SNPs for the parent module but only ",
           capacity, " available")
    }
    memberships <- vector("list", K)
    memberships[[1]] <- seq_len(sizes[1])
    if (K > 1) {
      for (m in 2:K) {
        memberships[[m]] <- sort(sample(memberships[[1]], sizes[m], replace = FALSE))
      }
    }
    return(list(
      regions = memberships,
      memberships = memberships,
      sizes = sizes,
      overlap = overlap
    ))
  }

    consumed <- sum(sizes)
  if (consumed > n_snps) {
    stop("modules need ", consumed, " SNPs but only ", n_snps, " available")
  }

  regions <- vector("list", K)
  start <- 1L
  for (m in seq_len(K)) {
    end <- start + sizes[m] - 1L
    regions[[m]] <- start:end
    start <- end + 1L
  }

  if (identical(overlap, "partial")) {
    # Disjoint cores, but each module m > 1 additionally claims a fraction of
    # the previous module's core, so adjacent modules share boundary SNPs.
    memberships <- vector("list", K)
    memberships[[1]] <- regions[[1]]
    for (m in seq_len(K)[-1]) {
      n_borrow <- as.integer(round(overlap_fraction * sizes[m]))
      borrowed <- integer(0)
      if (n_borrow > 0) {
        borrowed <- sample(
          regions[[m - 1]],
          min(n_borrow, length(regions[[m - 1]]))
        )
      }
      memberships[[m]] <- sort(union(regions[[m]], borrowed))
    }
    return(list(
      regions = regions,
      memberships = memberships,
      sizes = sizes,
      overlap = overlap
    ))
  }

  memberships <- regions
  return(list(
    regions = regions,
    memberships = memberships,
    sizes = sizes,
    overlap = overlap
  ))
}


.sim_variant_ids <- function(n) {
  return(sprintf("1:%d:A:G", seq_len(n) * 1000L))
}


.cap_matrix_density <- function(M, snps_per_trait, traits_per_snp, protected_row = NULL) {
  if (!is.null(snps_per_trait)) {
    if (length(snps_per_trait) != 2 || any(snps_per_trait < 0)) {
      stop("snps_per_trait must be c(min, max)")
    }
    counts <- rowSums(!is.na(M))
    over <- counts > snps_per_trait[2]
    if (!is.null(protected_row)) {
      over[protected_row] <- FALSE
    }
    for (r in rownames(M)[over]) {
      drop <- sample(which(!is.na(M[r, ])), counts[r] - snps_per_trait[2])
      M[r, drop] <- NA_real_
    }
  }
  if (!is.null(traits_per_snp)) {
    if (length(traits_per_snp) != 2 || any(traits_per_snp < 0) ||
        any(!is.finite(traits_per_snp)) ||
        traits_per_snp[2] != floor(traits_per_snp[2])) {
      stop("traits_per_snp must be c(min, max)")
    }
    counts <- colSums(!is.na(M))
    over <- counts > traits_per_snp[2]
    for (c in colnames(M)[over]) {
      max_count <- as.integer(traits_per_snp[2])
      protected_idx <- if (!is.null(protected_row)) {
        match(protected_row, rownames(M))
      } else {
        NA_integer_
      }
      if (!is.na(protected_idx)) {
        max_count <- max(max_count, 1L)
      }
      drop_n <- counts[c] - max_count
      eligible <- which(!is.na(M[, c]))
      if (!is.na(protected_idx)) {
        eligible <- setdiff(eligible, protected_idx)
      }
      if (length(eligible) < drop_n) {
        stop("traits_per_snp cap would remove the protected target-trait observation")
      }
      drop <- sample(eligible, drop_n)
      M[drop, c] <- NA_real_
    }
  }
  return(M)
}


.sim_annotation_pools <- function() {
  return(list(
    tissues = c(
      "Liver", "Brain", "Blood", "Heart", "Muscle", "Lung",
      "Kidney", "Pancreas", "Spleen", "Adipose"
    ),
    trait_categories = c(
      "Blood", "Metabolic", "Cardiovascular", "Immune",
      "Digestive", "Neurological", "Renal", "Respiratory"
    ),
    genes = c(
      "TMPRSS6", "HFE", "TFR2", "HAMP", "SLC40A1", "APOE", "PCSK9", "LDLR",
      "LPL", "APOA5", "FTO", "MC4R", "LEPR", "PPARG", "TCF7L2", "KCNJ11",
      "ABCG8", "HMGCR", "SORT1", "CETP"
    )
  ))
}


.sim_trait_annotations <- function(trait_ids,
                                   target_tid,
                                   driver_tids,
                                   trait_first_module,
                                   bg_tids,
                                   module_annotations,
                                   annotation_noise,
                                   K) {
  pools <- .sim_annotation_pools()
  specs <- vector("list", K)
  if (!is.null(module_annotations)) {
    for (m in seq_len(K)) {
      specs[m] <- list(
        if (m <= length(module_annotations)) module_annotations[[m]] else NULL
      )
    }
  }

  draw <- function(pool, prob = 1) {
    if (stats::runif(1) > prob) {
      return(NA_character_)
    }
    return(sample(pool, 1))
  }
  maybe_contaminate <- function(value, pool, planted) {
    if (is.null(value)) {
      return(draw(pool, 0.5))
    }
    if (stats::runif(1) < annotation_noise) {
      return(sample(setdiff(pool, planted), 1))
    }
    return(value)
  }

  out <- data.frame(
    trait_id = as.integer(trait_ids),
    trait_name = NA_character_,
    tissue = NA_character_,
    gene = NA_character_,
    gene_id = NA_integer_,
    trait_category = NA_character_,
    stringsAsFactors = FALSE
  )
  out$trait_name[out$trait_id == target_tid] <- "Simulated target trait"

  gene_registry <- new.env(parent = emptyenv())
  next_gene_id <- local({
    counter <- 0L
    function(sym) {
      if (!exists(sym, envir = gene_registry, inherits = FALSE)) {
        counter <<- counter + 1L
        assign(sym, counter, envir = gene_registry, inherits = FALSE)
      }
      return(get(sym, envir = gene_registry, inherits = FALSE))
    }
  })
  register_gene <- function(sym) {
    if (is.na(sym)) {
      return(NA_integer_)
    }
    return(as.integer(next_gene_id(sym)))
  }

  if (length(driver_tids) > 0) {
    for (d in seq_along(driver_tids)) {
      m <- trait_first_module[d]
      spec <- specs[[m]]
      tid_row <- out$trait_id == driver_tids[d]
      out$trait_name[tid_row] <- sprintf("driver_mod%d_%03d", m, d)
      if (!is.null(spec) && !is.null(spec$genes) && length(spec$genes) > 0) {
        sym <- spec$genes[(d - 1) %% length(spec$genes) + 1]
        out$gene[tid_row] <- sym
        out$gene_id[tid_row] <- register_gene(sym)
      }
      if (!is.null(spec) && !is.null(spec$tissues) && length(spec$tissues) > 0) {
        out$tissue[tid_row] <- maybe_contaminate(
          spec$tissues[(d - 1) %% length(spec$tissues) + 1],
          pools$tissues,
          spec$tissues
        )
      } else {
        out$tissue[tid_row] <- draw(pools$tissues, 0.5)
      }
      if (!is.null(spec) && !is.null(spec$trait_categories) && length(spec$trait_categories) > 0) {
        out$trait_category[tid_row] <- maybe_contaminate(
          spec$trait_categories[(d - 1) %% length(spec$trait_categories) + 1],
          pools$trait_categories,
          spec$trait_categories
        )
      } else {
        out$trait_category[tid_row] <- draw(pools$trait_categories, 0.5)
      }
    }
  }

  if (length(bg_tids) > 0) {
    for (b in seq_along(bg_tids)) {
      tid_row <- out$trait_id == bg_tids[b]
      out$trait_name[tid_row] <- sprintf("background_trait_%03d", b)
      out$tissue[tid_row] <- draw(pools$tissues, 0.5)
      out$trait_category[tid_row] <- draw(pools$trait_categories, 0.5)
    }
  }

  return(out)
}


.sim_coloc_groups_from_matrix <- function(M, annotations, se_matrix = NULL) {
  observed <- which(!is.na(M), arr.ind = TRUE)
  if (nrow(observed) == 0) {
    stop("simulated matrix has no observations")
  }
  trait_idx <- as.integer(rownames(M))[observed[, "row"]]
  snp_idx <- observed[, "col"]
  beta <- M[observed]

  if (is.null(se_matrix)) {
    se <- rep(1, length(beta))
  } else {
    se <- se_matrix[observed]
  }
  z <- beta / se
  p <- pmax(2 * stats::pnorm(-abs(z)), 1e-300)

  anno <- annotations[match(trait_idx, annotations$trait_id), , drop = FALSE]

  cg <- data.frame(
    coloc_group_id = as.integer(snp_idx),
    variant_id = colnames(M)[snp_idx],
    display_snp = colnames(M)[snp_idx],
    chr = 1L,
    bp = as.integer(snp_idx) * 1000L,
    trait_id = anno$trait_id,
    trait_name = anno$trait_name,
    min_p = p,
    beta = beta,
    se = se,
    tissue = anno$tissue,
    gene = anno$gene,
    gene_id = anno$gene_id,
    trait_category = anno$trait_category,
    stringsAsFactors = FALSE
  )
  cg <- cg[order(cg$coloc_group_id, cg$trait_id), , drop = FALSE]
  rownames(cg) <- NULL
  return(cg)
}

#' @title Similarity-Graph Diagnostics For A Pleiotropy Matrix
#' @description Summarise the SNP similarity graph a pleiotropy matrix induces,
#' so a simulated matrix can be compared with a real one on the statistics the
#' validation gates actually see. Matching per-trait sparsity and magnitude
#' marginals is not sufficient: what matters for program validation is the
#' distribution of pairwise similarities, which depends on how often two SNPs
#' are observed on the same traits at all.
#'
#' The reference values in `real_bmi_graph_targets()` were measured on the BMI
#' pleiotropy matrix; a simulator that does not land near them is not testing
#' the gates in the regime they are used in.
#' @param x_matrix Trait-by-SNP matrix of z-scores, with `NA` for unobserved
#'   cells, as produced by `simulate_trait()` or `run_univariate_clustering()$x_matrix`.
#' @param target_trait_id Row name of the target trait, used for orientation
#'   and for the target-removed comparison.
#' @param compress_scale asinh compression scale. Defaults to `5`.
#' @param probe_size SNP-set size used for the random-set pass rate. Defaults
#'   to `44`.
#' @param probe_threshold Mean internal similarity a random set is tested
#'   against. Defaults to `0.3`, the absolute threshold this diagnostic exists
#'   to show is uninformative on a real graph.
#' @param n_probe Random sets drawn for the pass rate. Defaults to `400`.
#' @param seed RNG seed.
#' @return A one-row dataframe of graph statistics.
#' @export
simulated_graph_diagnostics <- function(x_matrix,
                                        target_trait_id,
                                        compress_scale = 5,
                                        probe_size = 44L,
                                        probe_threshold = 0.3,
                                        n_probe = 400L,
                                        seed = 1) {
  target_row <- as.character(target_trait_id)
  if (!target_row %in% rownames(x_matrix)) {
    stop("target_trait_id not found in x_matrix rownames")
  }
  graph_of <- function(mat) {
    oriented <- orient_pleiotropy_matrix(
      mat,
      target_trait_id = target_row,
      z_target = x_matrix[target_row, ]
    )$x_matrix
    compressed <- compress_effect_matrix(
      oriented, method = "asinh", asinh_scale = compress_scale
    )
    return(snp_similarity_matrix(compressed)$s_matrix)
  }

  s_all <- graph_of(x_matrix)
  off <- s_all[upper.tri(s_all)]
  off <- off[is.finite(off)]

  observed <- !is.na(x_matrix)
  overlap <- crossprod(observed * 1L)
  overlap_off <- overlap[upper.tri(overlap)]

  without_target <- x_matrix[rownames(x_matrix) != target_row, , drop = FALSE]
  mean_no_target <- if (nrow(without_target) > 0) {
    # SNPs observed only for the target have an empty profile once it is left
    # out, which is expected (as in run_univariate_clustering()).
    s_nt <- withCallingHandlers(graph_of(without_target), warning = function(w) {
      if (grepl("zero norm", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    })
    nt <- s_nt[upper.tri(s_nt)]
    mean(nt[is.finite(nt)])
  } else {
    NA_real_
  }

  set.seed(seed)
  n <- ncol(s_all)
  probe_size <- as.integer(min(probe_size, n))
  probe <- if (probe_size >= 2) {
    vapply(seq_len(n_probe), function(i) {
      idx <- sample.int(n, probe_size)
      sub <- s_all[idx, idx]
      mean(sub[upper.tri(sub)], na.rm = TRUE)
    }, numeric(1))
  } else {
    numeric(0)
  }

  return(data.frame(
    n_snps = n,
    n_traits = nrow(x_matrix),
    density = mean(observed),
    median_pair_overlap = stats::median(overlap_off),
    frac_pairs_zero_overlap = mean(overlap_off == 0),
    mean_similarity = mean(off),
    median_similarity = stats::median(off),
    mean_similarity_no_target = mean_no_target,
    random_set_mean_internal = if (length(probe)) mean(probe) else NA_real_,
    random_set_pass_rate = if (length(probe)) {
      mean(probe >= probe_threshold)
    } else {
      NA_real_
    },
    stringsAsFactors = FALSE
  ))
}


#' @title Real Similarity-Graph Calibration Targets
#' @description Graph statistics measured on the BMI pleiotropy matrix (1002
#' traits x 970 SNPs, `trait_subset = "phenotypic"`, `min_snp_signals = 2`).
#' These are the values `simulated_graph_diagnostics()` should land near for a
#' simulation to exercise the validation gates in the regime real data puts
#' them in.
#'
#' The two that matter most are `median_pair_overlap` (a real SNP pair shares
#' only about three traits, so each cosine rests on very little) and
#' `mean_similarity_no_target` (real background traits are correlated with each
#' other, so similarity survives removing the target row).
#' @return A one-row dataframe with the same columns as
#'   `simulated_graph_diagnostics()` returns, where measured.
#' @export
real_bmi_graph_targets <- function() {
  return(data.frame(
    density = 0.0198,
    median_pair_overlap = 3,
    frac_pairs_zero_overlap = 0.214,
    mean_similarity = 0.348,
    median_similarity = 0.323,
    mean_similarity_no_target = 0.284,
    random_set_mean_internal = 0.348,
    random_set_pass_rate = 0.935,
    stringsAsFactors = FALSE
  ))
}
