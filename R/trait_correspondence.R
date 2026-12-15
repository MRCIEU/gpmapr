#' @title Link SNP Programs Across Traits
#' @description Ask, for two or more traits, which of their programs describe
#' the same biology, which SNPs carry it, and whether those SNPs push the
#' traits the same way or opposite ways, from one call. Each trait is
#' decomposed independently ([decompose_trait()]), every cross-trait pair of
#' high- and medium-confidence programs is scored and tiered
#' ([compare_program_pairs_loadings()]), the direction of each link is checked
#' against the traits' own allele effects ([module_rg()]), and links are
#' grouped into multi-trait families ([build_program_families()]). By default
#' each family's SNPs are also enriched per trait for trait categories,
#' tissues and pathways ([enrich_snp_set()], [enrich_snp_set_pathways()]),
#' which play no part in forming the links.
#'
#' **Evidence beside the tiers.** Two more tests are reported for every scored
#' pair and never change a tier: `p_phi` / `q_phi`, a permutation test of
#' `phi_traits` that shuffles the background traits (see
#' [compare_program_pairs_loadings()]), and the summary-statistic lookup
#' (`lookup = TRUE`). The lookup asks whether a program's SNPs move the other
#' trait more than the anchor's other loci do: the other trait's z-score is
#' looked up at the program's high-confidence SNPs, on the anchor's risk
#' allele, and the loading-weighted score
#' \eqn{\sum_l f(l) z(l) / \sqrt{\sum_l f(l)^2}} (with the program's
#' sign-oriented SNP loadings \eqn{f}, as for `phi_traits`) is compared with
#' the score at random same-size sets of the anchor's other loci, keeping the
#' loadings (`n_perm` sets; a two-sided p-value, BH-adjusted across every
#' program and other trait). Its sign is the program's direction in the other
#' trait, so it can be read against the sign of `phi_traits`. It is run in both
#' directions: `lookup_ab_*` looks up program a's SNPs in trait b and
#' `lookup_ba_*` program b's in trait a, each with the number of SNPs looked up
#' (`n`), `score`, `p` and `q`.
#'
#' The summary statistics are the ones the GPMap processed from each uploaded
#' GWAS (downloaded once per session; GRCh38, the GPMap's alleles). They cover
#' the LD blocks where the upload has a signal, so a program is looked up only
#' at its loci in the other trait's blocks, and the null is drawn from the
#' anchor's loci in the same blocks; palindromic SNPs are left out, and a test
#' needs at least 3 SNPs. GPMap traits that are not uploads have no summary
#' statistics, so their lookups are `NA` (`x$lookup` says why).
#'
#' **Single-trait programs, a check to use with caution** (`single_trait =
#' TRUE`). Programs tiered single_trait (their trait loadings rest on one
#' background trait) are left out of the links above: a one-trait profile gives
#' a \eqn{\phi} near 1 or 0 whatever the biology, and single_trait programs
#' also arise by chance. They are scored here in a separate pass, against the
#' high-, medium-confidence and single_trait programs of the other traits, with
#' the same measures and tier rule and the lookup of their SNPs in the other
#' uploads, with two differences. The loci are compared on unsigned SNP
#' loadings: a single_trait program's loadings follow its one trait's direction
#' relative to the anchor at each locus, so the signed loadings of two programs
#' on the same loci can cancel; unsigned, the locus check asks only whether
#' they load the same loci, and direction comes from \eqn{\phi} and the lookup.
#' And `q_concordance` is adjusted over the pairs with \eqn{|\phi| \ge}
#' `phi_low` alone, the only ones the loci can make a link (`q_phi` over every
#' pair of this pass). Every pair also gets an exact test of the loci both
#' programs claim among the loci both traits carry (`overlap_k` of
#' `n_loci_universe`, hypergeometric `overlap_p`, BH `overlap_q`). The result,
#' `single_trait_pairs`, never changes a tier, a link or a family. A
#' `caution_link` is a pair the tier rule would link (`match_basis =
#' "profile"`), or one whose programs share at least `min_shared_loci` claimed
#' loci at `overlap_q <= fdr_threshold` whatever its profile (`"loci"`: a
#' one-trait profile misses a partner that spreads the same biology over
#' related traits). `evidence` says what beyond the profile supports it:
#' `"loci agree"`, `"shared loci"`, `"lookup"` (a lookup in either direction
#' at `q <= fdr_threshold`, in the direction of \eqn{\phi}), `"loci
#' disagree"` or `"profile only"`.
#'
#' Programs carried by another anchor of the comparison (at least half of their
#' trait loading on it, of any tier but low) cannot be matched on their
#' profile, since \eqn{\phi} leaves the anchors out. They describe direct
#' sharing between the two anchors, and are listed in `single_trait_coanchor`
#' with the evidence for it: their single-trait support label (`"enriched"`),
#' the lookup of their SNPs in that anchor, in the direction of their loading on
#' it, and the anchor's program claiming most of the same loci (`overlap_q`).
#' [add_single_trait_pairs()] adds all of this to a saved result without
#' rescoring anything else.
#'
#' The result can be printed, plotted ([plot_families()] and friends),
#' queried ([links()], [families()], [family_loci()], [programs()],
#' [annotation()], [excluded()]), re-tiered at other cutoffs without
#' rescoring ([relink()]), or written up with [create_report()].
#'
#' **Settings.** When `traits` are given as ids, `settings` is used throughout.
#' When they are given as decompositions, their own fit and validation
#' settings are kept, and only the cross-trait settings of `settings`
#' (`n_perm`, the tier cutoffs, `mutual_best` and `seed`) apply.
#' Decompositions fit with different EBMF settings factorise different
#' matrices, so they cannot be compared and are an error.
#'
#' **Permutation floor.** A locus permutation p-value is at least
#' `1 / (n_perm + 1)`, and it is BH-corrected across every scored pair. The q
#' of pairs at that floor is returned as `q_floor`. When it is above half of
#' `fdr_threshold`, more replicates (`n_perm`) are needed for loci to `agree`,
#' and a warning says so.
#'
#' **Low overlap.** Two traits can only be matched at loci both were
#' fine-mapped to. A trait pair with fewer than `min_shared_loci` shared
#' high-confidence loci is flagged (`low_overlap` in `trait_pairs`) and a
#' warning names it: its program pairs cannot be checked at shared SNPs
#' (`too_few_loci`), so none can be high tier, and few or no links say the
#' analysis has little to compare the traits on, not that they are unrelated. `print()` and [create_report()] show the flag.
#' @param traits A character vector of trait ids (GPMap ids or uploaded GWAS
#'   GUIDs), or a list whose elements are trait ids or [decompose_trait()]
#'   results.
#' @param settings Analysis settings from [gpmap_settings()].
#' @param proxies,remove_duplicates,annotate,duplicates,mappings,cores,verbose
#'   As in [decompose_trait()], applied to every trait decomposed here.
#'   `annotate` also controls the family enrichment.
#' @param proxy_trait_ids Named list (or vector), keyed by an uploaded GWAS
#'   GUID, of the GPMap trait id it measures (see [decompose_trait()]).
#' @param exclude_trait_ids Named list, keyed by trait id, of further trait
#'   ids to remove as that anchor's proxies. For a trait given as a
#'   decomposition, they are only left out of its profile comparisons.
#' @param lookup If `TRUE` (default), run the summary-statistic lookup between
#'   the uploaded GWASes, which downloads each upload's summary statistics
#'   from the GPMap.
#' @param single_trait If `TRUE` (default), also score the single_trait
#'   programs against the other traits' programs (see Description), reported
#'   apart in `single_trait_pairs`.
#' @return An object of class `gpmap_correspondence`, a list with:
#'   \itemize{
#'     \item traits: one row per trait (`trait_id`, `trait_name`,
#'       `n_programs`, `n_loci`, `n_high_conf_loci`)
#'     \item trait_pairs: one row per trait pair with the loci the two traits
#'       share (`n_loci_shared`, `n_hc_loci_shared` for high-confidence loci,
#'       `frac_loci_shared` of the smaller trait's loci), `low_overlap` (fewer
#'       than `min_shared_loci` shared high-confidence loci), program pairs by
#'       tier and links by direction
#'     \item pairs: every scored program pair, with its [module_rg()]
#'       estimate, the background traits carrying its profile match
#'       (`top_traits`, [profile_contributions()]), `p_phi` and `q_phi`, and
#'       the lookup in both directions (`lookup_ab_n`, `lookup_ab_score`,
#'       `lookup_ab_p`, `lookup_ab_q` and the same for `lookup_ba_`); [links()]
#'       filters it
#'     \item lookup: one row per program and other trait (`program_id`,
#'       `trait_id`, `partner_trait_id`, `n_snps` looked up of the program's
#'       `n_members`, `n_pool` other loci for the null, `score`, `p`, `q` and
#'       the `reason` a test was not run)
#'     \item families, nodes, family_loci, graph, modularity, n_unlinked: see
#'       [build_program_families()]
#'     \item loci: every program locus on GPMap's shared locus numbering
#'     \item family_enrichment: per family and trait, or `NULL`
#'     \item single_trait_pairs: every scored pair with a single_trait program
#'       (columns as `pairs`, plus `single_trait_a`, `single_trait_b`,
#'       `support_a`, `support_b` (each single_trait program's
#'       [single_trait_support()] label), `partner_family` (the family of the
#'       other program, if it is in one), the claimed-locus overlap
#'       (`n_loci_universe`, `n_claimed_a`, `n_claimed_b`, `overlap_k`,
#'       `overlap_p`, `overlap_q`), `evidence`, `match_basis` and
#'       `caution_link`); `links(x, single_trait = TRUE)` lists the caution
#'       links
#'     \item single_trait_coanchor: one row per program carried by another
#'       anchor (`anchor_id`, `anchor_name`, `anchor_share`, `main_link`
#'       (already in a link of `pairs`), `support`, the
#'       lookup in that anchor, the anchor's `partner_program_id` with the
#'       claimed-locus overlap, `evidence` and `caution_link`)
#'     \item single_trait_lookup: the lookup of the single_trait programs'
#'       SNPs in every other trait (as `lookup`)
#'     \item scored_single_trait: the scoring behind `single_trait_pairs`,
#'       reused by [relink()]
#'     \item q_floor: q of pairs at the permutation floor (`NA` when none)
#'     \item scored, bridges: the scoring result reused by [relink()]
#'     \item decompositions: the per-trait [decompose_trait()] results
#'     \item settings, call, gpmapr_version, created
#'   }
#' @examplesIf gpmap_available()
#' \donttest{
#' x <- trait_correspondence(c("1631", "1630"), cores = 1)
#' x
#' links(x)
#' }
#' @concept trait decomposition
#' @export
trait_correspondence <- function(traits,
                                 settings = gpmap_settings(),
                                 proxies = TRUE,
                                 proxy_trait_ids = NULL,
                                 exclude_trait_ids = NULL,
                                 lookup = TRUE,
                                 single_trait = TRUE,
                                 remove_duplicates = TRUE,
                                 duplicates = NULL,
                                 annotate = TRUE,
                                 mappings = NULL,
                                 cores = .default_cores(),
                                 verbose = TRUE) {
  call <- match.call()
  settings <- .as_gpmap_settings(settings)
  if (is.atomic(traits)) {
    traits <- as.list(as.character(traits))
  }
  if (!is.list(traits) || length(traits) < 2) {
    stop("At least two traits are required", call. = FALSE)
  }
  ids <- vapply(traits, function(t) {
    if (inherits(t, "gpmap_decomposition")) {
      return(as.character(t$trait$id))
    }
    if (length(t) != 1 || !is.atomic(t)) {
      stop("Each trait must be a trait id or a decompose_trait() result", call. = FALSE)
    }
    return(as.character(t))
  }, character(1))
  if (anyDuplicated(ids) > 0) {
    stop("Each trait may appear only once: ", paste(ids[duplicated(ids)], collapse = ", "), call. = FALSE)
  }
  proxy_trait_ids <- as.list(proxy_trait_ids)
  exclude_trait_ids <- as.list(exclude_trait_ids)

  to_fit <- !vapply(traits, inherits, logical(1), what = "gpmap_decomposition")
  if (any(to_fit) && (isTRUE(proxies) || isTRUE(remove_duplicates)) && is.null(duplicates)) {
    if (verbose) message("Fetching GPMap duplicate and proxy traits")
    duplicates <- trait_duplicates()
  }
  decomps <- lapply(seq_along(traits), function(i) {
    if (!to_fit[[i]]) {
      d <- traits[[i]]
      extra <- setdiff(as.character(exclude_trait_ids[[ids[[i]]]]), d$exclude_trait_ids)
      if (length(extra) > 0) {
        message(
          "Trait ", ids[[i]], " was already decomposed: exclude_trait_ids only leave ",
          "its extra traits out of profile comparisons"
        )
        d$exclude_trait_ids <- c(d$exclude_trait_ids, extra)
      }
      return(d)
    }
    return(decompose_trait(
      ids[[i]],
      settings = settings,
      proxies = proxies,
      proxy_trait_id = proxy_trait_ids[[ids[[i]]]],
      exclude_trait_ids = exclude_trait_ids[[ids[[i]]]],
      remove_duplicates = remove_duplicates,
      keep_trait_ids = ids,
      duplicates = duplicates,
      annotate = annotate,
      mappings = mappings,
      cores = cores,
      verbose = verbose
    ))
  })
  names(decomps) <- ids
  settings <- .correspondence_settings(decomps, settings)
  decomps <- .correspondence_single_trait(decomps, verbose = verbose)

  if (verbose) message("Scoring cross-trait program pairs")
  scored <- compare_program_pairs_loadings(
    lapply(decomps, function(d) return(d$extraction)),
    n_perm = settings$n_perm,
    fdr_threshold = settings$fdr_threshold,
    seed = settings$seed,
    min_shared_loci = settings$min_shared_loci,
    exclude_features = .exclude_features(decomps),
    phi_high = settings$phi_high,
    phi_low = settings$phi_low,
    min_alignment = settings$min_alignment,
    min_eff_loci = settings$min_eff_loci,
    coloc_groups = lapply(decomps, function(d) return(d$coloc_groups))
  )
  scored$lookup <- if (isTRUE(lookup)) {
    if (verbose) message("Looking programs up in the other traits' summary statistics")
    .summary_stat_lookup(decomps, n_perm = settings$n_perm, seed = settings$seed, verbose = verbose)
  } else {
    .empty_lookup()
  }
  out <- .assemble_correspondence(scored, decomps, settings, annotate = annotate, rescore_rg = FALSE)
  if (isTRUE(single_trait)) {
    if (verbose) message("Scoring the single_trait programs (use with caution)")
    st <- .score_single_trait_pairs(decomps, settings, scored$bridges, lookup = lookup, verbose = verbose)
    out <- .attach_single_trait_pairs(out, st)
  }
  out$call <- call
  return(out)
}


#' @title Add Single-Trait Program Pairs to a Correspondence
#' @description Score the single_trait programs of a saved
#' [trait_correspondence()] result against the other traits' programs, as
#' `trait_correspondence(single_trait = TRUE)` does (see its Description), and
#' attach `single_trait_pairs`, `single_trait_coanchor`, `single_trait_lookup`
#' and `scored_single_trait`. Nothing is refitted, and nothing else in `x`
#' changes: the decompositions, the locus bridges and the settings stored in
#' `x` are reused. Use it on results made before single_trait programs were
#' scored, or with `single_trait = FALSE`.
#' @param x A [trait_correspondence()] result.
#' @param lookup If `TRUE` (default), look the single_trait programs' SNPs up
#'   in the other uploaded traits' summary statistics (downloads them from the
#'   GPMap).
#' @param verbose Print progress messages.
#' @return `x` with `single_trait_pairs`, `single_trait_coanchor`,
#'   `single_trait_lookup` and `scored_single_trait`.
#' @concept trait decomposition
#' @export
add_single_trait_pairs <- function(x, lookup = TRUE, verbose = TRUE) {
  if (!inherits(x, "gpmap_correspondence")) {
    stop("x must come from trait_correspondence()", call. = FALSE)
  }
  st <- .score_single_trait_pairs(x$decompositions, x$settings, x$bridges, lookup = lookup, verbose = verbose)
  return(.attach_single_trait_pairs(x, st))
}


# A decomposition's high, medium and single_trait programs, extracted as
# decompose_trait() extracts the high and medium ones (each program's loadings
# are oriented on their own, so those two are unchanged). With unsigned, the SNP
# loadings are replaced by their absolute values (see .score_single_trait_pairs()).
.single_trait_extraction <- function(d, unsigned = FALSE) {
  ex <- extract_program_loadings(d$fit, d$summary, valid_only = FALSE)
  tier <- as.character(d$programs$confidence_tier)
  keep <- d$programs$program[tier %in% c("high", "medium", "single_trait")]
  for (part in c("loadings", "profiles", "programs")) {
    ex[[part]] <- ex[[part]][ex[[part]]$program %in% keep, , drop = FALSE]
    if (nrow(ex[[part]]) > 0) {
      ex[[part]]$trait_id <- as.character(d$trait$id)
      ex[[part]]$trait_name <- d$trait$name
    }
  }
  if (unsigned) {
    ex$loadings$loading <- abs(ex$loadings$loading)
  }
  return(ex)
}


.single_trait_program_ids <- function(d) {
  p <- d$programs
  return(as.character(p$program_id[as.character(p$confidence_tier) %in% "single_trait"]))
}


# Score every cross-trait pair with a single_trait program (and look their SNPs
# up in the other uploads), reusing the main scoring's locus bridges, apart from
# the main pairs, which are untouched. The loci are compared on unsigned SNP
# loadings: a single_trait program's loadings follow its one trait's direction
# relative to the anchor at each locus, so two such programs on the same loci
# can have signed loadings that cancel; unsigned, `alignment` and the locus
# test ask only whether the two programs load the same loci. (Weights elsewhere
# are |loading| products already.) The lookup keeps the signs. NULL when no
# trait has a single_trait program.
.score_single_trait_pairs <- function(decomps, settings, bridges, lookup = TRUE, verbose = TRUE) {
  focus <- unlist(lapply(decomps, .single_trait_program_ids), use.names = FALSE)
  if (length(focus) == 0) {
    return(NULL)
  }
  program_data <- lapply(decomps, .single_trait_extraction)
  scored <- compare_program_pairs_loadings(
    lapply(decomps, .single_trait_extraction, unsigned = TRUE),
    n_perm = settings$n_perm,
    fdr_threshold = settings$fdr_threshold,
    seed = settings$seed,
    min_shared_loci = settings$min_shared_loci,
    exclude_features = .exclude_features(decomps),
    phi_high = settings$phi_high,
    phi_low = settings$phi_low,
    min_alignment = settings$min_alignment,
    min_eff_loci = settings$min_eff_loci,
    coloc_groups = lapply(decomps, function(d) return(d$coloc_groups)),
    bridges = bridges,
    focus_programs = focus
  )
  scored$lookup <- .empty_lookup()
  if (isTRUE(lookup)) {
    if (verbose) message("Looking the single_trait programs up in the other traits' summary statistics")
    looked <- decomps
    for (t in names(looked)) {
      ex <- program_data[[t]]
      ex$loadings <- ex$loadings[ex$loadings$program_id %in% focus, , drop = FALSE]
      looked[[t]]$extraction <- ex
    }
    scored$lookup <- .summary_stat_lookup(looked, n_perm = settings$n_perm, seed = settings$seed, verbose = verbose)
  }
  return(scored)
}


# Attach the single_trait pairs to a correspondence at its settings (also
# relink()'s re-tiering): the locus q-values, tiers and rg, the traits carrying
# phi, the lookup, the programs' single-trait support labels, the family of the
# other program, the evidence beyond the profile and whether the tier rule
# would link the pair. `q_concordance` is the BH adjustment over the pairs with
# |phi| >= phi_low, the only ones the loci can make a link: most of a
# single_trait program's pairs are with unrelated programs, and adjusting over
# them too would keep any locus test from passing. The filter is on the trait
# loadings, the test on the SNP loadings.
.attach_single_trait_pairs <- function(x, scored) {
  x$scored_single_trait <- scored
  decomps <- x$decompositions
  settings <- x$settings
  program_data <- lapply(decomps, .single_trait_extraction)
  if (is.null(scored) || nrow(scored$pairs) == 0) {
    x$single_trait_pairs <- .empty_single_trait_pairs()
    x$single_trait_lookup <- if (is.null(scored)) .empty_lookup() else scored$lookup
    x$single_trait_coanchor <- .single_trait_coanchor(
      x, program_data, .single_trait_claimed_loci(x, program_data), settings$fdr_threshold
    )
    return(x)
  }
  pairs <- scored$pairs
  eligible <- is.finite(pairs$phi_traits) & abs(pairs$phi_traits) >= settings$phi_low &
    is.finite(pairs$p_concordance)
  pairs$q_concordance <- NA_real_
  pairs$q_concordance[eligible] <- stats::p.adjust(pairs$p_concordance[eligible], method = "BH")
  pairs <- do.call(assign_link_tiers, c(list(out = pairs), .settings_for(settings, "link")))
  core <- scored
  core$pairs <- pairs
  core$module_rg <- if (any(pairs$linked)) {
    module_rg(
      result = list(pairs = pairs),
      program_data = program_data,
      coloc_groups = lapply(decomps, function(d) return(d$coloc_groups)),
      seed = settings$seed,
      bridges = scored$bridges
    )
  } else {
    .empty_module_rg()
  }
  rg_cols <- c(
    "program_id_a", "program_id_b", "rg", "rg_ci_lower", "rg_ci_upper",
    "n_loci_rg", "n_allele_mismatch", "rg_direction", "direction_check"
  )
  rg <- core$module_rg
  for (col in setdiff(rg_cols, names(rg))) {
    rg[[col]] <- rep(NA, nrow(rg))
  }
  pairs <- dplyr::left_join(pairs, rg[, rg_cols, drop = FALSE], by = c("program_id_a", "program_id_b"))
  shown <- pairs[pairs$tier != "none", , drop = FALSE]
  if (nrow(shown) > 0) {
    pairs <- dplyr::left_join(
      pairs, profile_contributions(core, program_data, pairs = shown),
      by = c("program_id_a", "program_id_b")
    )
  } else {
    pairs$top_traits <- rep(NA_character_, nrow(pairs))
  }
  pairs <- .join_lookup(pairs, scored$lookup)
  trait_names <- vapply(decomps, function(d) return(d$trait$name), character(1))
  pairs$trait_name_a <- unname(trait_names[as.character(pairs$trait_id_a)])
  pairs$trait_name_b <- unname(trait_names[as.character(pairs$trait_id_b)])

  info <- dplyr::bind_rows(lapply(decomps, function(d) {
    p <- d$programs
    label <- if ("single_trait_support" %in% names(p)) {
      as.character(p$single_trait_support)
    } else {
      rep(NA_character_, nrow(p))
    }
    return(data.frame(
      program_id = as.character(p$program_id),
      single_trait = as.character(p$confidence_tier) %in% "single_trait",
      support = label,
      stringsAsFactors = FALSE
    ))
  }))
  ia <- match(as.character(pairs$program_id_a), info$program_id)
  ib <- match(as.character(pairs$program_id_b), info$program_id)
  pairs$single_trait_a <- info$single_trait[ia]
  pairs$single_trait_b <- info$single_trait[ib]
  pairs$support_a <- ifelse(pairs$single_trait_a, info$support[ia], NA_character_)
  pairs$support_b <- ifelse(pairs$single_trait_b, info$support[ib], NA_character_)
  family_of <- if (!is.null(x$nodes) && nrow(x$nodes) > 0) {
    stats::setNames(as.character(x$nodes$family), as.character(x$nodes$program_id))
  } else {
    character(0)
  }
  partner <- ifelse(pairs$single_trait_a, as.character(pairs$program_id_b), as.character(pairs$program_id_a))
  pairs$partner_family <- ifelse(
    pairs$single_trait_a & pairs$single_trait_b, NA_character_, unname(family_of[partner])
  )
  loci <- .single_trait_claimed_loci(x, program_data)
  overlap <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
    return(.claimed_locus_overlap(
      loci, as.character(pairs$program_id_a[i]), as.character(pairs$program_id_b[i]),
      as.character(pairs$trait_id_a[i]), as.character(pairs$trait_id_b[i])
    ))
  }))
  pairs <- cbind(pairs, overlap)
  pairs$overlap_q <- stats::p.adjust(pairs$overlap_p, method = "BH")
  pairs$evidence <- .single_trait_evidence(pairs, settings$fdr_threshold, settings$min_shared_loci)
  pairs$match_basis <- dplyr::case_when(
    pairs$tier %in% c("high", "medium") ~ "profile",
    pairs$evidence == "shared loci" ~ "loci",
    TRUE ~ NA_character_
  )
  pairs$caution_link <- !is.na(pairs$match_basis)
  tier_levels <- c("high", "medium", "low", "none")
  pairs <- pairs[order(!pairs$caution_link, match(pairs$tier, tier_levels), pairs$overlap_p,
                       -abs(pairs$phi_traits)), , drop = FALSE]
  rownames(pairs) <- NULL
  x$single_trait_pairs <- pairs
  x$single_trait_lookup <- scored$lookup
  x$single_trait_coanchor <- .single_trait_coanchor(x, program_data, loci, settings$fdr_threshold)
  return(x)
}


# What supports a single_trait pair beyond its profile: the loci the tier rule
# checks agree; else the two programs claim more of the loci both traits carry
# than chance (`overlap_q`, at least min_shared_loci of them: "shared loci",
# which also makes a pair with a weak profile a caution link, since a one-trait
# profile can miss a partner that spreads the same biology over related
# traits); else the lookup (either direction, q <= fdr_threshold, in the
# direction of phi); else nothing.
.single_trait_evidence <- function(pairs, fdr_threshold, min_shared_loci = 3L) {
  agrees <- function(dir) {
    q <- pairs[[paste0("lookup_", dir, "_q")]]
    score <- pairs[[paste0("lookup_", dir, "_score")]]
    if (is.null(q) || is.null(score)) {
      return(rep(FALSE, nrow(pairs)))
    }
    same_sign <- !is.finite(pairs$phi_traits) | sign(score) == sign(pairs$phi_traits)
    return(is.finite(q) & q <= fdr_threshold & same_sign)
  }
  lookup <- agrees("ab") | agrees("ba")
  shared <- is.finite(pairs$overlap_q) & pairs$overlap_q <= fdr_threshold &
    is.finite(pairs$overlap_k) & pairs$overlap_k >= min_shared_loci
  return(dplyr::case_when(
    pairs$locus_status == "agree" ~ "loci agree",
    shared ~ "shared loci",
    lookup ~ "lookup",
    pairs$locus_status == "disagree" ~ "loci disagree",
    TRUE ~ "profile only"
  ))
}


# Every trait's loci on GPMap's shared numbering (an upload's through the locus
# bridges, as for the family loci), and each program's claimed (high-confidence)
# loci on it.
.single_trait_claimed_loci <- function(x, program_data) {
  ids <- names(x$decompositions)
  locus_of <- lapply(stats::setNames(ids, ids), function(t) {
    si <- x$decompositions[[t]]$fit$snp_info
    return(stats::setNames(
      canonical_locus_ids(as.character(si$coloc_group_id), t, x$bridges), as.character(si$snp_id)
    ))
  })
  claimed <- unlist(lapply(ids, function(t) {
    l <- program_data[[t]]$loadings
    l <- l[l$high_confidence %in% TRUE, , drop = FALSE]
    return(lapply(split(as.character(l$snp_id), as.character(l$program_id)), function(s) {
      return(unique(stats::na.omit(unname(locus_of[[t]][s]))))
    }))
  }), recursive = FALSE)
  universe <- lapply(locus_of, function(l) return(unique(stats::na.omit(unname(l)))))
  return(list(claimed = claimed, universe = universe))
}


# How many of the loci both traits carry the two programs both claim, against a
# hypergeometric null: of the shared loci, as many as program a claims drawn at
# random. Exact, so it has no permutation floor.
.claimed_locus_overlap <- function(loci, program_a, program_b, trait_a, trait_b) {
  universe <- intersect(loci$universe[[trait_a]], loci$universe[[trait_b]])
  a <- intersect(loci$claimed[[program_a]], universe)
  b <- intersect(loci$claimed[[program_b]], universe)
  k <- length(intersect(a, b))
  p <- if (k == 0) {
    1
  } else {
    stats::phyper(k - 1, length(a), length(universe) - length(a), length(b), lower.tail = FALSE)
  }
  return(data.frame(
    n_loci_universe = length(universe), n_claimed_a = length(a), n_claimed_b = length(b),
    overlap_k = k, overlap_p = p
  ))
}


# Programs carried by another anchor of the comparison: at least half of their
# (confidence-weighted, squared) trait loading on another anchor, which phi
# leaves out, so they cannot be matched on their profile. They describe direct
# sharing between the two anchors. For each: that anchor, its share, whether
# the program is in a link of the main results anyway (a valid program can be,
# through its other traits), the single-trait support label, the lookup of the program's SNPs in that anchor
# (in the direction of its loading there), and the anchor's program claiming
# most of the same loci (overlap_q: BH over this table).
.coanchor_share <- 0.5

.single_trait_coanchor <- function(x, program_data, loci, fdr_threshold) {
  ids <- names(x$decompositions)
  trait_names <- vapply(x$decompositions, function(d) return(d$trait$name), character(1))
  lookup <- dplyr::bind_rows(x$lookup, x$single_trait_lookup)
  linked <- x$pairs[x$pairs$linked %in% TRUE, , drop = FALSE]
  linked <- unique(as.character(c(linked$program_id_a, linked$program_id_b)))
  rows <- list()
  for (t in ids) {
    d <- x$decompositions[[t]]
    pr <- program_data[[t]]$profiles
    if (is.null(pr) || nrow(pr) == 0) next
    pr$weighted <- pr$loading * .confidence_factor(pr$lfsr)
    for (pid in unique(as.character(pr$program_id))) {
      s <- pr[as.character(pr$program_id) == pid, , drop = FALSE]
      total <- sum(s$weighted^2)
      on <- s[as.character(s$feature_trait_id) %in% setdiff(ids, t), , drop = FALSE]
      if (!(total > 0) || nrow(on) == 0) next
      share <- sum(on$weighted^2) / total
      if (share < .coanchor_share) next
      top <- on[which.max(abs(on$weighted)), , drop = FALSE]
      anchor <- as.character(top$feature_trait_id)
      lk <- lookup[as.character(lookup$program_id) == pid & as.character(lookup$partner_trait_id) == anchor, , drop = FALSE]
      lk <- if (nrow(lk) > 0) lk[1, , drop = FALSE] else NULL
      partners <- unique(as.character(program_data[[anchor]]$loadings$program_id))
      overlaps <- do.call(rbind, lapply(partners, function(q) {
        return(cbind(partner = q, .claimed_locus_overlap(loci, pid, q, t, anchor)))
      }))
      best <- if (!is.null(overlaps) && nrow(overlaps) > 0) {
        overlaps[order(overlaps$overlap_p, -overlaps$overlap_k), , drop = FALSE][1, , drop = FALSE]
      } else {
        NULL
      }
      ip <- match(pid, as.character(d$programs$program_id))
      rows[[length(rows) + 1]] <- data.frame(
        program_id = pid, trait_id = t, trait_name = d$trait$name,
        tier = as.character(d$programs$confidence_tier[ip]),
        main_link = pid %in% linked,
        support = if ("single_trait_support" %in% names(d$programs)) {
          as.character(d$programs$single_trait_support[ip])
        } else {
          NA_character_
        },
        anchor_id = anchor, anchor_name = unname(trait_names[anchor]),
        anchor_loading = top$weighted, anchor_share = share,
        lookup_n = if (is.null(lk)) NA_integer_ else lk$n_snps,
        lookup_score = if (is.null(lk)) NA_real_ else lk$score,
        lookup_q = if (is.null(lk)) NA_real_ else lk$q,
        partner_program_id = if (is.null(best)) NA_character_ else as.character(best$partner),
        n_loci_universe = if (is.null(best)) NA_integer_ else best$n_loci_universe,
        overlap_k = if (is.null(best)) NA_integer_ else best$overlap_k,
        overlap_p = if (is.null(best)) NA_real_ else best$overlap_p,
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(rows) == 0) {
    return(.empty_single_trait_coanchor())
  }
  out <- do.call(rbind, rows)
  out$overlap_q <- stats::p.adjust(out$overlap_p, method = "BH")
  enriched <- out$support %in% "enriched"
  looked <- is.finite(out$lookup_q) & out$lookup_q <= fdr_threshold & sign(out$lookup_score) == sign(out$anchor_loading)
  shared <- is.finite(out$overlap_q) & out$overlap_q <= fdr_threshold
  out$evidence <- vapply(seq_len(nrow(out)), function(i) {
    e <- c("enriched", "lookup", "shared loci")[c(enriched[i], looked[i], shared[i])]
    return(if (length(e) == 0) "none" else paste(e, collapse = "; "))
  }, character(1))
  out$caution_link <- out$evidence != "none"
  out <- out[order(out$main_link, !out$caution_link, out$overlap_p), , drop = FALSE]
  rownames(out) <- NULL
  return(out)
}


.empty_single_trait_coanchor <- function() {
  return(data.frame(
    program_id = character(0), trait_id = character(0), trait_name = character(0), tier = character(0),
    main_link = logical(0), support = character(0), anchor_id = character(0), anchor_name = character(0),
    anchor_loading = numeric(0), anchor_share = numeric(0), lookup_n = integer(0),
    lookup_score = numeric(0), lookup_q = numeric(0), partner_program_id = character(0),
    n_loci_universe = integer(0), overlap_k = integer(0), overlap_p = numeric(0),
    overlap_q = numeric(0), evidence = character(0), caution_link = logical(0),
    stringsAsFactors = FALSE
  ))
}


.empty_single_trait_pairs <- function() {
  out <- .empty_concordance_pairs()
  for (col in c("single_trait_a", "single_trait_b", "caution_link")) {
    out[[col]] <- logical(0)
  }
  for (col in c("n_loci_universe", "n_claimed_a", "n_claimed_b", "overlap_k")) {
    out[[col]] <- integer(0)
  }
  for (col in c("overlap_p", "overlap_q")) {
    out[[col]] <- numeric(0)
  }
  for (col in c("support_a", "support_b", "partner_family", "evidence", "match_basis")) {
    out[[col]] <- character(0)
  }
  return(out)
}


#' @title Re-tier a Trait Correspondence at Other Cutoffs
#' @description Apply other link cutoffs, or `mutual_best`, to a
#' [trait_correspondence()] result without refitting or rescoring: the stored
#' pair scores are re-tiered ([assign_link_tiers()]), the direction of every
#' link is re-estimated ([module_rg()]), and families, counts and (if the
#' result was annotated) family enrichment are rebuilt. With the original
#' cutoffs it returns the same result.
#'
#' Only `phi_high`, `phi_low`, `min_shared_loci`, `min_eff_loci`,
#' `min_alignment`, `fdr_threshold` and `mutual_best` can change here.
#' `n_perm` and `seed` need rescoring
#' (`trait_correspondence(x$decompositions, settings = ...)`), and the fit and
#' validation settings a new decomposition ([decompose_trait()]).
#' @param x A [trait_correspondence()] result.
#' @param settings Named list of the settings to change, or a
#'   [gpmap_settings()] object.
#' @return A `gpmap_correspondence` object.
#' @concept trait decomposition
#' @export
relink <- function(x, settings = list()) {
  if (!inherits(x, "gpmap_correspondence")) {
    stop("x must come from trait_correspondence()", call. = FALSE)
  }
  allowed <- c(
    "phi_high", "phi_low", "min_shared_loci", "min_eff_loci", "min_alignment",
    "fdr_threshold", "mutual_best"
  )
  overrides <- if (inherits(settings, "gpmap_settings")) {
    changed <- names(settings)[!vapply(names(settings), function(k) {
      return(identical(settings[[k]], x$settings[[k]]))
    }, logical(1))]
    unclass(settings)[changed]
  } else {
    .flatten_settings_args(list(settings))
  }
  invalid <- setdiff(names(overrides), allowed)
  if (length(invalid) > 0) {
    rescore <- intersect(invalid, c("n_perm", "seed"))
    refit <- setdiff(invalid, rescore)
    hints <- c(
      if (length(rescore) > 0) {
        paste0(
          paste(rescore, collapse = ", "), " need rescoring: ",
          "trait_correspondence(x$decompositions, settings = ...)"
        )
      },
      if (length(refit) > 0) {
        paste0(
          paste(refit, collapse = ", "), " need new decompositions: decompose_trait(...)"
        )
      }
    )
    stop("relink() cannot change ", paste(invalid, collapse = ", "), ". ",
      paste(hints, collapse = "; "),
      call. = FALSE
    )
  }
  new_settings <- gpmap_settings(unclass(x$settings), overrides)
  out <- .assemble_correspondence(
    x$scored, x$decompositions, new_settings,
    annotate = !is.null(x$family_enrichment), rescore_rg = TRUE
  )
  if (!is.null(x$single_trait_pairs)) {
    out <- .attach_single_trait_pairs(out, x$scored_single_trait)
  }
  out$call <- x$call
  return(out)
}


#' @export
print.gpmap_correspondence <- function(x, ...) {
  cat("<gpmap_correspondence> ", nrow(x$traits), " traits\n", sep = "")
  for (i in seq_len(nrow(x$traits))) {
    cat(sprintf(
      "  %-40s %3d programs, %4d loci\n",
      .truncate(x$traits$trait_name[i], 40), as.integer(x$traits$n_programs[i]),
      as.integer(x$traits$n_loci[i])
    ))
  }
  cat("  Links (high + medium tier) per trait pair:\n")
  tp <- x$trait_pairs
  for (i in seq_len(nrow(tp))) {
    cat(sprintf(
      "    %-50s %2d high, %2d medium (%d concordant, %d antagonistic); %d shared loci%s\n",
      .truncate(paste(tp$trait_name_a[i], "~", tp$trait_name_b[i]), 50),
      as.integer(tp$n_high[i]), as.integer(tp$n_medium[i]),
      as.integer(tp$n_concordant[i]), as.integer(tp$n_antagonistic[i]),
      as.integer(tp$n_loci_shared[i]),
      if (isTRUE(tp$low_overlap[i])) "  [LOW OVERLAP]" else ""
    ))
  }
  if (any(tp$low_overlap, na.rm = TRUE)) {
    cat(sprintf(
      "  [LOW OVERLAP] %d trait pair(s) share fewer than %d high-confidence loci: their links cannot be high tier\n",
      sum(tp$low_overlap, na.rm = TRUE), as.integer(x$settings$min_shared_loci)
    ))
  }
  if (nrow(x$families) > 0) {
    cat(sprintf(
      "  %d families from %d linked programs (%d unlinked); modularity %.2f\n",
      nrow(x$families), nrow(x$nodes), as.integer(x$n_unlinked), x$modularity
    ))
  } else {
    cat("  No links, so no families.\n")
  }
  st <- x$single_trait_pairs
  co <- x$single_trait_coanchor
  if (!is.null(st) && (nrow(st) > 0 || (!is.null(co) && nrow(co) > 0))) {
    caution <- st[st$caution_link, , drop = FALSE]
    cat(sprintf(
      "  Single-trait programs (use with caution): %d matches, %d supported by loci or lookup",
      nrow(caution), sum(caution$evidence %in% c("loci agree", "shared loci", "lookup"))
    ))
    if (!is.null(co) && nrow(co) > 0) {
      cat(sprintf("; %d programs carried by another anchor (%d with evidence)", nrow(co), sum(co$caution_link)))
    }
    cat("\n")
  }
  if (is.finite(x$q_floor)) {
    cat(sprintf(
      "  Pairs at the permutation floor (n_perm = %d) have q = %.3g\n",
      as.integer(x$settings$n_perm), x$q_floor
    ))
  }
  return(invisible(x))
}


#' @export
summary.gpmap_correspondence <- function(object, ...) {
  return(object$trait_pairs)
}


.truncate <- function(x, n) {
  x <- as.character(x)
  return(ifelse(nchar(x) > n, paste0(substr(x, 1, n - 3), "..."), x))
}


# Settings of a correspondence: the decompositions' fit and validation
# settings (which must agree on the fit), and the link settings of `settings`.
.correspondence_settings <- function(decomps, settings) {
  fit_keys <- unname(.ebmf_settings_map()$clustering)
  validation_keys <- c(names(.ebmf_settings_map()$validation), "n_rep")
  first <- decomps[[1]]$settings
  for (d in decomps[-1]) {
    differ <- fit_keys[!vapply(fit_keys, function(k) {
      return(identical(d$settings[[k]], first[[k]]))
    }, logical(1))]
    if (length(differ) > 0) {
      stop(
        "Traits ", decomps[[1]]$trait$id, " and ", d$trait$id, " were fit with different ",
        "EBMF settings (", paste(differ, collapse = ", "), "), so their programs are not ",
        "comparable",
        call. = FALSE
      )
    }
    vdiff <- validation_keys[!vapply(validation_keys, function(k) {
      return(identical(d$settings[[k]], first[[k]]))
    }, logical(1))]
    if (length(vdiff) > 0) {
      warning(
        "Traits ", decomps[[1]]$trait$id, " and ", d$trait$id, " were validated with ",
        "different settings (", paste(vdiff, collapse = ", "), ")",
        call. = FALSE
      )
    }
  }
  link_keys <- c(
    "n_perm", "phi_high", "phi_low", "min_shared_loci", "min_eff_loci",
    "min_alignment", "fdr_threshold", "mutual_best", "seed"
  )
  out <- unclass(first)
  out[link_keys] <- unclass(settings)[link_keys]
  return(gpmap_settings(out))
}


.exclude_features <- function(decomps) {
  out <- lapply(decomps, function(d) return(as.character(d$exclude_trait_ids)))
  out <- out[lengths(out) > 0]
  return(if (length(out) == 0) NULL else out)
}


# Everything downstream of the pair scores: tiers (and rg) when re-tiering,
# profile contributions, families, locus tables, counts and family enrichment.
.assemble_correspondence <- function(scored, decomps, settings, annotate, rescore_rg) {
  program_data <- lapply(decomps, function(d) return(d$extraction))
  coloc_by_trait <- lapply(decomps, function(d) return(d$coloc_groups))
  trait_names <- vapply(decomps, function(d) return(d$trait$name), character(1))
  cutoffs <- .settings_for(settings, "link")

  core <- scored
  if (rescore_rg) {
    core$pairs <- do.call(assign_link_tiers, c(list(out = scored$pairs), cutoffs))
    core$module_rg <- if (any(core$pairs$linked)) {
      module_rg(
        result = list(pairs = core$pairs),
        program_data = program_data,
        coloc_groups = coloc_by_trait,
        seed = settings$seed,
        bridges = scored$bridges
      )
    } else {
      .empty_module_rg()
    }
  }

  pairs <- core$pairs
  rg_cols <- c(
    "program_id_a", "program_id_b", "rg", "rg_ci_lower", "rg_ci_upper",
    "n_loci_rg", "n_allele_mismatch", "rg_direction", "direction_check"
  )
  rg <- core$module_rg
  for (col in setdiff(rg_cols, names(rg))) {
    rg[[col]] <- rep(NA, nrow(rg))
  }
  pairs <- dplyr::left_join(pairs, rg[, rg_cols, drop = FALSE], by = c("program_id_a", "program_id_b"))
  scored_pairs <- pairs[pairs$tier != "none", , drop = FALSE]
  if (nrow(scored_pairs) > 0) {
    pairs <- dplyr::left_join(
      pairs,
      profile_contributions(core, program_data, pairs = scored_pairs),
      by = c("program_id_a", "program_id_b")
    )
  } else {
    pairs$top_traits <- rep(NA_character_, nrow(pairs))
  }
  pairs <- .join_lookup(pairs, scored$lookup)
  pairs$trait_name_a <- unname(trait_names[as.character(pairs$trait_id_a)])
  pairs$trait_name_b <- unname(trait_names[as.character(pairs$trait_id_b)])

  families <- build_program_families(
    core,
    seed = settings$seed,
    program_data = program_data,
    mutual_best = settings$mutual_best
  )

  loci <- .canonical_program_loci(decomps, scored$bridges)
  traits <- .correspondence_traits(decomps, loci)
  trait_pairs <- .correspondence_trait_pairs(decomps, loci, pairs, settings$min_shared_loci)
  .warn_low_overlap(trait_pairs, settings$min_shared_loci)
  q_floor <- .permutation_q_floor(pairs, settings$n_perm)
  if (is.finite(q_floor) && q_floor > settings$fdr_threshold / 2) {
    warning(
      "Program pairs at the permutation floor (p = 1/", settings$n_perm + 1, ") have q = ",
      signif(q_floor, 3), " across ", sum(is.finite(pairs$q_concordance)), " scored pairs, ",
      "close to or above fdr_threshold = ", settings$fdr_threshold, "; increase n_perm.",
      call. = FALSE
    )
  }

  family_enrichment <- NULL
  if (isTRUE(annotate)) {
    family_enrichment <- .family_enrichment(families$nodes, decomps)
  }

  out <- list(
    traits = traits,
    trait_pairs = trait_pairs,
    pairs = pairs,
    families = families$families,
    nodes = families$nodes,
    family_loci = families$family_loci,
    edges = families$edges,
    graph = families$graph,
    modularity = families$modularity,
    n_unlinked = families$n_unlinked,
    loci = loci,
    family_enrichment = family_enrichment,
    lookup = if (is.null(scored$lookup)) .empty_lookup() else scored$lookup,
    q_floor = q_floor,
    scored = scored,
    bridges = scored$bridges,
    decompositions = decomps,
    settings = settings,
    call = NULL,
    gpmapr_version = as.character(utils::packageVersion("gpmapr")),
    created = Sys.time()
  )
  return(structure(out, class = "gpmap_correspondence"))
}


# The single-trait support of every decomposition, with the other anchors as
# co-anchors. A decomposition made before the test existed gets it here, using
# the other uploads' own coloc-group counts and fetching the rest; an existing
# table only has its co-anchor flags brought up to date.
.correspondence_single_trait <- function(decomps, verbose = TRUE) {
  ids <- names(decomps)
  known <- .upload_coloc_counts(decomps)
  for (id in ids) {
    d <- decomps[[id]]
    if (is.null(d$single_trait_support)) {
      if (!any(as.character(d$programs$confidence_tier) %in% "single_trait")) {
        d$single_trait_support <- .empty_single_trait_support()
      } else {
        support <- tryCatch(
          .single_trait_support_table(d$fit, d$summary, id, coanchor_ids = ids, coloc_counts = known),
          error = function(e) {
            if (verbose) message("Single-trait support not tested for ", id, ": ", conditionMessage(e))
            return(NULL)
          }
        )
        d$single_trait_support <- if (is.null(support)) .empty_single_trait_support() else support
        d$programs <- .attach_single_trait_support(d$programs, support)
      }
    } else if (nrow(d$single_trait_support) > 0) {
      s <- d$single_trait_support
      s$coanchor <- s$coanchor | (!is.na(s$dominant_trait_id) & s$dominant_trait_id %in% setdiff(ids, id))
      d$single_trait_support <- s
    }
    decomps[[id]] <- d
  }
  return(decomps)
}


# Each uploaded anchor's own number of coloc groups, keyed by its GUID.
.upload_coloc_counts <- function(decomps) {
  counts <- lapply(decomps, function(d) {
    id <- as.character(d$trait$id)
    if (!is_guid(id)) {
      return(NULL)
    }
    return(stats::setNames(.own_coloc_group_count(d$coloc_groups, id), id))
  })
  return(unlist(unname(counts)))
}


# The lookup of each pair in both directions: program a's SNPs in trait b
# (lookup_ab_*) and program b's in trait a (lookup_ba_*). A result from before
# the lookup existed gets NA columns.
.join_lookup <- function(pairs, lookup) {
  if (is.null(lookup)) {
    lookup <- .empty_lookup()
  }
  key <- paste(lookup$program_id, lookup$partner_trait_id, sep = "\r")
  for (dir in c("ab", "ba")) {
    from <- if (dir == "ab") pairs$program_id_a else pairs$program_id_b
    to <- if (dir == "ab") pairs$trait_id_b else pairs$trait_id_a
    i <- match(paste(as.character(from), as.character(to), sep = "\r"), key)
    pairs[[paste0("lookup_", dir, "_n")]] <- lookup$n_snps[i]
    pairs[[paste0("lookup_", dir, "_score")]] <- lookup$score[i]
    pairs[[paste0("lookup_", dir, "_p")]] <- lookup$p[i]
    pairs[[paste0("lookup_", dir, "_q")]] <- lookup$q[i]
  }
  return(pairs)
}


# Every program locus of every trait, on GPMap's shared coloc_group_id
# numbering (an upload's loci through its locus bridges).
.canonical_program_loci <- function(decomps, bridges) {
  rows <- lapply(decomps, function(d) {
    l <- d$loadings
    if (is.null(l) || nrow(l) == 0) {
      return(NULL)
    }
    l <- l[!is.na(l$coloc_group_id), , drop = FALSE]
    out <- dplyr::distinct(
      data.frame(
        trait_id = as.character(l$trait_id), trait_name = as.character(l$trait_name),
        coloc_group_id = as.character(l$coloc_group_id), high_confidence = l$high_confidence,
        stringsAsFactors = FALSE
      )
    )
    out$locus <- canonical_locus_ids(out$coloc_group_id, d$trait$id, bridges)
    return(out)
  })
  out <- dplyr::bind_rows(rows)
  if (nrow(out) == 0) {
    return(data.frame(
      trait_id = character(0), trait_name = character(0), coloc_group_id = character(0),
      high_confidence = logical(0), locus = character(0), stringsAsFactors = FALSE
    ))
  }
  return(out)
}


.correspondence_traits <- function(decomps, loci) {
  return(dplyr::bind_rows(lapply(decomps, function(d) {
    l <- loci[loci$trait_id == d$trait$id, , drop = FALSE]
    return(data.frame(
      trait_id = d$trait$id,
      trait_name = d$trait$name,
      n_programs = length(unique(d$loadings$program_id)),
      n_loci = length(unique(l$locus)),
      n_high_conf_loci = length(unique(l$locus[l$high_confidence])),
      stringsAsFactors = FALSE
    ))
  })))
}


# One row per trait pair. n_hc_loci_shared counts the high-confidence loci both
# traits carry, the count min_shared_loci is applied to when program pairs are
# tiered; low_overlap flags a pair whose count is below it, so few that its
# links cannot be high tier. frac_loci_shared is n_loci_shared over the
# smaller trait's loci, for display only.
.correspondence_trait_pairs <- function(decomps, loci, pairs, min_shared_loci = 3L) {
  ids <- names(decomps)
  loci_by_trait <- split(loci$locus, loci$trait_id)
  hc_loci_by_trait <- split(loci$locus[loci$high_confidence %in% TRUE], loci$trait_id[loci$high_confidence %in% TRUE])
  tier_levels <- c("high", "medium", "low", "none")
  return(dplyr::bind_rows(lapply(utils::combn(ids, 2, simplify = FALSE), function(tp) {
    in_pair <- (as.character(pairs$trait_id_a) == tp[1] & as.character(pairs$trait_id_b) == tp[2]) |
      (as.character(pairs$trait_id_a) == tp[2] & as.character(pairs$trait_id_b) == tp[1])
    p <- pairs[in_pair, , drop = FALSE]
    tiers <- table(factor(p$tier, levels = tier_levels))
    linked <- p[p$linked, , drop = FALSE]
    check <- if ("direction_check" %in% names(linked)) linked$direction_check else character(0)
    n_shared <- length(intersect(loci_by_trait[[tp[1]]], loci_by_trait[[tp[2]]]))
    n_hc_shared <- length(intersect(hc_loci_by_trait[[tp[1]]], hc_loci_by_trait[[tp[2]]]))
    n_smaller <- min(length(unique(loci_by_trait[[tp[1]]])), length(unique(loci_by_trait[[tp[2]]])))
    return(data.frame(
      trait_id_a = tp[1],
      trait_id_b = tp[2],
      trait_name_a = decomps[[tp[1]]]$trait$name,
      trait_name_b = decomps[[tp[2]]]$trait$name,
      n_loci_shared = n_shared,
      n_hc_loci_shared = n_hc_shared,
      frac_loci_shared = if (n_smaller > 0) n_shared / n_smaller else NA_real_,
      low_overlap = n_hc_shared < min_shared_loci,
      n_pairs = nrow(p),
      n_high = as.integer(tiers[["high"]]),
      n_medium = as.integer(tiers[["medium"]]),
      n_low = as.integer(tiers[["low"]]),
      n_none = as.integer(tiers[["none"]]),
      n_concordant = sum(linked$direction_profile == "concordant", na.rm = TRUE),
      n_antagonistic = sum(linked$direction_profile == "antagonistic", na.rm = TRUE),
      n_rg_agree = sum(check == "agree", na.rm = TRUE),
      n_rg_conflict = sum(check == "conflict", na.rm = TRUE),
      stringsAsFactors = FALSE
    ))
  })))
}


# Warn once for every trait pair with fewer than min_shared_loci shared
# high-confidence loci.
.warn_low_overlap <- function(trait_pairs, min_shared_loci) {
  low <- trait_pairs[trait_pairs$low_overlap, , drop = FALSE]
  if (nrow(low) == 0) {
    return(invisible(NULL))
  }
  what <- sprintf(
    "%s ~ %s (%d)", low$trait_name_a, low$trait_name_b, as.integer(low$n_hc_loci_shared)
  )
  warning(
    "Trait pairs that share few colocalising loci: ", paste(what, collapse = "; "),
    ", fewer than min_shared_loci = ", min_shared_loci, " high-confidence loci in common. ",
    "Their program pairs cannot be checked at shared SNPs (locus_status too_few_loci), so ",
    "none can reach the high tier and a link rests on the trait profile alone; no links ",
    "does not mean the traits are unrelated, only that this analysis has little to compare ",
    "them on.",
    call. = FALSE
  )
  return(invisible(NULL))
}


# q of the pairs whose permutation p-value sits at its floor, 1 / (n_perm + 1).
.permutation_q_floor <- function(pairs, n_perm) {
  floor_p <- 1 / (n_perm + 1)
  at_floor <- is.finite(pairs$p_concordance) & abs(pairs$p_concordance - floor_p) < 1e-12
  if (!any(at_floor)) {
    return(NA_real_)
  }
  return(min(pairs$q_concordance[at_floor], na.rm = TRUE))
}


# Per family and trait: the high-confidence SNPs of the family's programs in
# that trait, enriched against the trait's own SNPs for trait categories and
# tissues, and for pathways through their colocalizing QTL genes.
.family_enrichment <- function(nodes, decomps) {
  empty <- list(
    summary = data.frame(
      family = character(0), trait_id = character(0), trait_name = character(0),
      programs = character(0), n_snps = integer(0), status = character(0),
      stringsAsFactors = FALSE
    ),
    categories = NULL, tissues = NULL, pathways = NULL
  )
  if (is.null(nodes) || nrow(nodes) == 0) {
    return(empty)
  }
  groups <- split(nodes, list(nodes$family, nodes$trait_id), drop = TRUE)
  results <- lapply(groups, function(m) {
    tid <- as.character(m$trait_id[1])
    d <- decomps[[tid]]
    l <- d$loadings
    snps <- unique(l$snp_id[l$program_id %in% m$program_id & l$high_confidence])
    baseline <- unique(l$snp_id)
    info <- data.frame(
      family = m$family[1], trait_id = tid, trait_name = d$trait$name,
      programs = paste(sub("^.*:", "P", sort(m$program_id)), collapse = ", "),
      n_snps = length(snps), status = "ok", stringsAsFactors = FALSE
    )
    if (length(snps) < 5) {
      info$status <- "too few high-confidence SNPs"
      return(list(summary = info))
    }
    tag <- function(df) {
      if (is.null(df) || nrow(df) == 0) {
        return(NULL)
      }
      return(data.frame(family = info$family, trait_id = tid, df, stringsAsFactors = FALSE))
    }
    pw <- tryCatch(
      enrich_snp_set_pathways(snps, d$coloc_groups),
      error = function(e) return(NULL)
    )
    if (is.null(pw)) {
      info$status <- "pathways unavailable"
    }
    return(list(
      summary = info,
      categories = tag(enrich_snp_set(snps, baseline, d$coloc_groups, annotation = "trait_category")),
      tissues = tag(enrich_snp_set(snps, baseline, d$coloc_groups, annotation = "tissue")),
      pathways = if (is.null(pw)) NULL else tag(pw$pathways)
    ))
  })
  pick <- function(part) {
    out <- dplyr::bind_rows(lapply(results, function(r) return(r[[part]])))
    return(if (nrow(out) == 0) NULL else out)
  }
  summary <- pick("summary")
  family_num <- suppressWarnings(as.integer(sub("^family_", "", summary$family)))
  summary <- summary[order(family_num, summary$trait_name), , drop = FALSE]
  rownames(summary) <- NULL
  return(list(
    summary = summary,
    categories = pick("categories"),
    tissues = pick("tissues"),
    pathways = pick("pathways")
  ))
}
