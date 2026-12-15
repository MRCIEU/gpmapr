# Display tables for the create_report() templates (inst/reports/): rounding,
# ordering and column choice only, no analysis.

.report_settings_table <- function(settings) {
  groups <- .gpmap_settings_groups()
  return(dplyr::bind_rows(lapply(names(groups), function(g) {
    keys <- groups[[g]]
    return(data.frame(
      group = g, setting = keys,
      value = vapply(keys, function(k) paste(format(settings[[k]]), collapse = ", "), character(1)),
      stringsAsFactors = FALSE
    ))
  })))
}


.report_excluded_table <- function(excluded, include_background = FALSE) {
  ex <- excluded
  if (is.null(ex) || nrow(ex) == 0) {
    return(data.frame())
  }
  if (!include_background) {
    ex <- ex[ex$source != "background_duplicate", , drop = FALSE]
  }
  source_order <- c("anchor_trait", "duplicate_of_anchor", "proxy_group", "user", "background_duplicate")
  ex <- ex[order(ex$anchor_id, match(ex$source, source_order), ex$trait_name), , drop = FALSE]
  out <- data.frame(
    anchor_id = ex$anchor_id,
    source = ex$source,
    trait_id = ex$trait_id,
    trait_name = ex$trait_name,
    rule = ifelse(is.na(ex$rule), "", ex$rule),
    n_loci = ex$n_loci,
    coverage = round(ex$coverage, 2),
    pct_same_sign = round(ex$pct_same_sign),
    r_z = round(ex$r_z, 2),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  return(out)
}


.report_background_counts <- function(excluded) {
  ex <- excluded[excluded$source == "background_duplicate", , drop = FALSE]
  if (nrow(ex) == 0) {
    return(0L)
  }
  return(nrow(ex))
}


.report_fit_table <- function(d) {
  X <- d$fit$x_matrix
  p <- d$programs
  tiers <- table(factor(as.character(p$confidence_tier), levels = c("high", "medium", "single_trait", "low")))
  return(data.frame(
    n_snps = ncol(X),
    n_background_traits = nrow(X),
    fraction_observed = round(mean(!is.na(X)), 3),
    n_ebmf_factors = d$fit$cluster_details$n_programs,
    n_programs = nrow(p),
    n_dropped_small = if (is.null(d$summary$dropped_programs)) 0L else nrow(d$summary$dropped_programs),
    n_high = as.integer(tiers[["high"]]),
    n_medium = as.integer(tiers[["medium"]]),
    n_single_trait = as.integer(tiers[["single_trait"]]),
    n_low = as.integer(tiers[["low"]]),
    background_mean_S = round(d$summary$background$mean_similarity, 3),
    stringsAsFactors = FALSE
  ))
}


.report_program_table <- function(d) {
  p <- programs(d, tiers = NULL)
  if (nrow(p) == 0) {
    return(p)
  }
  col <- function(name) {
    return(if (name %in% names(p)) p[[name]] else rep(NA, nrow(p)))
  }
  return(data.frame(
    program = col("program_label"),
    confidence_tier = as.character(p$confidence_tier),
    n_snps_filtered = col("n_snps_filtered"),
    effective_n_traits = round(col("effective_n_traits"), 2),
    mean_internal_similarity = round(col("mean_internal_similarity"), 3),
    connectedness = round(col("connectedness"), 3),
    similarity_q = signif(col("similarity_q"), 2),
    similarity_z = round(col("similarity_z"), 1),
    factor_pve_pct = round(100 * col("factor_pve"), 2),
    replication = round(col("replication"), 2),
    parent_program = col("parent_program"),
    stringsAsFactors = FALSE
  ))
}


# The single_trait programs of one or more decompositions with their support
# test (single_trait_support()): the dominant trait, its overlap with the
# anchor against expectation, and the label.
.report_single_trait_table <- function(decomps) {
  if (inherits(decomps, "gpmap_decomposition")) {
    decomps <- list(decomps)
  }
  rows <- lapply(decomps, function(d) {
    s <- d$single_trait_support
    if (is.null(s) || nrow(s) == 0) {
      return(NULL)
    }
    label <- d$programs$program_label[match(s$program, d$programs$program)]
    return(data.frame(
      trait = d$trait$name,
      program = ifelse(is.na(label), paste0("P", s$program), trimws(label)),
      dominant_trait = .html_escape(ifelse(is.na(s$dominant_trait_name), "", s$dominant_trait_name)),
      co_anchor = ifelse(s$coanchor, "yes", ""),
      loci_shared = s$overlap_k,
      expected = round(s$overlap_expected, 1),
      ratio = round(s$overlap_ratio, 1),
      # As text: knitr::kable() rounds numbers to a fixed number of decimals, which shows q = 3e-27 as 0.
      overlap_q = ifelse(is.na(s$overlap_q), "", formatC(s$overlap_q, format = "g", digits = 2)),
      support = s$single_trait_support,
      stringsAsFactors = FALSE
    ))
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    return(data.frame())
  }
  rownames(out) <- NULL
  return(out)
}


.report_cards_table <- function(d) {
  cards <- program_cards(d)
  if (nrow(cards) == 0) {
    return(cards)
  }
  text_cols <- c("specific_traits", "categories", "tissues", "reactome", "kegg", "genes")
  for (col in text_cols) {
    cards[[col]] <- gsub("; ", "<br>", .html_escape(cards[[col]]), fixed = TRUE)
  }
  # Tissue hits are rare (see .report_suggestive_hits()), so a program with
  # none shows its leading tissues by nominal p instead, marked as such.
  top_tissues <- .report_suggestive_hits(d, "tissues")
  no_hit <- cards$tissues == "none" & cards$program %in% names(top_tissues)
  cards$tissues[no_hit] <- paste0(
    "none<br><span class=\"suggestive\">leading, n.s.:<br>",
    top_tissues[cards$program[no_hit]], "</span>"
  )
  return(data.frame(
    program = cards$program_label,
    confidence_tier = cards$confidence_tier,
    n_snps = cards$n_snps_filtered,
    effective_n_traits = round(cards$effective_n_traits, 2),
    cards[, text_cols],
    stringsAsFactors = FALSE
  ))
}


# How many of a decomposition's programs (in `tiers`) have at least one
# significant loading-based hit of one type. The report draws an enrichment
# figure only when two or more do: with one, the program cards already say it.
.report_n_programs_with_hits <- function(d, type, tiers = c("high", "medium")) {
  if (is.null(d$annotation)) {
    return(0L)
  }
  hits <- annotation(d, type)
  if (nrow(hits) == 0) {
    return(0L)
  }
  keep <- as.character(programs(d, tiers = tiers)$program)
  return(length(unique(hits$program[hits$significant & hits$program %in% keep])))
}


# The leading terms of each program's loading-based enrichment by nominal p
# (positive enrichment, p < `p`), whether or not they pass the FDR: one
# "term (p = ...)" string per program, items separated by "<br>", named by
# program number. With one test per tissue, about 5% of tissues reach p < 0.05 by
# chance, so these are leads to read with the rest of the card, not findings.
.report_suggestive_hits <- function(d, type = "tissues", n = 3L, p = 0.05,
                                    tiers = c("high", "medium")) {
  empty <- stats::setNames(character(0), character(0))
  if (is.null(d$annotation)) {
    return(empty)
  }
  hits <- annotation(d, type)
  if (nrow(hits) == 0) {
    return(empty)
  }
  term_col <- switch(type, categories = "trait_category", tissues = "tissue", pathways = "description")
  keep <- as.character(programs(d, tiers = tiers)$program)
  hits <- hits[hits$program %in% keep & is.finite(hits$p) & hits$p < p & hits$enrichment > 0, , drop = FALSE]
  if (nrow(hits) == 0) {
    return(empty)
  }
  hits <- hits[order(hits$program, hits$p), , drop = FALSE]
  progs <- unique(hits$program)
  out <- vapply(progs, function(k) {
    h <- utils::head(hits[hits$program == k, , drop = FALSE], n)
    return(paste0(
      .html_escape(h[[term_col]]), " (p = ", formatC(h$p, format = "g", digits = 2), ")",
      collapse = "<br>"
    ))
  }, character(1))
  names(out) <- progs
  return(out)
}


.report_links_table <- function(x, tiers = c("high", "medium", "low")) {
  l <- links(x, tiers = tiers)
  if (nrow(l) == 0) {
    return(l)
  }
  num <- function(name, digits, fn = round) {
    return(if (name %in% names(l)) fn(l[[name]], digits) else rep(NA, nrow(l)))
  }
  return(data.frame(
    program_a = l$label_a,
    program_b = l$label_b,
    tier = l$tier,
    profile_strength = l$profile_strength,
    phi_traits = num("phi_traits", 3),
    q_phi = num("q_phi", 2, signif),
    lookup_a_in_b = .report_lookup_label(l, "ab"),
    lookup_b_in_a = .report_lookup_label(l, "ba"),
    n_eff_traits = num("n_eff_traits", 1),
    top_traits = .html_escape(ifelse(is.na(l$top_traits), "", l$top_traits)),
    locus_status = l$locus_status,
    n_loci_shared = l$n_loci_shared,
    n_eff_loci = num("n_eff_loci", 1),
    alignment = num("alignment", 3),
    comparability = num("comparability", 3),
    q_concordance = num("q_concordance", 3, signif),
    direction_profile = l$direction_profile,
    rg = num("rg", 2),
    rg_ci = ifelse(
      is.finite(l$rg_ci_lower),
      sprintf("[%.2f, %.2f]", l$rg_ci_lower, l$rg_ci_upper), ""
    ),
    direction_check = ifelse(is.na(l$direction_check), "", l$direction_check),
    stringsAsFactors = FALSE
  ))
}


# The caution links of the single_trait programs (x$single_trait_pairs the tier
# rule would link), single-trait side first: the evidence beyond the profile
# first, then the measures. Empty when there are none or the result predates
# them.
.report_single_trait_pairs_table <- function(x) {
  s <- x$single_trait_pairs
  if (is.null(s) || nrow(s) == 0) {
    return(data.frame())
  }
  s <- s[s$caution_link, , drop = FALSE]
  if (nrow(s) == 0) {
    return(data.frame())
  }
  # Put a single-trait program on side a (both sides are when both are single_trait).
  flip <- !s$single_trait_a & s$single_trait_b
  swap <- function(a, b) return(list(a = ifelse(flip, b, a), b = ifelse(flip, a, b)))
  ids <- swap(as.character(s$program_id_a), as.character(s$program_id_b))
  names_ab <- swap(s$trait_name_a, s$trait_name_b)
  support <- swap(s$support_a, s$support_b)
  look_ab <- .report_lookup_label(s, "ab")
  look_ba <- .report_lookup_label(s, "ba")
  looks <- swap(look_ab, look_ba)
  label_b <- .program_display_label(ids$b, names_ab$b)
  label_b <- ifelse(!is.na(support$b), paste0(label_b, " (single_trait)"), label_b)
  num <- function(name, digits, fn = round) {
    return(if (name %in% names(s)) fn(s[[name]], digits) else rep(NA, nrow(s)))
  }
  out <- data.frame(
    single_trait_program = .program_display_label(ids$a, names_ab$a),
    support = ifelse(is.na(support$a), "", support$a),
    matches = label_b,
    partner_family = ifelse(is.na(s$partner_family), "", s$partner_family),
    match_basis = s$match_basis,
    evidence = s$evidence,
    tier = s$tier,
    phi_traits = num("phi_traits", 3),
    n_eff_traits = num("n_eff_traits", 1),
    top_traits = .html_escape(ifelse(is.na(s$top_traits), "", s$top_traits)),
    locus_status = s$locus_status,
    shared_loci = ifelse(is.finite(s$overlap_k), sprintf("%d of %d", as.integer(s$overlap_k), as.integer(s$n_loci_universe)), ""),
    # As text: knitr::kable() rounds numbers to a fixed number of decimals, which shows q = 3e-27 as 0.
    overlap_q = ifelse(is.finite(s$overlap_q), formatC(s$overlap_q, format = "g", digits = 2), ""),
    lookup_single_in_other = looks$a,
    lookup_other_in_single = looks$b,
    direction_profile = s$direction_profile,
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  return(out)
}


# The programs carried by another anchor of the comparison (x$single_trait_coanchor),
# those with evidence first. Empty when there are none or the result predates them.
.report_single_trait_coanchor_table <- function(x) {
  co <- x$single_trait_coanchor
  if (is.null(co) || nrow(co) == 0) {
    return(data.frame())
  }
  look <- ifelse(
    is.finite(co$lookup_score),
    sprintf("%.2f (q %s, %d SNPs)", co$lookup_score, signif(co$lookup_q, 2), as.integer(co$lookup_n)),
    ifelse(is.finite(co$lookup_n), sprintf("%d SNPs", as.integer(co$lookup_n)), "")
  )
  partner_name <- co$anchor_name
  out <- data.frame(
    program = .program_display_label(co$program_id, co$trait_name),
    tier = co$tier,
    carried_by = .html_escape(co$anchor_name),
    share = sprintf("%.0f%%", 100 * co$anchor_share),
    in_main_link = ifelse(co$main_link, "yes", ""),
    evidence = co$evidence,
    support = ifelse(is.na(co$support), "", co$support),
    lookup_in_anchor = look,
    anchor_program = ifelse(is.na(co$partner_program_id), "", .program_display_label(co$partner_program_id, partner_name)),
    shared_loci = ifelse(is.finite(co$overlap_k), sprintf("%d of %d", as.integer(co$overlap_k), as.integer(co$n_loci_universe)), ""),
    overlap_q = ifelse(is.finite(co$overlap_q), formatC(co$overlap_q, format = "g", digits = 2), ""),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  return(out)
}


# "score (q, n SNPs)" of the lookup in one direction ("ab": program a's SNPs
# in trait b); "n SNPs" alone when too few SNPs were looked up, and empty when
# there was no lookup.
.report_lookup_label <- function(l, dir) {
  col <- function(stat) {
    name <- paste0("lookup_", dir, "_", stat)
    return(if (name %in% names(l)) l[[name]] else rep(NA, nrow(l)))
  }
  n <- col("n")
  score <- col("score")
  q <- col("q")
  return(ifelse(
    is.finite(score),
    sprintf("%.2f (q %s, %d SNPs)", score, signif(q, 2), as.integer(n)),
    ifelse(is.finite(n), sprintf("%d SNPs", as.integer(n)), "")
  ))
}


.report_tier_table <- function(x) {
  tp <- x$trait_pairs
  return(data.frame(
    trait_pair = paste(tp$trait_name_a, "~", tp$trait_name_b),
    n_loci_shared = tp$n_loci_shared,
    n_hc_loci_shared = tp$n_hc_loci_shared,
    low_overlap = ifelse(tp$low_overlap, "yes", ""),
    high = tp$n_high, medium = tp$n_medium, low = tp$n_low, none = tp$n_none,
    stringsAsFactors = FALSE
  ))
}


.report_direction_table <- function(x) {
  l <- links(x)
  if (nrow(l) == 0) {
    return(data.frame())
  }
  l$trait_pair <- paste(l$trait_name_a, "~", l$trait_name_b)
  l$rg_check <- ifelse(is.na(l$direction_check), "no call", l$direction_check)
  out <- l |>
    dplyr::count(trait_pair, direction_profile, rg_check) |>
    tidyr::pivot_wider(names_from = rg_check, values_from = n, values_fill = 0)
  return(as.data.frame(out, stringsAsFactors = FALSE))
}


.report_family_table <- function(x) {
  f <- families(x)
  if (nrow(f) == 0) {
    return(f)
  }
  members <- vapply(f$family, function(fam) {
    m <- x$nodes[x$nodes$family == fam, , drop = FALSE]
    return(paste(.program_display_label(m$program_id, m$trait_name), collapse = "<br>"))
  }, character(1))
  f$mean_phi <- round(f$mean_phi, 2)
  f$members <- members
  f$traits <- NULL
  front <- c("family", "members")
  return(f[, c(front, setdiff(names(f), front)), drop = FALSE])
}


.html_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  return(gsub(">", "&gt;", x, fixed = TRUE))
}
