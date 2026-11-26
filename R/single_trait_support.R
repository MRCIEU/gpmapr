#' @title Support for Single-Trait Programs
#' @description A `single_trait` program passes the similarity test but its
#' trait loadings rest on one background trait (`effective_n_traits <
#' min_effective_traits`; see [summarise_ebmf_programs()]). Under the null such
#' a program arises when one background trait happens to have signals at
#' several of the anchor's loci. This asks whether the program's dominant
#' trait colocalizes with the anchor at more loci than its genome-wide number
#' of loci predicts, and labels the program accordingly. The label is reported
#' beside the tier and never changes it.
#'
#' **The test.** For each background trait \eqn{t} of the fit, \eqn{k_t} is
#' the number of the anchor's loci (LD blocks) where \eqn{t} colocalizes with
#' the anchor, and \eqn{n_t} is \eqn{t}'s number of coloc groups across the
#' GPMap (`num_coloc_groups`; for an uploaded GWAS, its own coloc groups). The
#' expected overlap is \eqn{c\, n_t}, with \eqn{c} the median of \eqn{k_t /
#' n_t} over the anchor's background traits with \eqn{n_t \ge}
#' `min_coloc_groups`, so a typical background trait is the reference and
#' neither the number of LD blocks nor the anchor's overall sharing needs to be
#' known. `overlap_p` is the Poisson probability of \eqn{k_t} or more, and
#' `overlap_q` its Benjamini-Hochberg adjustment across the anchor's
#' background traits. A single_trait program is `"enriched"` when its dominant
#' trait (largest |trait loading|, anchor excluded) has `overlap_q <
#' q_threshold`, `"not_enriched"` when it does not, and `"untested"` when the
#' dominant trait's count is unknown or below `min_coloc_groups`.
#'
#' **Calibration.** In null simulations where every background trait has a
#' genome-wide count drawn at its own density, no single_trait program was
#' labelled enriched (0 of 204 over 90 replicates), and no background trait
#' reached `overlap_q < 0.05` in any replicate; the Poisson tail is
#' conservative against the hypergeometric. See the supplementary notes in
#' `article/`.
#'
#' **Use.** The label says which single_trait programs describe sharing with
#' one trait beyond chance (for example, another anchor of a comparison, which
#' is flagged as `coanchor`). Such programs are not entered into
#' [trait_correspondence()]: a profile carried by one trait gives a profile
#' congruence of about 1 or 0 with any other program, whatever their biology.
#' A very large `overlap_ratio` usually means the dominant trait restates the
#' anchor (a subtype, medication or treatment of it).
#' @param x A [decompose_trait()] result.
#' @param coanchor_ids Trait ids of other anchors analysed with this one; a
#'   program whose dominant trait is one of them, or another uploaded GWAS, has
#'   `coanchor = TRUE`.
#' @param coloc_counts Optional named numeric vector of each trait's number of
#'   coloc groups in the GPMap, keyed by trait id. Counts not supplied are
#'   fetched from the GPMap (its list of traits for GPMap traits, the upload's
#'   result ([get_gwas()]) for an uploaded GWAS).
#' @param q_threshold BH threshold for `"enriched"`. Defaults to `0.05`.
#' @param min_coloc_groups Traits with fewer coloc groups are left out of the
#'   test and of the reference. Defaults to `5`.
#' @return A data.frame with one row per single_trait program: `program`,
#'   `program_id`, `dominant_trait_id`, `dominant_trait_name`,
#'   `dominant_share` (its share of the program's squared trait loadings),
#'   `coanchor`, `overlap_k`, `coloc_groups`, `overlap_expected`,
#'   `overlap_ratio`, `overlap_p`, `overlap_q` and `single_trait_support`.
#' @concept trait decomposition
#' @export
single_trait_support <- function(x, coanchor_ids = NULL, coloc_counts = NULL, q_threshold = 0.05,
                                 min_coloc_groups = 5) {
  if (!inherits(x, "gpmap_decomposition")) {
    stop("x must come from decompose_trait()", call. = FALSE)
  }
  return(.single_trait_support_table(
    fit = x$fit, summary = x$summary, target_id = x$trait$id, coanchor_ids = coanchor_ids,
    coloc_counts = coloc_counts, fetch = TRUE, q_threshold = q_threshold,
    min_coloc_groups = min_coloc_groups
  ))
}


# The single-trait support table from a fit and its summary. With fetch = FALSE
# no count is fetched, so a dominant trait without a supplied count is untested.
.single_trait_support_table <- function(fit, summary, target_id, coanchor_ids = NULL, coloc_counts = NULL,
                                        fetch = TRUE, q_threshold = 0.05, min_coloc_groups = 5) {
  programs <- summary$programs
  single <- programs$program[as.character(programs$confidence_tier) %in% "single_trait"]
  if (length(single) == 0) {
    return(.empty_single_trait_support())
  }
  target_id <- as.character(target_id)
  profiles <- extract_program_loadings(fit, summary, valid_only = FALSE)$profiles
  dominant <- .dominant_traits(profiles, target_id, single)
  overlap <- .anchor_trait_overlap(fit, target_id)
  counts <- .coloc_counts_for(names(overlap), coloc_counts, fetch = fetch)
  enrichment <- .overlap_enrichment(overlap, counts, min_coloc_groups = min_coloc_groups)
  return(.label_single_trait(dominant, enrichment, target_id, coanchor_ids, q_threshold))
}


.empty_single_trait_support <- function() {
  return(data.frame(
    program = integer(0), program_id = character(0), dominant_trait_id = character(0),
    dominant_trait_name = character(0), dominant_share = numeric(0), coanchor = logical(0),
    overlap_k = numeric(0), coloc_groups = numeric(0), overlap_expected = numeric(0),
    overlap_ratio = numeric(0), overlap_p = numeric(0), overlap_q = numeric(0),
    single_trait_support = character(0), stringsAsFactors = FALSE
  ))
}


# The dominant background trait of each program (largest |loading|, anchor
# excluded) and its share of the program's squared trait loadings.
.dominant_traits <- function(profiles, target_id, programs) {
  p <- profiles[as.character(profiles$feature_trait_id) != target_id &
                  profiles$program %in% programs & is.finite(profiles$loading), , drop = FALSE]
  rows <- lapply(programs, function(k) {
    pk <- p[p$program == k, , drop = FALSE]
    if (nrow(pk) == 0 || sum(pk$loading^2) == 0) {
      return(data.frame(program = k, dominant_trait_id = NA_character_, dominant_trait_name = NA_character_,
                        dominant_share = NA_real_, stringsAsFactors = FALSE))
    }
    i <- which.max(abs(pk$loading))
    return(data.frame(
      program = k, dominant_trait_id = as.character(pk$feature_trait_id[i]),
      dominant_trait_name = as.character(pk$feature_trait_name[i]),
      dominant_share = pk$loading[i]^2 / sum(pk$loading^2), stringsAsFactors = FALSE
    ))
  })
  return(do.call(rbind, rows))
}


# k_t: for each background trait of the fit, the number of the anchor's loci
# (LD blocks where known, else coloc groups) at which it colocalizes with the
# anchor. A named numeric vector keyed by trait id.
.anchor_trait_overlap <- function(fit, target_id) {
  cg <- fit$coloc_groups
  traits <- setdiff(rownames(fit$x_matrix), target_id)
  if (is.null(cg) || nrow(cg) == 0 || length(traits) == 0) {
    return(stats::setNames(numeric(0), character(0)))
  }
  loci <- unique(fit$snp_info$coloc_group_id)
  cg <- cg[cg$coloc_group_id %in% loci & as.character(cg$trait_id) %in% traits, , drop = FALSE]
  block <- if ("ld_block" %in% names(cg) && !all(is.na(cg$ld_block))) {
    ifelse(is.na(cg$ld_block), paste0("cg", cg$coloc_group_id), cg$ld_block)
  } else {
    cg$coloc_group_id
  }
  k <- tapply(block, as.character(cg$trait_id), function(b) return(length(unique(b))))
  return(stats::setNames(as.numeric(k), names(k)))
}


# Observed against expected overlap for every background trait with a count of
# at least min_coloc_groups; the reference c is the median k / n over them.
.overlap_enrichment <- function(k, counts, min_coloc_groups = 5) {
  ids <- intersect(names(k), names(counts)[is.finite(counts) & counts >= min_coloc_groups])
  if (length(ids) == 0) {
    return(data.frame(trait_id = character(0), overlap_k = numeric(0), coloc_groups = numeric(0),
                      overlap_expected = numeric(0), overlap_ratio = numeric(0), overlap_p = numeric(0),
                      overlap_q = numeric(0), stringsAsFactors = FALSE))
  }
  kk <- as.numeric(k[ids])
  nn <- as.numeric(counts[ids])
  reference <- stats::median(kk / nn)
  expected <- reference * nn
  p <- stats::ppois(kk - 1, expected, lower.tail = FALSE)
  return(data.frame(
    trait_id = ids, overlap_k = kk, coloc_groups = nn, overlap_expected = expected,
    overlap_ratio = kk / expected, overlap_p = p, overlap_q = stats::p.adjust(p, method = "BH"),
    stringsAsFactors = FALSE
  ))
}


.label_single_trait <- function(dominant, enrichment, target_id, coanchor_ids, q_threshold) {
  e <- enrichment[match(dominant$dominant_trait_id, enrichment$trait_id), , drop = FALSE]
  out <- data.frame(
    program = dominant$program,
    program_id = paste0(target_id, ":", dominant$program),
    dominant_trait_id = dominant$dominant_trait_id,
    dominant_trait_name = dominant$dominant_trait_name,
    dominant_share = dominant$dominant_share,
    coanchor = !is.na(dominant$dominant_trait_id) &
      (dominant$dominant_trait_id %in% setdiff(as.character(coanchor_ids), target_id) |
         is_guid(dominant$dominant_trait_id)),
    overlap_k = e$overlap_k, coloc_groups = e$coloc_groups, overlap_expected = e$overlap_expected,
    overlap_ratio = e$overlap_ratio, overlap_p = e$overlap_p, overlap_q = e$overlap_q,
    stringsAsFactors = FALSE
  )
  out$single_trait_support <- ifelse(
    !is.finite(out$overlap_q), "untested",
    ifelse(out$overlap_q < q_threshold, "enriched", "not_enriched")
  )
  rownames(out) <- NULL
  return(out)
}


# Coloc-group counts for the trait ids: supplied values first, then (fetch =
# TRUE) the GPMap trait list for GPMap traits and each upload's own result for
# uploaded GWAS. Fetched counts are cached for the session.
.coloc_counts_for <- function(trait_ids, supplied = NULL, fetch = TRUE) {
  out <- stats::setNames(rep(NA_real_, length(trait_ids)), trait_ids)
  if (!is.null(supplied)) {
    hit <- intersect(trait_ids, names(supplied))
    out[hit] <- as.numeric(supplied[hit])
  }
  if (!fetch) {
    return(out)
  }
  missing <- names(out)[is.na(out)]
  numeric_ids <- missing[!is_guid(missing)]
  if (length(numeric_ids) > 0) {
    all_counts <- .gpmap_coloc_counts()
    out[numeric_ids] <- as.numeric(all_counts[numeric_ids])
  }
  for (guid in missing[is_guid(missing)]) {
    out[[guid]] <- .upload_coloc_count(guid)
  }
  return(out)
}


.single_trait_cache <- new.env(parent = emptyenv())

# num_coloc_groups of every GPMap trait, keyed by trait id.
.gpmap_coloc_counts <- function() {
  url <- getOption("gpmap_url")
  if (is.null(.single_trait_cache$counts[[url]])) {
    tr <- traits_api()$traits
    if (is.null(.single_trait_cache$counts)) .single_trait_cache$counts <- list()
    .single_trait_cache$counts[[url]] <- stats::setNames(as.numeric(tr$num_coloc_groups), as.character(tr$id))
  }
  return(.single_trait_cache$counts[[url]])
}


# An uploaded GWAS's own number of coloc groups.
.upload_coloc_count <- function(guid) {
  key <- paste0(getOption("gpmap_url"), "|", guid)
  if (is.null(.single_trait_cache$uploads[[key]])) {
    if (is.null(.single_trait_cache$uploads)) .single_trait_cache$uploads <- list()
    gwas <- get_gwas(guid)
    .single_trait_cache$uploads[[key]] <- .own_coloc_group_count(gwas$coloc_groups, c(guid, gwas$trait$id))
  }
  return(.single_trait_cache$uploads[[key]])
}


# An upload's own rows are those stamped with its GUID (trait() / decompose_trait()) or, in a get_gwas()
# result, its source "upload" rows of its own gwas_upload_id; upload_ids may hold both ids.
.own_coloc_group_count <- function(coloc_groups, upload_ids) {
  if (is.null(coloc_groups) || nrow(coloc_groups) == 0) {
    return(NA_real_)
  }
  upload_ids <- as.character(upload_ids)
  own <- as.character(coloc_groups$trait_id) %in% upload_ids
  if (all(c("source", "gwas_upload_id") %in% names(coloc_groups))) {
    own <- own | (coloc_groups$source %in% "upload" & as.character(coloc_groups$gwas_upload_id) %in% upload_ids)
  }
  n <- length(unique(coloc_groups$coloc_group_id[own]))
  return(if (n == 0) NA_real_ else as.numeric(n))
}


# Add the label (and the dominant trait, ratio and q) to a programs table;
# programs that are not single_trait get NA.
.attach_single_trait_support <- function(programs, support) {
  cols <- c("single_trait_support", "dominant_trait_name", "overlap_ratio", "overlap_q")
  i <- if (is.null(support)) rep(NA_integer_, nrow(programs)) else match(programs$program, support$program)
  for (col in cols) {
    programs[[col]] <- if (is.null(support)) rep(NA, nrow(programs)) else support[[col]][i]
  }
  return(programs)
}
