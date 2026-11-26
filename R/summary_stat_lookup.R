# Summary-statistic lookup of each program in the other traits of a
# correspondence (see trait_correspondence()).
#
# For a program of anchor trait A and a partner trait B, B's z-score is looked
# up at each of the program's high-confidence SNPs, on A's risk allele, and the
# loading-weighted score
#   score = sum_l f(l) z_B(l) / sqrt(sum_l f(l)^2)
# (f the program's sign-oriented SNP loadings, as for phi) is compared with the
# same score at random same-size sets of A's other loci where B has a z-score,
# keeping the program's loadings: a two-sided permutation p-value, BH-adjusted
# across every (program, partner) test. The sign of the score is the sign of
# the program's effect on B, so it is comparable with the sign of phi.
#
# Summary statistics come from the GPMap: the file it processed from each
# uploaded GWAS (get_gwas_summary_stats_api()). It covers the LD blocks where
# the upload has a signal, so a program is only looked up at the loci in the
# partner's blocks, and the null is drawn from the anchor's loci in the same
# blocks. SNPs are matched on GRCh38 position and alleles; palindromic SNPs are
# left out. Traits that are not uploads have no summary statistics here.


.lookup_min_snps <- 3L


# One row per program of every trait and every other trait of the
# correspondence. `sumstats_fn(trait_id, positions)` returns that trait's
# summary statistics (CHR, BP, EA, OA, Z) at the "chr:bp" positions, or NULL.
.summary_stat_lookup <- function(decomps, n_perm, seed, sumstats_fn = .lookup_summary_stats,
                                 verbose = TRUE) {
  trait_ids <- names(decomps)
  loci <- lapply(decomps, .lookup_anchor_loci)
  positions <- unique(unlist(lapply(loci, function(l) return(.position_key(l$chr, l$bp))), use.names = FALSE))
  stats <- .fetch_lookup_stats(decomps, positions, sumstats_fn, verbose)

  set.seed(seed)
  rows <- list()
  for (t in trait_ids) {
    own <- .lookup_match(loci[[t]], stats[[t]])
    programs <- .lookup_program_members(decomps[[t]])
    for (partner in setdiff(trait_ids, t)) {
      z <- .lookup_partner_z(own, stats[[partner]])
      for (pid in names(programs)) {
        res <- .lookup_score(programs[[pid]], z, n_perm)
        if (is.null(stats[[t]]) || is.null(stats[[partner]])) {
          res$reason <- "no GPMap summary statistics for both traits"
        }
        rows[[length(rows) + 1]] <- data.frame(
          program_id = pid, trait_id = t, partner_trait_id = partner, res,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(rows) == 0) {
    return(.empty_lookup())
  }
  out <- do.call(rbind, rows)
  out$q <- NA_real_
  ok <- is.finite(out$p)
  if (any(ok)) {
    out$q[ok] <- stats::p.adjust(out$p[ok], method = "BH")
  }
  rownames(out) <- NULL
  return(out[, names(.empty_lookup())])
}


# Each upload's summary statistics at the positions (NULL for a trait that is
# not an upload, or whose download failed, with a warning).
.fetch_lookup_stats <- function(decomps, positions, sumstats_fn, verbose) {
  stats <- list()
  for (t in names(decomps)) {
    if (!is_guid(t)) {
      next
    }
    if (verbose) message("Fetching GPMap summary statistics of ", decomps[[t]]$trait$name)
    stats[[t]] <- tryCatch(sumstats_fn(t, positions), error = function(e) {
      warning("No summary-statistic lookup with ", t, ": its summary statistics could not be fetched (",
              conditionMessage(e), ")", call. = FALSE)
      return(NULL)
    })
  }
  return(stats)
}


.empty_lookup <- function() {
  return(data.frame(
    program_id = character(0), trait_id = character(0), partner_trait_id = character(0),
    n_snps = integer(0), n_members = integer(0), n_pool = integer(0),
    score = numeric(0), p = numeric(0), q = numeric(0), reason = character(0),
    stringsAsFactors = FALSE
  ))
}


# The trait's loci (the SNPs of its fit): snp_id, chr, bp and, when the
# variant's display_snp names them ("chr:bp A/G"), its two alleles.
.lookup_anchor_loci <- function(d) {
  info <- d$fit$snp_info
  if (is.null(info) || nrow(info) == 0) {
    return(data.frame(snp_id = character(0), chr = character(0), bp = numeric(0),
                      allele_1 = character(0), allele_2 = character(0), stringsAsFactors = FALSE))
  }
  info <- unique(info[, c("snp_id", "chr", "bp", "display_snp")])
  alleles <- regmatches(info$display_snp, regexec("([ACGT]+)/([ACGT]+)$", info$display_snp))
  return(data.frame(
    snp_id = as.character(info$snp_id),
    chr = as.character(info$chr),
    bp = as.numeric(info$bp),
    allele_1 = vapply(alleles, function(a) return(if (length(a) == 3) a[[2]] else NA_character_), character(1)),
    allele_2 = vapply(alleles, function(a) return(if (length(a) == 3) a[[3]] else NA_character_), character(1)),
    stringsAsFactors = FALSE
  ))
}


# Each program's high-confidence SNPs and their sign-oriented loadings (the
# extraction's), as named numeric vectors keyed by program_id.
.lookup_program_members <- function(d) {
  ld <- d$extraction$loadings
  if (is.null(ld) || nrow(ld) == 0) {
    return(list())
  }
  ids <- unique(as.character(ld$program_id))
  ld <- ld[ld$high_confidence %in% TRUE, , drop = FALSE]
  return(stats::setNames(lapply(ids, function(pid) {
    rows <- ld[as.character(ld$program_id) == pid, , drop = FALSE]
    return(stats::setNames(rows$loading, as.character(rows$snp_id)))
  }), ids))
}


# A trait's own row at each of its loci: one row per snp_id with ea, oa and z,
# matched on position and (when known) the variant's alleles; loci with no
# single match, a palindromic variant or z = 0 are left out. `risk` is the
# allele that raises the trait.
.lookup_match <- function(loci, stats) {
  empty <- data.frame(snp_id = character(0), chr = character(0), bp = numeric(0), ea = character(0),
                      oa = character(0), z = numeric(0), risk = character(0), stringsAsFactors = FALSE)
  if (is.null(stats) || nrow(stats) == 0 || nrow(loci) == 0) {
    return(empty)
  }
  stats$key <- .position_key(stats$CHR, stats$BP)
  loci$key <- .position_key(loci$chr, loci$bp)
  m <- merge(loci, stats, by = "key")
  known <- !is.na(m$allele_1) & !is.na(m$allele_2)
  same_variant <- (m$EA == m$allele_1 & m$OA == m$allele_2) | (m$EA == m$allele_2 & m$OA == m$allele_1)
  m <- m[!known | same_variant, , drop = FALSE]
  m <- m[!.palindromic(m$EA, m$OA) & is.finite(m$Z) & m$Z != 0, , drop = FALSE]
  m <- m[!(m$snp_id %in% m$snp_id[duplicated(m$snp_id)]), , drop = FALSE]
  if (nrow(m) == 0) {
    return(empty)
  }
  return(data.frame(
    snp_id = m$snp_id, chr = m$chr, bp = m$bp, ea = m$EA, oa = m$OA, z = m$Z,
    risk = ifelse(m$Z > 0, m$EA, m$OA), stringsAsFactors = FALSE
  ))
}


# The partner's z at the anchor's matched loci, on the anchor's risk allele:
# a named vector keyed by snp_id. Variants whose alleles differ are left out.
.lookup_partner_z <- function(own, partner_stats) {
  if (is.null(partner_stats) || nrow(own) == 0) {
    return(stats::setNames(numeric(0), character(0)))
  }
  partner_stats$key <- .position_key(partner_stats$CHR, partner_stats$BP)
  own$key <- .position_key(own$chr, own$bp)
  m <- merge(own, partner_stats, by = "key")
  same <- m$EA == m$ea & m$OA == m$oa
  flipped <- m$EA == m$oa & m$OA == m$ea
  m <- m[(same | flipped) & is.finite(m$Z), , drop = FALSE]
  m <- m[!(m$snp_id %in% m$snp_id[duplicated(m$snp_id)]), , drop = FALSE]
  z <- ifelse(m$EA == m$risk, m$Z, -m$Z)
  return(stats::setNames(z, m$snp_id))
}


# Score and two-sided permutation p-value of one program against one partner.
.lookup_score <- function(f, z, n_perm, min_snps = .lookup_min_snps) {
  looked_up <- intersect(names(f), names(z))
  pool <- z[setdiff(names(z), names(f))]
  out <- data.frame(
    n_snps = length(looked_up), n_members = length(f), n_pool = length(pool),
    score = NA_real_, p = NA_real_, reason = NA_character_, stringsAsFactors = FALSE
  )
  if (length(looked_up) < min_snps) {
    out$reason <- paste0("fewer than ", min_snps, " program SNPs in both traits' summary statistics")
    return(out)
  }
  if (length(pool) == 0) {
    out$reason <- "no other loci of the anchor in the partner's summary statistics"
    return(out)
  }
  w <- f[looked_up]
  norm <- sqrt(sum(w^2))
  out$score <- sum(w * z[looked_up]) / norm
  n <- length(w)
  # Without replacement when the pool is big enough; otherwise sets would
  # repeat almost every locus, so loci are drawn with replacement.
  replace <- length(pool) < 2 * n
  draws <- matrix(
    unlist(lapply(seq_len(n_perm), function(i) {
      return(sample.int(length(pool), n, replace = replace))
    }), use.names = FALSE),
    nrow = n_perm, byrow = TRUE
  )
  null <- as.vector(matrix(pool[draws], nrow = n_perm) %*% w) / norm
  out$p <- (1 + sum(abs(null) >= abs(out$score) - 1e-12)) / (n_perm + 1)
  return(out)
}


# "chr:bp", with bp written out in full (never as 1e+08).
.position_key <- function(chr, bp) {
  return(sprintf("%s:%.0f", as.character(chr), as.numeric(bp)))
}


.palindromic <- function(a, b) {
  pair <- paste0(a, b)
  return(pair %in% c("AT", "TA", "CG", "GC"))
}


# An upload's GPMap summary statistics at the "chr:bp" positions: CHR, BP, EA,
# OA and Z (BETA / SE where Z is missing). The file is filtered on position as
# it is read, so only the rows needed are ever held.
.lookup_summary_stats <- function(trait_id, positions) {
  path <- .gwas_summary_stats_file(trait_id)
  con <- gzfile(path, open = "rt")
  header <- strsplit(readLines(con, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1]]
  close(con)
  if (!all(c("CHR", "BP", "EA", "OA") %in% header)) {
    stop("the summary statistics have no CHR, BP, EA and OA columns", call. = FALSE)
  }
  field <- function(lines, name) {
    pattern <- sprintf("^(?:[^\t]*\t){%d}([^\t]*).*$", match(name, header) - 1L)
    return(sub(pattern, "\\1", lines, perl = TRUE))
  }
  lines <- .read_gz_lines(path, keep = function(lines) {
    return(.position_key(field(lines, "CHR"), field(lines, "BP")) %in% positions)
  })[-1]
  fields <- strsplit(lines, "\t", fixed = TRUE)
  fields <- fields[lengths(fields) == length(header)]
  cols <- intersect(c("CHR", "BP", "EA", "OA", "Z", "BETA", "SE"), header)
  ss <- as.data.frame(
    stats::setNames(lapply(match(cols, header), function(j) {
      return(vapply(fields, function(f) return(f[[j]]), character(1)))
    }), cols),
    stringsAsFactors = FALSE
  )
  for (col in intersect(c("BP", "Z", "BETA", "SE"), names(ss))) {
    ss[[col]] <- suppressWarnings(as.numeric(ss[[col]]))
  }
  if (!"Z" %in% names(ss)) {
    ss$Z <- rep(NA_real_, nrow(ss))
  }
  if (all(c("BETA", "SE") %in% names(ss))) {
    missing_z <- !is.finite(ss$Z) & is.finite(ss$BETA) & is.finite(ss$SE) & ss$SE > 0
    ss$Z[missing_z] <- ss$BETA[missing_z] / ss$SE[missing_z]
  }
  return(ss[, c("CHR", "BP", "EA", "OA", "Z")])
}
