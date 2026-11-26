library(testthat)

guid_a <- "aaaaaaaa-0000-0000-0000-000000000001"
guid_b <- "bbbbbbbb-0000-0000-0000-000000000002"

# A decomposition with just what the lookup reads: its loci (fit$snp_info) and
# its programs' high-confidence SNPs with their sign-oriented loadings.
lookup_decomp <- function(id, loci, programs) {
  loadings <- do.call(rbind, lapply(names(programs), function(pid) {
    return(data.frame(
      program_id = pid, trait_id = id, snp_id = names(programs[[pid]]),
      loading = unname(programs[[pid]]), high_confidence = TRUE, stringsAsFactors = FALSE
    ))
  }))
  return(list(
    trait = list(id = id, name = paste("Trait", id)),
    fit = list(snp_info = loci),
    extraction = list(loadings = loadings)
  ))
}

# Anchor A has 40 loci past 100 Mb on chr 1 (so positions must not be written
# as 1e+08); the first is palindromic. A's own z alternates in sign, so its risk
# allele is sometimes EA and sometimes OA. Program ga:1 claims loci 1-6. B's
# z on A's risk allele is 4 at the program's loci and noise elsewhere, and B
# codes every other locus on the opposite allele.
lookup_fixture <- function(b_sign = 1) {
  set.seed(3)
  n <- 40
  bp <- 1e8 + seq_len(n) * 1000
  a1 <- c("A", rep("A", n - 1))
  a2 <- c("T", rep("G", n - 1))
  loci <- data.frame(
    snp_id = paste0("s", seq_len(n)), chr = "1", bp = bp,
    display_snp = paste0("1:", format(bp, scientific = FALSE), " ", a1, "/", a2),
    stringsAsFactors = FALSE
  )
  z_a <- ifelse(seq_len(n) %% 2 == 0, 6, -6)
  risk_is_ea <- z_a > 0
  z_b_risk <- c(rep(4, 6), stats::rnorm(n - 6)) * b_sign
  z_b_ea <- ifelse(risk_is_ea, z_b_risk, -z_b_risk)
  flip <- seq_len(n) %% 3 == 0
  stats_a <- data.frame(CHR = "1", BP = bp, EA = a1, OA = a2, Z = z_a, stringsAsFactors = FALSE)
  stats_b <- data.frame(
    CHR = "1", BP = bp, EA = ifelse(flip, a2, a1), OA = ifelse(flip, a1, a2),
    Z = ifelse(flip, -z_b_ea, z_b_ea), stringsAsFactors = FALSE
  )
  program <- stats::setNames(c(2, 1.5, 1, 1, 0.8, 0.5), paste0("s", 1:6))
  decomps <- list(
    lookup_decomp(guid_a, loci, list(`aaaaaaaa-0000-0000-0000-000000000001:1` = program)),
    lookup_decomp(guid_b, loci[1, ], list(`bbbbbbbb-0000-0000-0000-000000000002:1` = c(s1 = 1))),
    lookup_decomp("123", loci[1:3, ], list(`123:1` = c(s1 = 1, s2 = 1, s3 = 1)))
  )
  names(decomps) <- c(guid_a, guid_b, "123")
  sumstats <- list(stats_a, stats_b)
  names(sumstats) <- c(guid_a, guid_b)
  return(list(decomps = decomps, sumstats_fn = function(trait_id, positions) {
    return(sumstats[[trait_id]])
  }))
}


test_that("the lookup finds a planted program effect, in its direction", {
  fx <- lookup_fixture()
  res <- gpmapr:::.summary_stat_lookup(fx$decomps, n_perm = 500, seed = 1,
                                       sumstats_fn = fx$sumstats_fn, verbose = FALSE)
  row <- res[res$program_id == paste0(guid_a, ":1") & res$partner_trait_id == guid_b, ]
  # Six program SNPs, the palindromic one left out.
  expect_equal(row$n_snps, 5)
  expect_equal(row$n_members, 6)
  expect_equal(row$n_pool, 34)
  expect_gt(row$score, 5)
  expect_equal(row$p, 1 / 501)
  expect_true(is.na(row$reason))

  mirrored <- lookup_fixture(b_sign = -1)
  res_m <- gpmapr:::.summary_stat_lookup(mirrored$decomps, n_perm = 500, seed = 1,
                                         sumstats_fn = mirrored$sumstats_fn, verbose = FALSE)
  row_m <- res_m[res_m$program_id == paste0(guid_a, ":1") & res_m$partner_trait_id == guid_b, ]
  expect_equal(row_m$score, -row$score)
  expect_equal(row_m$p, row$p)
})


test_that("the lookup is BH-adjusted across tests and says why a test was not run", {
  fx <- lookup_fixture()
  res <- gpmapr:::.summary_stat_lookup(fx$decomps, n_perm = 200, seed = 1,
                                       sumstats_fn = fx$sumstats_fn, verbose = FALSE)
  expect_equal(names(res), names(gpmapr:::.empty_lookup()))
  # Every program against every other trait.
  expect_equal(nrow(res), 3 * 2)
  ok <- is.finite(res$p)
  expect_equal(res$q[ok], stats::p.adjust(res$p[ok], "BH"))
  not_upload <- res$trait_id == "123" | res$partner_trait_id == "123"
  expect_true(all(is.na(res$score[not_upload])))
  expect_true(all(res$reason[not_upload] == "no GPMap summary statistics for both traits"))
  one_snp <- res[res$program_id == paste0(guid_b, ":1") & res$partner_trait_id == guid_a, ]
  expect_match(one_snp$reason, "fewer than 3 program SNPs")

  again <- gpmapr:::.summary_stat_lookup(fx$decomps, n_perm = 200, seed = 1,
                                         sumstats_fn = fx$sumstats_fn, verbose = FALSE)
  expect_identical(again, res)
})


test_that("a failed download is a warning and leaves the lookup empty", {
  fx <- lookup_fixture()
  failing <- function(trait_id, positions) {
    if (trait_id == guid_b) stop("timeout")
    return(fx$sumstats_fn(trait_id, positions))
  }
  expect_warning(
    res <- gpmapr:::.summary_stat_lookup(fx$decomps, n_perm = 50, seed = 1, sumstats_fn = failing,
                                         verbose = FALSE),
    "could not be fetched"
  )
  expect_true(all(is.na(res$p)))
})


test_that("each pair gets the lookup in both directions", {
  lookup <- data.frame(
    program_id = c("a:1", "b:1"), trait_id = c("a", "b"), partner_trait_id = c("b", "a"),
    n_snps = c(5L, 3L), n_members = c(6L, 4L), n_pool = c(30L, 20L), score = c(2.5, -1),
    p = c(0.01, 0.4), q = c(0.02, 0.4), reason = NA_character_, stringsAsFactors = FALSE
  )
  pairs <- data.frame(
    program_id_a = c("a:1", "a:2"), program_id_b = c("b:1", "b:1"),
    trait_id_a = "a", trait_id_b = "b", stringsAsFactors = FALSE
  )
  out <- gpmapr:::.join_lookup(pairs, lookup)
  expect_equal(out$lookup_ab_score, c(2.5, NA))
  expect_equal(out$lookup_ab_n, c(5L, NA))
  expect_equal(out$lookup_ba_score, c(-1, -1))
  expect_equal(out$lookup_ba_q, c(0.4, 0.4))
  # A result from before the lookup has NA columns.
  old <- gpmapr:::.join_lookup(pairs, NULL)
  expect_true(all(is.na(old$lookup_ab_p)) && all(is.na(old$lookup_ba_p)))
})


test_that("the summary statistics are read at the requested positions only", {
  path <- tempfile(fileext = ".tsv.gz")
  # The GPMap's file is several gzip members: the header, then one per block.
  header <- tempfile(fileext = ".gz")
  body <- tempfile(fileext = ".gz")
  writeLines("SNP\tCHR\tBP\tEA\tOA\tEAF\tZ\tBETA\tSE\tP\tIMPUTED\tLBF_1", gzfile(header))
  writeLines(c(
    "1:100000000_A_G\t1\t100000000\tA\tG\t0.2\t-2.5\t-0.1\t0.04\t0.01\tFALSE\t0.1",
    "1:100000500_C_T\t1\t100000500\tC\tT\t0.3\tNA\t0.2\t0.05\t0.001\tFALSE\t0.1",
    "2:500_A_C\t2\t500\tA\tC\t0.3\t1\t0.1\t0.1\t0.3\tFALSE\t0.1"
  ), gzfile(body))
  writeBin(c(readBin(header, "raw", 1e5), readBin(body, "raw", 1e5)), path)
  local_mocked_bindings(.gwas_summary_stats_file = function(gwas_id) return(path))
  ss <- gpmapr:::.lookup_summary_stats(guid_a, c("1:100000000", "1:100000500"))
  expect_equal(names(ss), c("CHR", "BP", "EA", "OA", "Z"))
  expect_equal(nrow(ss), 2)
  expect_equal(ss$Z, c(-2.5, 4))
})


test_that("every gzip member of the summary statistics is read", {
  # The GPMap's file is one gzip member per LD block; readers that stop after
  # the first members would miss loci in later blocks.
  path <- tempfile(fileext = ".tsv.gz")
  gz_member <- function(text) {
    tmp <- tempfile(fileext = ".gz")
    con <- gzfile(tmp, "w")
    writeLines(text, con, sep = "")
    close(con)
    return(readBin(tmp, "raw", file.size(tmp)))
  }
  rows <- vapply(1:60, function(b) {
    bp <- b * 1e6 + 0:99
    return(paste0(sprintf("%d:%.0f_A_G\t%d\t%.0f\tA\tG\t%d\n", b %% 22 + 1, bp, b %% 22 + 1, bp, b), collapse = ""))
  }, character(1))
  writeBin(unlist(c(list(gz_member("SNP\tCHR\tBP\tEA\tOA\tZ\n")), lapply(rows, gz_member))), path)
  local_mocked_bindings(.gwas_summary_stats_file = function(gwas_id) return(path))
  last <- sprintf("%d:%.0f", 60 %% 22 + 1, 60e6 + 5)
  ss <- gpmapr:::.lookup_summary_stats(guid_a, c("2:1000000", last))
  expect_equal(nrow(ss), 2)
  expect_equal(ss$Z, c(1, 60))
  expect_equal(nrow(gpmapr:::get_gwas_summary_stats_api(guid_a)), 6000)
})
