library(testthat)

gzip_response <- function(lines) {
  path <- tempfile(fileext = ".gz")
  con <- gzfile(path, "w")
  writeLines(lines, con)
  close(con)
  return(structure(list(
    url = "https://gpmap.opengwas.io/api", status_code = 200L,
    headers = list(`content-type` = "application/gzip"),
    content = readBin(path, "raw", file.size(path))
  ), class = "response"))
}


test_that("get_gwas_summary_stats_api reads the file the API serves", {
  id <- "cccccccc-0000-0000-0000-000000000003"
  cached <- file.path(tempdir(), paste0("gpmapr_gwas_summary_stats_", id, ".tsv.gz"))
  unlink(cached)
  calls <- 0
  local_mocked_bindings(api_get = function(url, ...) {
    calls <<- calls + 1
    return(gzip_response(c("SNP\tCHR\tBP\tEA\tOA\tZ", "1:100_A_G\t1\t100\tA\tG\t2.5")))
  })
  ss <- gpmapr:::get_gwas_summary_stats_api(id)
  expect_equal(ss$Z, 2.5)
  expect_equal(ss$SNP, "1:100_A_G")
  # Downloaded once per session.
  gpmapr:::get_gwas_summary_stats_api(id)
  expect_equal(calls, 1)
  unlink(cached)
})


test_that("get_gwas_summary_stats_api follows a link when the API answers with one", {
  id <- "dddddddd-0000-0000-0000-000000000004"
  cached <- file.path(tempdir(), paste0("gpmapr_gwas_summary_stats_", id, ".tsv.gz"))
  unlink(cached)
  urls <- character(0)
  local_mocked_bindings(api_get = function(url, ...) {
    urls <<- c(urls, url)
    if (grepl("/summary-stats$", url)) {
      return(fake_api_response('"https://storage.example/file.tsv.gz"'))
    }
    return(gzip_response(c("SNP\tCHR\tBP\tEA\tOA\tZ", "1:100_A_G\t1\t100\tA\tG\t-1")))
  })
  ss <- gpmapr:::get_gwas_summary_stats_api(id)
  expect_equal(ss$Z, -1)
  expect_equal(urls[[2]], "https://storage.example/file.tsv.gz")
  unlink(cached)
})
