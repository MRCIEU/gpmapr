library(testthat)

test_that("create_report has no method for other objects", {
  expect_error(create_report(1), "gpmap_correspondence, gpmap_decomposition")
})

test_that("create_report renders decomposition and correspondence reports", {
  skip_on_cran()
  skip_if_not_installed("rmarkdown")
  skip_if_not(rmarkdown::pandoc_available(), "pandoc is not available")
  wd <- getwd()
  before <- list.files(wd)
  out_dir <- tempfile("report-test-")
  dir.create(out_dir)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  d <- simulated_decompositions()[[1]]
  f <- create_report(d, output_file = file.path(out_dir, "decomposition.html"), open = FALSE)
  expect_true(file.exists(f))
  html <- paste(readLines(f, warn = FALSE), collapse = "\n")
  for (heading in c("Traits removed", "Programs and their confidence", "What the programs are about")) {
    expect_match(html, heading, fixed = TRUE)
  }

  x <- simulated_correspondence()
  f <- create_report(x, output_file = file.path(out_dir, "correspondence.html"), open = FALSE)
  html <- paste(readLines(f, warn = FALSE), collapse = "\n")
  for (heading in c("How many program pairs link", "Families", "Do families recover the same biology?")) {
    expect_match(html, heading, fixed = TRUE)
  }
  expect_match(html, "Links involving single-trait programs", fixed = TRUE)
  expect_false(grepl("Little shared genetic overlap", html, fixed = TRUE))

  thin <- suppressWarnings(relink(x, list(min_shared_loci = x$trait_pairs$n_hc_loci_shared + 1L)))
  f <- create_report(thin, output_file = file.path(out_dir, "low-overlap.html"), open = FALSE)
  html_thin <- paste(readLines(f, warn = FALSE), collapse = "\n")
  expect_match(html_thin, "Little shared genetic overlap", fixed = TRUE)
  expect_match(html_thin, "<div class=\"caveat\"><strong>Little shared", fixed = TRUE)
  expect_false(grepl("trait-section", html, fixed = TRUE))

  f <- create_report(x, output_file = file.path(out_dir, "with-traits.html"), open = FALSE, include_traits = TRUE)
  html <- paste(readLines(f, warn = FALSE), collapse = "\n")
  # One collapsed block per trait, titled by the trait, with plain <h4>
  # headings inside so pandoc's section divs do not cross the </details>.
  expect_equal(lengths(regmatches(html, gregexpr("<details class=\"trait-section\">", html, fixed = TRUE))), 2L)
  expect_match(html, "<strong>Simulated trait 9001</strong>", fixed = TRUE)
  expect_match(html, "<strong>Simulated trait 9002</strong>", fixed = TRUE)
  expect_match(html, "<h4>Programs and their confidence</h4>", fixed = TRUE)
  expect_equal(
    lengths(regmatches(html, gregexpr("<details", html, fixed = TRUE))),
    lengths(regmatches(html, gregexpr("</details>", html, fixed = TRUE)))
  )

  expect_identical(getwd(), wd)
  expect_setequal(list.files(wd), before)
})

test_that("create_report writes to a temporary file by default", {
  skip_on_cran()
  skip_if_not_installed("rmarkdown")
  skip_if_not(rmarkdown::pandoc_available(), "pandoc is not available")
  f <- create_report(simulated_decompositions()[[2]], open = FALSE)
  expect_true(file.exists(f))
  expect_true(startsWith(normalizePath(f), normalizePath(tempdir())))
  unlink(f)
})


test_that("the report writes each lookup as score (q, SNPs)", {
  l <- data.frame(
    lookup_ab_n = c(5L, 2L, NA), lookup_ab_score = c(2.345, NA, NA), lookup_ab_q = c(0.01234, NA, NA)
  )
  expect_equal(
    gpmapr:::.report_lookup_label(l, "ab"),
    c("2.35 (q 0.012, 5 SNPs)", "2 SNPs", "")
  )
  expect_equal(gpmapr:::.report_lookup_label(l, "ba"), c("", "", ""))
})
