test_that("PMF correctly selects numerical and analytical integration", {
  original <- getFromNamespace(
    "pcens_cdf.default", "primarycensored"
  )

  calls <- 0L

  testthat::local_mocked_bindings(
    pcens_cdf.default = function(...) {
      calls <<- calls + 1L
      original(...)
    },
    .package = "primarycensored"
  )

  obj <- new_pcens(
    pdist = pexp,
    dprimary = dexpgrowth,
    primary_args = list(r = -0.5),
    rate = 0.2
  )

  analytical <- pcens_pmf(
    obj, 0:20, 1,
    use_numeric = FALSE,
    use_survival = FALSE
  )

  expect_equal(calls, 0L)

  numerical <- pcens_pmf(
    obj, 0:20, 1,
    use_numeric = TRUE,
    use_survival = FALSE
  )

  expect_gt(calls, 0L)
  expect_equal(analytical, numerical, tolerance = 1e-8)
})