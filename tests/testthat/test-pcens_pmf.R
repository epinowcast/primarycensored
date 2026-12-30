test_that("pcens_pmf matches dprimarycensored", {
  obj <- new_pcens(
    pweibull, dexpgrowth, list(r = 0.3),
    shape = 1.5, scale = 2
  )
  x <- 0:9
  expected <- dprimarycensored(
    x, pweibull,
    pwindow = 2, D = 10, dprimary = dexpgrowth,
    primary_args = list(r = 0.3), shape = 1.5, scale = 2
  )
  expect_identical(pcens_pmf(obj, x, pwindow = 2, D = 10), expected)
})

test_that("pcens_pmf sums to one over [L, D)", {
  obj <- new_pcens(pgamma, dunif, list(), shape = 2, scale = 1.5)
  expect_equal(
    sum(pcens_pmf(obj, 0:14, pwindow = 1, D = 15)), 1,
    tolerance = 1e-10
  )
  expect_equal(
    sum(pcens_pmf(obj, 2:14, pwindow = 1, L = 2, D = 15)), 1,
    tolerance = 1e-10
  )
})

test_that("pcens_pmf clips the secondary window at D", {
  obj <- new_pcens(pgamma, dunif, list(), shape = 2, scale = 1.5)
  expect_message(
    pcens_pmf(obj, 9, pwindow = 1, swindow = 2, D = 10),
    "clipping the upper end"
  )
  pmf <- suppressMessages(
    pcens_pmf(obj, 9, pwindow = 1, swindow = 2, D = 10)
  )
  cdf <- pcens_cdf(obj, c(9, 10), pwindow = 1)
  expect_equal(pmf, diff(cdf) / cdf[2], tolerance = 1e-10)
})

test_that("pcens_pmf errors for x outside [L, D)", {
  obj <- new_pcens(pgamma, dunif, list(), shape = 2, scale = 1.5)
  expect_error(pcens_pmf(obj, 0:3, pwindow = 1, L = 1), "below L")
  expect_error(pcens_pmf(obj, 0:10, pwindow = 1, D = 10), "strictly less")
  expect_error(pcens_pmf(obj, 1, pwindow = 1, L = 5, D = 2), "less than D")
  expect_error(pcens_pmf(list(), 1, pwindow = 1), "pcens")
})

test_that("pcens_pmf gives zero mass at infinite x", {
  # Analytical CDF methods return NaN at Inf, so pcens_pmf() sets the CDF to
  # 0 and 1 at -Inf and Inf as pprimarycensored() does.
  obj <- new_pcens(pgamma, dunif, list(), shape = 2, scale = 1.5)
  pmf <- pcens_pmf(obj, c(-Inf, 0, Inf), pwindow = 1)
  expect_identical(pmf[c(1, 3)], c(0, 0))
  expect_identical(pmf[2], pcens_cdf(obj, 1, pwindow = 1))
})

test_that("pcens_pmf dispatches to the default method", {
  obj <- new_pcens(pgamma, dunif, list(), shape = 2, scale = 1.5)
  expect_identical(
    pcens_pmf(obj, 0:5, pwindow = 1, D = 10),
    pcens_pmf.default(obj, 0:5, pwindow = 1, D = 10)
  )
  # A method for a more specific class takes precedence over the default
  pcens_pmf.pcens_test <- function(object, x, pwindow, ...) {
    rep(-1, length(x))
  }
  class(obj) <- c("pcens_test", class(obj))
  expect_identical(pcens_pmf(obj, 0:2, pwindow = 1), c(-1, -1, -1))
})

test_that(".row_groups groups rows by their combined values", {
  expect_identical(
    .row_groups(c(2, 1, 2, 1, 2), c(1, 1, 1, 1, 3)),
    list(c(1L, 3L), c(2L, 4L), 5L)
  )
  expect_identical(.row_groups(numeric(0)), list())
})

test_that(".row_groups does not overflow for many unique combinations", {
  expect_length(.row_groups(0:49999, 1:50000), 50000)
})

test_that("pcens_pmf sums to one when almost no delay is below D", {
  # The probability of a delay below D underflows for each of these
  expect_total_one <- function(..., D = 30) {
    pmf <- dpcens(0:(D - 1), ..., D = D)
    expect_equal(sum(pmf), 1, tolerance = 1e-8)
    expect_gt(pmf[D], 0.99)
  }
  expect_total_one(plnorm, L = 0, meanlog = 4.1587, sdlog = 0.0038877)
  expect_total_one(pgamma, shape = 5000, rate = 50)
  expect_total_one(pweibull, shape = 400, scale = 300)
  expect_total_one(
    plnorm,
    dprimary = dexpgrowth, primary_args = list(r = 0.2),
    meanlog = 4.1587, sdlog = 0.0038877
  )
  expect_total_one(
    pweibull,
    dprimary = dexpgrowth, primary_args = list(r = 0.2),
    shape = 400, scale = 300
  )
})

test_that("pcens_pmf shares a tiny mass between days as the delay CDF does", {
  # Far below its scale the CDF of a Weibull delay is a power of the delay,
  # so the masses for no primary window are known.
  x <- 0:4
  pmf <- dpcens(
    x, pweibull,
    pwindow = 0, D = 5, shape = 3, scale = 1e110
  )
  expect_equal(pmf, ((x + 1)^3 - x^3) / 5^3, tolerance = 1e-10)
  # With a window of a day the CDF is the mean of that power over the day
  power <- function(q) (q^4 - pmax(q - 1, 0)^4) / 4
  pmf <- dpcens(x, pweibull, D = 5, shape = 3, scale = 1e110)
  expect_equal(pmf, (power(x + 1) - power(x)) / power(5), tolerance = 1e-8)
})

test_that(".pcens_log_cdf matches the CDF where both can be calculated", {
  q <- c(0.5, 2, 5, 12)
  growth <- list(r = 0.3)
  for (object in list(
    new_pcens(plnorm, dunif, list(), meanlog = 3, sdlog = 0.4),
    new_pcens(pgamma, dunif, list(), shape = 8, rate = 0.4),
    new_pcens(plnorm, dexpgrowth, growth, meanlog = 3, sdlog = 0.4),
    new_pcens(pweibull, dexpgrowth, growth, shape = 6, scale = 20)
  )) {
    expect_equal(
      .pcens_log_cdf(object, q, 2), log(pcens_cdf(object, q, 2)),
      tolerance = 1e-6
    )
  }
})

test_that("pcens_pmf takes parameters per row when no mass is below D", {
  meanlog <- c(1.5, 4.1587, 4.2)
  together <- dpcens(
    c(5, 29, 29), plnorm,
    D = 30, meanlog = meanlog, sdlog = 0.0038877
  )
  alone <- vapply(1:3, function(i) {
    dpcens(
      c(5, 29, 29)[i], plnorm,
      D = 30, meanlog = meanlog[i], sdlog = 0.0038877
    )
  }, numeric(1))
  expect_equal(together, alone, tolerance = 1e-12)
})

test_that("pcens_pmf is zero without a log CDF when no mass is below D", {
  delay <- function(q, mean, sd) plnorm(q, mean, sd)
  pmf <- dpcens(0:29, delay, D = 30, mean = 4.1587, sd = 0.0038877)
  expect_identical(pmf, rep(0, 30))
})
