test_that("pprimarycensored returns 0 for non-positive quantiles", {
  pwindow <- 1
  D <- 10
  cdf <- ppcens(c(-1, 0), plnorm, pwindow, D = D, meanlog = 1, sdlog = 1)
  expect_identical(cdf, c(0, 0))
})

test_that("pprimarycensored approaches 1 for large quantiles", {
  pwindow <- 1
  D <- Inf
  cdf <- ppcens(1000, plnorm, pwindow, D = D, meanlog = 1, sdlog = 1)
  expect_equal(cdf, 1, tolerance = 1e-6)
})

test_that("pprimarycensored is monotonically increasing", {
  pwindow <- 1
  D <- 10
  q <- seq(0, D, by = 0.5)
  cdf <- ppcens(q, plnorm, pwindow, D = D, meanlog = 1, sdlog = 1)
  expect_true(all(diff(cdf) >= 0))
})

test_that("pprimarycensored handles finite D correctly", {
  pwindow <- 1
  D <- 10
  cdf <- ppcens(D, plnorm, pwindow, D = D, meanlog = 1, sdlog = 1)
  expect_equal(cdf, 1, tolerance = 1e-6)
})

test_that("pprimarycensored handles custom primary distributions", {
  pwindow <- 5
  D <- 20
  cdf_uniform <- ppcens(
    c(1, 5, 10),
    plnorm,
    pwindow,
    D = D,
    meanlog = 1,
    sdlog = 1
  )
  cdf_expgrowth <- ppcens(
    c(1, 5, 10),
    plnorm,
    pwindow,
    D = D,
    dprimary = dexpgrowth,
    primary_args = list(r = 0.2),
    meanlog = 1,
    sdlog = 1
  )
  expect_false(all(cdf_uniform == cdf_expgrowth))
})

test_that("pprimarycensored is consistent with dprimarycensored", {
  pwindow <- 1
  D <- 10
  q <- 0:9
  cdf <- ppcens(q + 1, plnorm, pwindow, D = D, meanlog = 1, sdlog = 1)
  pmf <- dpcens(q, plnorm, pwindow, D = D, meanlog = 1, sdlog = 1)
  cdf_from_pmf <- cumsum(pmf)
  expect_equal(cdf, cdf_from_pmf, tolerance = 1e-6)
})


test_that("pprimarycensored returns 0 for quantiles <= L", {
  pwindow <- 1
  D <- 10
  L <- 2
  cdf <- ppcens(
    c(0, 1, 2), plnorm, pwindow,
    D = D, L = L, meanlog = 1, sdlog = 1
  )
  expect_identical(cdf, c(0, 0, 0))
})
test_that("pprimarycensored returns 1 for quantiles >= D with L > 0", {
  pwindow <- 1
  D <- 10
  L <- 2
  cdf <- ppcens(
    c(10, 15), plnorm, pwindow,
    D = D, L = L, meanlog = 1, sdlog = 1
  )
  expect_identical(cdf, c(1, 1))
})

test_that("pprimarycensored is monotonically increasing with L > 0", {
  pwindow <- 1
  D <- 10
  L <- 2
  q <- seq(L, D, by = 0.5)
  cdf <- ppcens(q, plnorm, pwindow, D = D, L = L, meanlog = 1, sdlog = 1)
  expect_true(all(diff(cdf) >= 0))
})

test_that("pprimarycensored errors when L >= D", {
  expect_error(
    ppcens(5, plnorm, pwindow = 1, D = 10, L = 10, meanlog = 1, sdlog = 1),
    "L must be less than D"
  )
  expect_error(
    ppcens(5, plnorm, pwindow = 1, D = 10, L = 15, meanlog = 1, sdlog = 1),
    "L must be less than D"
  )
})

test_that("pprimarycensored default matches L = 0 for positive support", {
  pwindow <- 1
  D <- 10
  q <- seq(0, D, by = 0.5)
  cdf_default <- ppcens(q, plnorm, pwindow, D = D, meanlog = 1, sdlog = 1)
  cdf_explicit <- ppcens(
    q, plnorm, pwindow,
    D = D, L = 0, meanlog = 1, sdlog = 1
  )
  expect_equal(cdf_default, cdf_explicit, tolerance = 1e-12)
})

test_that("pprimarycensored with L > 0 shifts distribution correctly", {
  pwindow <- 1
  D <- 10
  L <- 2

  # CDF at L should be 0
  cdf_at_L <- ppcens(
    L, plnorm, pwindow,
    D = D, L = L, meanlog = 1, sdlog = 1
  )
  expect_identical(cdf_at_L, 0)

  # CDF at D should be 1
  cdf_at_D <- ppcens(
    D, plnorm, pwindow,
    D = D, L = L, meanlog = 1, sdlog = 1
  )
  expect_identical(cdf_at_D, 1)

  # CDF between L and D should be between 0 and 1
  mid_cdf <- ppcens(6, plnorm, pwindow, D = D, L = L, meanlog = 1, sdlog = 1)
  expect_gt(mid_cdf, 0)
  expect_lt(mid_cdf, 1)
})

test_that("pprimarycensored works with L > 0 and D = Inf", {
  pwindow <- 1
  L <- 2

  # CDF at L should be 0
  cdf_at_L <- ppcens(L, plnorm, pwindow, D = Inf, L = L, meanlog = 1, sdlog = 1)
  expect_identical(cdf_at_L, 0)

  # CDF above L should be positive
  cdf_above_L <- ppcens(
    5, plnorm, pwindow,
    D = Inf, L = L, meanlog = 1, sdlog = 1
  )
  expect_gt(cdf_above_L, 0)
  expect_lt(cdf_above_L, 1)

  # CDF should approach 1 for large values
  cdf_large <- ppcens(
    50, plnorm, pwindow,
    D = Inf, L = L, meanlog = 1, sdlog = 1
  )
  expect_gt(cdf_large, 0.99)
})

test_that("pprimarycensored is a proper CDF for signed-support delays", {
  pwindow <- 1
  L <- -0.5
  D <- 1.5
  q <- seq(L, D, by = 0.25)
  cdf <- ppcens(q, pnorm, pwindow, L = L, D = D, mean = 0, sd = 1)
  expect_equal(cdf[1], 0, tolerance = 1e-6)
  expect_equal(cdf[length(cdf)], 1, tolerance = 1e-6)
  expect_true(all(diff(cdf) >= 0))
  expect_true(all(cdf >= 0 & cdf <= 1))

  raw_conv <- function(qq) {
    stats::integrate(
      function(p) stats::pnorm(qq - p, 0, 1), 0, pwindow
    )$value / pwindow
  }
  raw <- vapply(q, raw_conv, numeric(1))
  expected <- (raw - raw_conv(L)) / (raw_conv(D) - raw_conv(L))
  expect_equal(cdf, expected, tolerance = 1e-6)
})

test_that("pprimarycensored with L = 0 truncates signed-support delays", {
  cdf_at_0 <- ppcens(
    0, pnorm,
    pwindow = 1, L = 0, D = Inf, mean = 0, sd = 1
  )
  expect_equal(cdf_at_0, 0, tolerance = 1e-6)
})

test_that("pprimarycensored with L = -Inf is the raw censored convolution", {
  q <- seq(-5, 5, by = 0.5)
  cdf <- ppcens(
    q, pnorm,
    pwindow = 1, L = -Inf, D = Inf, mean = 0, sd = 1
  )
  expect_true(all(diff(cdf) >= 0))
  expect_true(all(cdf >= 0 & cdf <= 1))
  tails <- ppcens(
    c(-50, 50), pnorm,
    pwindow = 1, L = -Inf, D = Inf, mean = 0, sd = 1
  )
  expect_equal(tails[1], 0, tolerance = 1e-6)
  expect_equal(tails[2], 1, tolerance = 1e-6)
})

test_that("pprimarycensored rejects L = Inf, NA, and NaN", {
  expect_error(
    ppcens(0, pnorm, pwindow = 1, L = Inf, D = 10, mean = 0, sd = 1),
    "L must be finite or -Inf"
  )
  expect_error(
    ppcens(0, pnorm, pwindow = 1, L = NA_real_, D = 10, mean = 0, sd = 1),
    "non-NA numeric"
  )
  expect_error(
    ppcens(0, pnorm, pwindow = 1, L = NaN, D = 10, mean = 0, sd = 1),
    "non-NA numeric"
  )
})

test_that("pprimarycensored accepts pdist as a string lookup", {
  res_string <- pprimarycensored(
    c(0.5, 1, 2),
    pdist = "lnorm", meanlog = 0, sdlog = 1
  )
  res_fn <- pprimarycensored(
    c(0.5, 1, 2),
    pdist = plnorm, meanlog = 0, sdlog = 1
  )
  expect_identical(res_string, res_fn)
})

test_that("pprimarycensored accepts pprimary as function or string", {
  q <- c(0.5, 1, 2)
  base <- pprimarycensored(
    q, plnorm,
    dprimary = dexpgrowth,
    primary_args = list(r = 0.2),
    meanlog = 0, sdlog = 1
  )
  by_fn <- pprimarycensored(
    q, plnorm,
    dprimary = dexpgrowth, pprimary = pexpgrowth,
    primary_args = list(r = 0.2),
    meanlog = 0, sdlog = 1
  )
  by_str <- pprimarycensored(
    q, plnorm,
    dprimary = dexpgrowth, pprimary = "expgrowth",
    primary_args = list(r = 0.2),
    meanlog = 0, sdlog = 1
  )
  expect_equal(by_fn, base, tolerance = 1e-12)
  expect_equal(by_str, base, tolerance = 1e-12)
})

test_that("pprimarycensored rejects mismatched dprimary and pprimary", {
  expect_error(
    pprimarycensored(
      1, plnorm,
      dprimary = dunif, pprimary = pexpgrowth,
      primary_args = list(r = 0.2),
      meanlog = 0, sdlog = 1
    ),
    "different distributions"
  )
})

test_that("pprimarycensored returns 1 at q = Inf with an analytical CDF", {
  # The analytical gamma method returns NaN at Inf, which should not be used
  # as the normalising constant when D = Inf.
  expect_identical(
    pprimarycensored(c(1, Inf), pgamma, shape = 2, scale = 3),
    c(pprimarycensored(1, pgamma, shape = 2, scale = 3), 1)
  )
})

test_that("pprimarycensored with vector settings matches per-row calls", {
  set.seed(6)
  n <- 200
  q <- sample(0:30, n, replace = TRUE) / 2
  pwindow <- sample(c(0, 1, 2), n, replace = TRUE)
  L <- sample(c(-Inf, 0, 1.5), n, replace = TRUE)
  D <- sample(c(Inf, 10, 12.5), n, replace = TRUE)
  cdf <- function(q, ...) {
    pprimarycensored(q, plnorm, ..., meanlog = 1, sdlog = 0.5)
  }
  reference <- vapply(seq_len(n), function(i) {
    cdf(q[i], pwindow[i], L[i], D[i])
  }, numeric(1))
  expect_equal(cdf(q, pwindow, L, D), reference, tolerance = 1e-10)
  expect_identical(cdf(numeric(0), pwindow = 1), numeric(0))
})

test_that("pprimarycensored settings have length 1 or length(q)", {
  cdf <- function(q, ...) {
    pprimarycensored(q, plnorm, ..., meanlog = 1, sdlog = 0.5)
  }
  q <- c(1, 2, 3, 4)
  expect_identical(
    cdf(q, pwindow = 2, L = 0, D = 10),
    cdf(q, pwindow = rep(2, 4), L = rep(0, 4), D = 10)
  )
  expect_error(cdf(q, pwindow = c(1, 2)), "pwindow must have length 1 or")
  expect_error(
    cdf(q, L = c(0, 0, 0)), "L must have length 1 or length(q) (4)",
    fixed = TRUE
  )
  expect_error(cdf(2, D = c(10, Inf)), "D must have length 1 or length")
})

test_that("pprimarycensored with per-row parameters matches per-row calls", {
  set.seed(439)
  n <- 80
  q <- sample(0:20, n, replace = TRUE) / 2
  pwindow <- sample(c(1, 2), n, replace = TRUE)
  D <- sample(c(Inf, 12), n, replace = TRUE)
  meanlog <- sample(c(1, 1.5, 2), n, replace = TRUE)
  r <- sample(c(-0.2, 0.3), n, replace = TRUE)
  cdf <- function(q, pwindow, D, meanlog, r) {
    pprimarycensored(
      q, plnorm, pwindow = pwindow, D = D, dprimary = dexpgrowth,
      primary_args = list(r = r), meanlog = meanlog, sdlog = 0.5
    )
  }
  reference <- vapply(seq_len(n), function(i) {
    cdf(q[i], pwindow[i], D[i], meanlog[i], r[i])
  }, numeric(1))
  expect_equal(cdf(q, pwindow, D, meanlog, r), reference, tolerance = 1e-10)
  expect_equal(cdf(q, 1, Inf, meanlog, 0.3), vapply(seq_len(n), function(i) {
    cdf(q[i], 1, Inf, meanlog[i], 0.3)
  }, numeric(1)), tolerance = 1e-10)
  expect_equal(
    pprimarycensored(
      c(5, 5, 5), plnorm, pwindow = c(1, 1, 1), meanlog = c(1, 1.5, 2),
      sdlog = 0.5
    ),
    pprimarycensored(
      c(5, 5, 5), plnorm, pwindow = 1, meanlog = c(1, 1.5, 2), sdlog = 0.5
    )
  )
  expect_error(
    pprimarycensored(1:4, plnorm, meanlog = c(1, 2), sdlog = 0.5),
    "meanlog must have length 1 or length(q) (4)", fixed = TRUE
  )
})
