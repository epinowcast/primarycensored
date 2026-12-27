# Upper tail of the PMF with a growing or declining primary

growth_pcens <- function(case, r) {
  do.call(new_pcens, c(
    list(case$pdist, dexpgrowth, list(r = r)),
    stats::setNames(as.list(case$params), case$args)
  ))
}

test_that("the PMF keeps upper tail masses for a growing or declining
  primary", {
  for (case in Filter(function(x) !is.null(x$pdist), growth_tail_cases)) {
    for (r in c(-2, -0.1, -1e-6, 1e-9, 0.1, 2)) {
      obj <- growth_pcens(case, r)
      for (pwindow in c(1, 3)) {
        d <- growth_tail_delays(case, pwindow)
        expected <- ref_growth_log_mass(
          function(t) case$log_s(t, case$params), d, pwindow, r
        )
        log_pmf <- pcens_pmf(obj, d, pwindow, log = TRUE)
        expect_lt(
          max(abs(log_pmf - expected)), 1e-7,
          label = sprintf("%s, r = %g, pwindow = %g", case$name, r, pwindow)
        )
      }
    }
  }
})

test_that("the PMF keeps upper tail masses for a steep delay", {
  # The delay survival function falls by 200 or more log units over a day
  obj <- new_pcens(pnorm, dexpgrowth, list(r = 0.1), mean = 2, sd = 0.05)
  log_s <- function(t) pnorm(t, 2, 0.05, lower.tail = FALSE, log.p = TRUE)
  p <- seq(0, 1, length.out = 2e5 + 1)
  terms <- log_s(4 - p) + 0.1 * p
  expected <- max(terms) + log(mean(exp(terms - max(terms)))) -
    log(expm1(0.1) / 0.1)
  log_pmf <- pcens_pmf(obj, 4, 1, log = TRUE)
  expect_equal(log_pmf, expected, tolerance = 1e-4)
})

test_that("upper tail masses match samples with a growing primary", {
  set.seed(101)
  n <- 4e6
  # Exponential growth times by inversion
  primary <- log1p(runif(n) * expm1(0.5)) / 0.5
  delay <- floor(rgamma(n, 3, 1.2) + primary)
  obj <- new_pcens(pgamma, dexpgrowth, list(r = 0.5), shape = 3, rate = 1.2)
  for (d in 12:13) {
    pmf <- pcens_pmf(obj, d, 1)
    observed <- mean(delay == d)
    expect_lt(abs(observed - pmf), 4 * sqrt(pmf / n))
  }
})
