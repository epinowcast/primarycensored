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

test_that("the PMF is right for a short delay in a wide window", {
  pdists <- list(plnorm, pgamma, pweibull)
  args <- list(
    c("meanlog", "sdlog"), c("shape", "rate"), c("shape", "scale")
  )
  for (case in short_delay_cases) {
    obj <- do.call(new_pcens, c(
      list(pdists[[case$dist_id]], dexpgrowth, list(r = case$r)),
      stats::setNames(as.list(case$params), args[[case$dist_id]])
    ))
    expect_equal(
      pcens_pmf(obj, case$d, case$pwindow, log = TRUE),
      ref_short_delay_log_mass(case),
      tolerance = 1e-6, info = toString(unlist(case))
    )
  }
})

test_that("the PMF is right for truncation at L in the upper tail", {
  for (case in Filter(function(x) !is.null(x$pdist), growth_tail_cases)) {
    log_s <- function(t) case$log_s(t, case$params)
    for (r in c(-0.1, 0.1)) {
      # Masses from L on, relative to all mass from L up to D
      d <- growth_tail_delays(case, 1)
      for (L in unique(c(d[1], d[ceiling(length(d) / 2)]))) {
        x <- L:(L + 3)
        for (D in c(L + 5, Inf)) {
          all_mass <- ref_growth_log_mass(
            log_s, L:(L + if (is.finite(D)) 4 else 60), 1, r
          )
          expected <- ref_growth_log_mass(log_s, x, 1, r) - max(all_mass) -
            log(sum(exp(all_mass - max(all_mass))))
          expect_equal(
            pcens_pmf(growth_pcens(case, r), x, 1, L = L, D = D, log = TRUE),
            expected,
            tolerance = 1e-6,
            info = sprintf("%s, r = %g, L = %g, D = %g", case$name, r, L, D)
          )
        }
      }
    }
  }
})

test_that("the PMF is right for a lognormal too wide for the closed form", {
  log_s <- function(t) plnorm(t, 1, 27, lower.tail = FALSE, log.p = TRUE)
  for (r in c(-0.1, 0.1)) {
    obj <- new_pcens(
      plnorm, dexpgrowth, list(r = r),
      meanlog = 1, sdlog = 27
    )
    expect_equal(
      pcens_pmf(obj, c(5, 50), 1, log = TRUE),
      ref_growth_log_mass(log_s, c(5, 50), 1, r),
      tolerance = 1e-10
    )
  }
})

test_that("the PMF is 0 where the log survival function is -Inf", {
  obj <- new_pcens(
    pweibull, dexpgrowth, list(r = 0.1),
    shape = 5, scale = 1e-100
  )
  expect_identical(pcens_pmf(obj, 3:4, 1), c(0, 0))
  expect_identical(pcens_pmf(obj, 3:4, 1, log = TRUE), c(-Inf, -Inf))
})

test_that("the PMF is 0 where no mass is left between L and D", {
  # As in Stan. The survival function at L underflows.
  for (dprimary in list(dunif, dexpgrowth)) {
    primary_args <- if (identical(dprimary, dunif)) list() else list(r = 0.1)
    obj <- new_pcens(pgamma, dprimary, primary_args, shape = 3, rate = 5)
    for (D in c(210, Inf)) {
      expect_identical(pcens_pmf(obj, 200:201, 1, L = 200, D = D), c(0, 0))
      expect_identical(
        pcens_pmf(obj, 200:201, 1, L = 200, D = D, log = TRUE), c(-Inf, -Inf)
      )
    }
  }
})

test_that("the PMF is right where the window needs the most panels", {
  # An exponential delay has an exact mass
  r <- -2
  rate <- 0.1
  pwindow <- 1200
  d <- pwindow + 200
  expected <- -rate * d + log(-expm1(-rate)) + log(r / (r + rate)) +
    log(-expm1((r + rate) * pwindow)) - log(-expm1(r * pwindow))
  obj <- new_pcens(pexp, dexpgrowth, list(r = r), rate = rate)
  expect_lt(abs(pcens_pmf(obj, d, pwindow, log = TRUE) - expected), 1e-4)
})
