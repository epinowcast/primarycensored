# Log mass of [x, x + swindow) with a uniform primary over [0, pwindow),
# from the delay survival function so that it keeps its relative precision
# in the upper tail
tail_log_mass_reference <- function(pdist, x, pwindow, swindow, ...) {
  log_s <- function(t) pdist(t, ..., lower.tail = FALSE, log.p = TRUE)
  vapply(
    x,
    function(d) {
      scale <- log_s(d)
      integrand <- function(p) {
        a <- log_s(d - p)
        b <- log_s(d + swindow - p)
        exp(a - scale) * -expm1(b - a)
      }
      area <- stats::integrate(
        integrand,
        lower = 0, upper = pwindow, rel.tol = 1e-12, abs.tol = 0
      )$value
      log(area / pwindow) + scale
    },
    numeric(1)
  )
}

# Delays whose delay survival is between about 1e-260 and 1e-9
tail_delays <- function(pdist, args) {
  x <- 2^(0:12)
  log_s <- do.call(pdist, c(list(x), args, lower.tail = FALSE, log.p = TRUE))
  x[log_s < -20 & log_s > -600]
}

# Delay survival functions that keep their relative precision in the upper
# tail, where flexsurv and extraDistr take one minus the CDF
reference_pdist <- function(case) {
  # nolint start: object_name_linter.
  switch(case$name,
    gengamma = function(q, shape, scale, k, lower.tail, log.p) {
      pgamma((q / scale)^shape, k, lower.tail = lower.tail, log.p = log.p)
    },
    pareto = function(q, a, b, lower.tail, log.p) {
      a * (log(b) - log(q))
    },
    "inverse gamma" = function(q, alpha, beta, lower.tail, log.p) {
      pgamma(beta / q, alpha, log.p = log.p)
    },
    "inverse chi-square" = function(q, nu, tau = 1 / nu, lower.tail,
                                    log.p) {
      pgamma(nu * tau / (2 * q), nu / 2, log.p = log.p)
    },
    case$pdist
  )
  # nolint end
}

test_that("dprimarycensored keeps upper tail masses for a gamma delay", {
  shape <- 1.5883901752433618
  rate <- 4.3731605878353275
  # High precision values (mpmath at 400 and 1200 digits)
  expected <- c(
    9.829227e-14, 1.335228e-15, 1.798734e-17, 2.407058e-19, 3.203649e-21,
    4.244623e-23, 5.602391e-25
  )
  pmf <- dprimarycensored(
    8:14, pgamma,
    pwindow = 1, swindow = 1, D = 15, shape = shape, rate = rate
  )
  expect_equal(pmf, expected, tolerance = 1e-6)
  log_pmf <- dprimarycensored(
    8:14, pgamma,
    pwindow = 1, swindow = 1, D = 15, shape = shape, rate = rate,
    log = TRUE
  )
  expect_equal(log_pmf, log(expected), tolerance = 1e-6)
})

test_that("dprimarycensored keeps upper tail masses for a lognormal delay", {
  x <- 4:14
  log_pmf <- dprimarycensored(
    x, plnorm,
    pwindow = 1, swindow = 1, meanlog = -1, sdlog = 0.25, log = TRUE
  )
  expected <- tail_log_mass_reference(plnorm, x, 1, 1, -1, 0.25)
  expect_true(all(is.finite(log_pmf)))
  expect_equal(log_pmf, expected, tolerance = 1e-9)
})

test_that("dprimarycensored upper tail masses match the survival form for
   each uniform primary analytical solution", {
  for (case in unif_cases()) {
    # The beta delay has no mass past 1
    if (case$name == "beta") next
    for (args in case$grid) {
      x <- tail_delays(reference_pdist(case), args)
      if (length(x) == 0) next
      for (setting in list(c(1, 1), c(3, 1), c(1, 0.5))) {
        label <- sprintf(
          "%s (%s), pwindow = %g, swindow = %g", case$name,
          toString(unlist(args)), setting[1], setting[2]
        )
        log_pmf <- do.call(
          dprimarycensored,
          c(
            list(x, case$pdist, pwindow = setting[1], swindow = setting[2]),
            args,
            log = TRUE
          )
        )
        expected <- do.call(
          tail_log_mass_reference,
          c(list(reference_pdist(case), x, setting[1], setting[2]), args)
        )
        expect_true(all(is.finite(log_pmf)), info = label)
        expect_lte(
          max(abs(log_pmf - expected) / abs(expected)), 1e-9,
          label = label
        )
      }
    }
  }
})

test_that("dprimarycensored upper tail masses are right with truncation and
   per row parameters", {
  x <- 6:9
  shape <- c(2, 2, 3, 3)
  rate <- c(4, 4, 5, 5)
  log_pmf <- dprimarycensored(
    x, pgamma,
    pwindow = 1, L = 1, D = 12, shape = shape, rate = rate, log = TRUE
  )
  expected <- vapply(seq_along(x), function(i) {
    cdf <- pprimarycensored(
      c(1, 12), pgamma,
      pwindow = 1, shape = shape[i], rate = rate[i]
    )
    tail_log_mass_reference(pgamma, x[i], 1, 1, shape[i], rate[i]) -
      log(diff(cdf))
  }, numeric(1))
  expect_equal(log_pmf, expected, tolerance = 1e-9)
})

test_that("dprimarycensored matches the CDF difference in the bulk", {
  x <- 0:6
  pmf <- dprimarycensored(x, pgamma, pwindow = 1, shape = 3, rate = 1.5)
  cdf <- pprimarycensored(
    c(x, max(x) + 1), pgamma,
    pwindow = 1, shape = 3, rate = 1.5
  )
  expect_equal(pmf, diff(cdf), tolerance = 1e-12)
})

test_that("dprimarycensored keeps generalised gamma tail masses at small Q", {
  skip_if_not_installed("flexsurv")
  delays <- c(5, 20, 80)
  surv <- function(t) {
    flexsurv::pgengamma(t, 1, 0.6, 1e-3, lower.tail = FALSE)
  }
  expected <- vapply(delays, function(d) {
    integrate(
      function(p) surv(d - p) - surv(d + 1 - p), 0, 1,
      rel.tol = 1e-10, abs.tol = 0
    )$value
  }, numeric(1))
  masses <- dprimarycensored(
    delays, flexsurv::pgengamma,
    mu = 1, sigma = 0.6, Q = 1e-3
  )
  expect_equal(masses / expected, rep(1, 3), tolerance = 1e-9)
})
