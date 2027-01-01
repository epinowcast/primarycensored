# Exponentially tilted primary event windows in R, for every delay in
# exptilt_families(), then the cases specific to one delay.

families <- exptilt_families()
lnorm_family <- exptilt_pick("lognormal 1.6 0.5")[[1]]

# nolint start: object_usage_linter.
for_each_family <- function(rhos, check) {
  for (family in families) {
    for (rho in rhos) {
      if (exptilt_admissible(family, rho)) check(family, rho)
    }
  }
}
# nolint end

test_that("tilted primaries dispatch to the closed forms", {
  for (family in families) {
    obj <- exptilt_object(family, 0.2)
    expect_match(class(obj)[1], "_dexpgrowth$")
    expect_true(.pcens_tilt_available(obj, -0.2), info = family$label)
    q <- seq(0.5, 20, length.out = 12)
    expect_identical(
      pcens_cdf(obj, q, 2), .exptilt_cdf_finite(obj, q, 2, 0.2),
      info = family$label
    )
  }
})

test_that("tilt transforms match quadrature of the density", {
  ts <- c(1e-3, 0.4, 1, 3.5, 12, 40)
  for (family in families) {
    obj <- exptilt_object(family, 0.2)
    density <- function(u) do.call(family$ddist, c(list(u), family$args))
    lower_end <- if (family$positive) 0 else -60
    for (xi in c(0, -1, -0.25, 0.1, 0.25)) {
      info <- exptilt_label(family, xi = xi)
      if (!exptilt_admissible(family, -xi)) {
        expect_false(.pcens_tilt_available(obj, xi), info = info)
        next
      }
      pair <- .pcens_tilt_pair(obj, ts, xi)
      expect_identical(
        unname(pair[, 1]), c(.pcens_tilt_transform(obj, ts, xi, FALSE)),
        info = info
      )
      expected <- vapply(ts, function(t) {
        stats::integrate(
          function(u) exp(xi * u) * density(u), lower_end, t,
          rel.tol = 1e-12, abs.tol = 0, subdivisions = 2000L
        )$value
      }, numeric(1))
      # The Weibull and generalised gamma series is NaN where unreliable
      keep <- !is.na(pair[, 1])
      expect_true(any(keep), info = info)
      expect_equal(
        exp(unname(pair[keep, 1])), expected[keep],
        tolerance = 1e-8, info = info
      )
      if (xi == 0) {
        survival <- do.call(
          family$pdist,
          c(list(ts), family$args, list(lower.tail = FALSE, log.p = TRUE))
        )
        # Some survival functions underflow before their log does
        finite <- is.finite(survival)
        expect_equal(
          unname(pair[finite, 2]), survival[finite], tolerance = 1e-9
        )
      } else if (all(is.finite(pair[, 2]))) {
        # The transform over the whole support is the same at every t
        total <- exp(pair[, 1]) + exp(pair[, 2])
        expect_equal(unname(total), rep(total[[1]], 6), tolerance = 1e-9)
      }
    }
    # Below the support the lower transform is 0
    if (family$positive) {
      expect_identical(
        c(.pcens_tilt_transform(obj, c(-2, 0), -0.3, FALSE)), c(-Inf, -Inf)
      )
    }
    # A vector tilt gives the transform at each point and tilt
    if (family$dist_id == 1L) next
    expect_identical(
      c(.pcens_tilt_transform(obj, ts[2:3], c(-0.25, 0.05), FALSE)),
      c(
        .pcens_tilt_transform(obj, ts[2], -0.25, FALSE),
        .pcens_tilt_transform(obj, ts[3], 0.05, FALSE)
      ),
      info = family$label
    )
  }
})

test_that("the tilt moments are the moments of the delay about t", {
  t <- c(0.05, 0.7, 2, 6, 15)
  for (family in families) {
    moments <- .pcens_tilt_moments(exptilt_object(family, 0.1), c(t, 0))
    expect_identical(colnames(moments), c("G1", "G2", "G3"))
    density <- function(u) do.call(family$ddist, c(list(u), family$args))
    lower <- if (family$positive) 0 else -Inf
    expected <- vapply(1:3, function(k) {
      vapply(t, function(tt) {
        stats::integrate(
          function(u) (tt - u)^k * density(u), lower, tt,
          rel.tol = 1e-12, abs.tol = 0, subdivisions = 500L
        )$value
      }, numeric(1))
    }, numeric(length(t)))
    expect_equal(
      exp(unname(moments[1:5, ])), expected,
      tolerance = 1e-7, info = family$label
    )
    if (family$positive) {
      expect_identical(unname(moments[6, ]), rep(-Inf, 3))
    }
  }
})

test_that("the CDF matches a reference integral", {
  # The small tilt forms have a truncation error of up to about 3e-8
  rhos <- c(-1, -0.05, -3e-4, -1e-5, -1e-8, 1e-8, 1e-5, 3e-4, 0.05, 1)
  for (pwindow in c(0.5, 2, 7)) {
    for_each_family(rhos, function(family, rho) {
      qs <- sort(c(
        1e-6, 1e-3, 0.3 * pwindow, pwindow - 1e-3, pwindow, pwindow + 1e-3,
        2, 3, 6, 12, 25,
        if (!family$positive) c(-10, -3, -0.5)
      ))
      actual <- pcens_cdf(exptilt_object(family, rho), qs, pwindow)
      expected <- exptilt_reference(qs, pwindow, rho, exptilt_cdf(family))
      expect_lt(
        max_rel_diff(actual, expected),
        1e-7,
        label = exptilt_label(family, pwindow = pwindow, r = rho)
      )
    })
  }
})

test_that("the CDF is continuous through zero tilt and the small tilt
  limits", {
  for (family in families) {
    limit <- if (family$positive) 1e-2 else 1e-3
    for (pwindow in c(0.5, 7)) {
      q <- c(1e-3, 0.3 * pwindow, pwindow, 3, 6, 12, 25)
      uniform <- exptilt_reference(q, pwindow, 0, exptilt_cdf(family))
      for (rho in c(0, 1e-12, -1e-9, 1e-7)) {
        expect_lt(
          max_rel_diff(exptilt_closed(family, rho, q, pwindow), uniform),
          1e-6, label = exptilt_label(family, pwindow = pwindow, r = rho)
        )
      }
      for (sign in c(-1, 1)) {
        rho <- sign * limit / pwindow
        expect_lt(
          max_rel_diff(
            exptilt_closed(family, 0.999999 * rho, q, pwindow),
            exptilt_closed(family, 1.000001 * rho, q, pwindow)
          ),
          1e-7,
          label = exptilt_label(family, pwindow = pwindow, sign = sign)
        )
      }
    }
  }
})

test_that("the CDF is accurate for q near zero", {
  q <- 10^seq(-9, -3, length.out = 10)
  for_each_family(c(-0.05, 0.5, 1), function(family, rho) {
    if (!family$positive) {
      return()
    }
    expect_lt(
      max_rel_diff(
        exptilt_closed(family, rho, q, 2),
        exptilt_reference(q, 2, rho, exptilt_cdf(family))
      ),
      1e-7,
      label = exptilt_label(family, r = rho)
    )
  })
})

test_that("the CDF is a CDF, also for large tilts", {
  q <- seq(-2, 60, by = 0.25)
  for_each_family(c(-20, -0.5, 1e-8, 0.3, 1, 20, 100), function(family, rho) {
    result <- pcens_cdf(exptilt_object(family, rho), q, 3)
    info <- exptilt_label(family, r = rho)
    expect_true(all(result >= 0 & result <= 1), info = info)
    # Rounding can make the upper tail decrease by about 1e-14, and the
    # numerical method used where a series is not reliable by about 1e-6
    expect_gte(min(diff(result)), -1e-6, label = info)
  })
})

test_that("the CDF handles boundary values of q", {
  for (family in families) {
    obj <- exptilt_object(family, 0.3)
    expect_identical(pcens_cdf(obj, c(-Inf, Inf, NA), 2), c(0, 1, NA_real_))
    expect_identical(pcens_cdf(obj, numeric(0), 2), numeric(0))
    # Far out the window does not matter. The CDF is 1 there, except for the
    # heavy tailed log-logistic, where it is the delay CDF
    far <- c(1e8, 1e10)
    expected <- if (family$dist_id == 29L) exptilt_cdf(family)(far) else 1
    expect_equal(pcens_cdf(obj, far, 2), rep_len(expected, 2),
      tolerance = 1e-12
    )
    if (family$positive) {
      expect_identical(pcens_cdf(obj, c(-3, -1e-12, 0), 2), c(0, 0, 0))
    } else {
      expect_equal(pcens_cdf(obj, -50, 2), 0, tolerance = 1e-12)
    }
  }
})

test_that("the PMF matches differences of the reference CDF", {
  for_each_family(c(-0.5, 1e-8, 0.4), function(family, rho) {
    expect_equal(
      pcens_pmf(exptilt_object(family, rho), 0:11, pwindow = 3),
      diff(exptilt_reference(0:12, 3, rho, exptilt_cdf(family))),
      tolerance = 1e-7, info = exptilt_label(family, r = rho)
    )
  })
})

test_that("the numerical method is used for use_numeric = TRUE, delays
  without a tilt form and inadmissible tilts", {
  q <- c(0.5, 2, 5, 10)
  obj <- exptilt_object(families[[3]], 0.5)
  expect_identical(
    pcens_cdf(obj, q, 2, use_numeric = TRUE), pcens_cdf.default(obj, q, 2)
  )
  objs <- list(
    new_pcens(pcauchy, dexpgrowth, list(r = 0.2), location = 2, scale = 3),
    exptilt_object(families[[2]], -0.5),
    exptilt_object(families[[3]], -1.3),
    exptilt_object(families[[4]], -0.5),
    new_pcens(plnorm, dexpgrowth, list(r = 1e300), meanlog = 650, sdlog = 1),
    new_pcens(plnorm, dexpgrowth, list(r = 1), meanlog = 0, sdlog = 0),
    new_pcens(plnorm, dexpgrowth, list(r = 1), meanlog = NA, sdlog = 1),
    new_pcens(plnorm, dexpgrowth, list(r = 1), meanlog = 0, sdlog = 18.5)
  )
  for (obj in objs) {
    expect_false(.pcens_tilt_available(obj, -obj$primary_args$r))
  }
  expect_true(.pcens_tilt_available(
    new_pcens(plnorm, dexpgrowth, list(r = 1), meanlog = 0, sdlog = 18), -1
  ))
  # Exponential delays with nonpositive tilted rates now
  # have a finite-window analytical CDF.
  # The unsupported infinite-horizon transform remains
  # unavailable, but numerical CDF integration is unnecessary.
  for (obj in objs[c(1, 3, 4)]) {
    expect_identical(pcens_cdf(obj, q, 2), pcens_cdf.default(obj, q, 2))
  }
})

test_that("pprimarycensored uses the closed forms with truncation", {
  cdf <- function(x) pnorm(x, 3, 2)
  ref <- function(x) exptilt_reference(x, 2, 0.3, cdf)
  p <- function(q, ...) {
    pprimarycensored(
      q, pnorm,
      pwindow = 2, dprimary = dexpgrowth, primary_args = list(r = 0.3),
      mean = 3, sd = 2, ...
    )
  }
  q <- c(-1, 0.5, 2, 4, 7)
  expected <- (ref(q) - ref(-2)) / (ref(9) - ref(-2))
  expect_equal(p(q, L = -2, D = 9), expected, tolerance = 1e-8)
  expect_equal(p(q, D = 9), ref(q) / ref(9), tolerance = 1e-8)
})

test_that("a missing or invalid tilt or delay parameter is an error", {
  for (pdist in list(pgamma, plnorm)) {
    obj <- new_pcens(pdist, dexpgrowth, list(), shape = 2, rate = 1)
    expect_error(
      pcens_cdf(obj, 1, 2), "r parameter is required for the exponential"
    )
  }
  obj <- new_pcens(pgamma, dexpgrowth, list(r = c(0.1, 0.2)), shape = 2)
  expect_error(pcens_cdf(obj, 1, 2), "single finite")
  obj <- new_pcens(pexp, dexpgrowth, list(r = NA_real_), rate = 1)
  expect_error(pcens_cdf(obj, 1, 2), "single finite")
  obj <- new_pcens(pgamma, dexpgrowth, list(r = 0.2), rate = 1)
  expect_error(pcens_cdf(obj, 1, 2), "shape parameter is required for Gamma")
})

test_that("delay parameters default as in the stats functions", {
  q <- seq(0.3, 12, length.out = 14)
  objs <- list(
    new_pcens(pexp, dexpgrowth, list(r = 0.2)),
    new_pcens(pgamma, dexpgrowth, list(r = 0.3), shape = 2),
    new_pcens(pnorm, dexpgrowth, list(r = 0.2)),
    new_pcens(plnorm, dexpgrowth, list(r = 0.2))
  )
  for (obj in objs) {
    expect_equal(
      pcens_cdf(obj, q, 2), pcens_cdf(obj, q, 2, use_numeric = TRUE),
      tolerance = 1e-6
    )
  }
  expect_identical(
    pcens_cdf(objs[[2]], q, 2),
    pcens_cdf(
      new_pcens(pgamma, dexpgrowth, list(r = 0.3), shape = 2, rate = 1), q, 2
    )
  )
  expect_identical(
    pcens_cdf(
      new_pcens(pgamma, dexpgrowth, list(r = 0.3), shape = 2, scale = 2.5),
      q, 2
    ),
    pcens_cdf(
      new_pcens(pgamma, dexpgrowth, list(r = 0.3), shape = 2, rate = 0.4),
      q, 2
    )
  )
})

test_that("each endpoint is computed once", {
  layouts <- list(
    list(q = 1:10, pwindow = 3, lower = 0, endpoints = c(1:10, 0)),
    list(q = 1:10, pwindow = 3, lower = -Inf, endpoints = c(1:10, -2:0)),
    list(
      q = c(0.5, 2.5, 4), pwindow = 2, lower = 0,
      endpoints = c(0.5, 2.5, 4, 0, 2)
    )
  )
  for (layout in layouts) {
    pos <- .exptilt_layout(layout$q, layout$pwindow, layout$lower)
    expect_identical(pos$endpoints, as.numeric(layout$endpoints))
    expect_identical(pos$endpoints[pos$q], as.numeric(layout$q))
    expect_identical(
      pos$endpoints[pos$y], pmax(layout$q - layout$pwindow, layout$lower)
    )
  }
  obj <- exptilt_object(exptilt_pick("weibull 1.5 5")[[1]], 0.3)
  calls <- new.env()
  calls$n <- numeric(0)
  testthat::local_mocked_bindings(
    .pcens_tilt_transform = function(object, t, xi, upper) {
      if (xi == -0.3 && !upper) {
        calls$n <- c(calls$n, length(t))
      }
      .stacy_tilt_transform(object, t, xi, upper)
    }
  )
  pcens_cdf(obj, 1:10, 3)
  # The endpoints are 0, which stands for every point at or below 0, and 1:10
  expect_identical(calls$n, 11)
})

test_that("the small tilt forms are accurate to 1e-8 at their limits", {
  for (case in exptilt_limit_cases()) {
    obj <- new_pcens(pexp, dexpgrowth, list(r = case$rho), rate = case$rate)
    expected <- exptilt_reference(
      case$q, case$pwindow, case$rho, function(x) pexp(x, case$rate)
    )
    expect_lt(
      max_rel_diff(pcens_cdf(obj, case$q, case$pwindow), expected), 1e-8,
      label = toString(unlist(case))
    )
  }
})

test_that("the CDF is accurate far from the origin", {
  # The small window form cancels by about eps * |r| q^2 / w, so it applies
  # only while |r| (|q| + w) is below 0.1. Beyond that the direct form is
  # used, which does not depend on the distance from the origin. With the
  # small window form alone the gamma cases are wrong by up to 100%.
  for (m in c(1e5, 1e6, 1e7, 1e8)) {
    q <- m * seq(0.5, 2, length.out = 12)
    delays <- list(
      list(pdist = pgamma, args = list(shape = 4, rate = 4 / m), rate = 4 / m),
      list(pdist = pnorm, args = list(mean = m, sd = m / 4), rate = Inf),
      list(
        pdist = plnorm, args = list(meanlog = log(m), sdlog = 0.5), rate = Inf
      )
    )
    for (delay in delays) {
      for (rho in c(3e-5, -3e-5, 1e-6)) {
        if (!exptilt_admissible(delay, rho)) next
        expect_lt(
          max_rel_diff(
            pcens_cdf(exptilt_object(delay, rho), q, 1),
            exptilt_reference(q, 1, rho, exptilt_cdf(delay))
          ),
          1e-7,
          label = sprintf("m = %g, r = %g", m, rho)
        )
      }
      # Either side of |r| (|q| + w) = 0.1 both forms are accurate
      for (sign in c(-1, 1)) {
        reach <- 0.1 / (2 * m + 1)
        expect_lt(
          max_rel_diff(
            pcens_cdf(exptilt_object(delay, sign * 0.999 * reach), q, 1),
            pcens_cdf(exptilt_object(delay, sign * 1.001 * reach), q, 1)
          ),
          1e-6,
          label = sprintf("m = %g, sign = %g", m, sign)
        )
      }
    }
  }
  # With a window that is small next to the delay the CDF is the delay CDF
  q <- exp(30) * seq(0.3, 3, length.out = 12)
  obj <- new_pcens(plnorm, dexpgrowth, list(r = 1e-6), meanlog = 30, sdlog = 1)
  expect_lt(max_rel_diff(pcens_cdf(obj, q, 1), plnorm(q, 30, 1)), 1e-6)
})

test_that("the CDF is accurate for gamma delays with large shapes", {
  # Mean 10, so that the lower tail and the bulk are at q = 6 to 10
  q <- c(6, 8, 9.5, 10, 10.5)
  for (shape in c(500, 1000, 5000)) {
    for (pwindow in c(1, 7)) {
      for (rho in c(-1e-3, -1e-4, -1e-5, 2e-5, 1.5e-4, 1e-3, 1e-2)) {
        obj <- new_pcens(
          pgamma, dexpgrowth, list(r = rho), shape = shape, rate = shape / 10
        )
        expected <- exptilt_gamma_log_reference(
          q, pwindow, rho, shape, shape / 10
        )
        expect_lt(
          max(abs(expm1(log(pcens_cdf(obj, q, pwindow)) - expected))), 1e-6,
          label = sprintf("shape %g, pwindow %g, r %g", shape, pwindow, rho)
        )
      }
    }
  }
})

test_that("the CDF is accurate in the lower tail of a normal delay for small
  tilts", {
  grid <- exptilt_normal_tail_grid()
  actual <- vapply(seq_len(nrow(grid)), function(i) {
    obj <- new_pcens(
      pnorm, dexpgrowth, list(r = grid$rho[i]), mean = -4, sd = 0.3
    )
    log(pcens_cdf(obj, grid$d[i], grid$pwindow[i]))
  }, numeric(1))
  expect_lt(max(abs(expm1(actual - grid$expected))), 3e-7)
})

test_that("the Weibull and generalised gamma series is NaN where its terms
  cancel or do not converge", {
  obj <- exptilt_object(exptilt_pick("weibull 0.7 5")[[1]], 1)
  expect_false(anyNA(.pcens_tilt_transform(obj, c(0.4, 3), -1, FALSE)))
  expect_true(is.na(.pcens_tilt_transform(obj, 30, -1, FALSE)))
  expect_true(all(is.na(.pcens_tilt_transform(obj, c(1000, 2000), 0.5, FALSE))))
  expect_true(all(is.na(.pcens_tilt_transform(obj, 1, -0.3, TRUE))))
  # The default integration has a relative tolerance of about 1e-4
  expect_equal(
    pcens_cdf(obj, c(0.5, 30, 2000), 2),
    pcens_cdf(obj, c(0.5, 30, 2000), 2, use_numeric = TRUE),
    tolerance = 1e-4
  )
})

test_that("the Weibull and generalised gamma upper tail PMF matches a
  survival based reference", {
  x <- 0:70
  stacy <- Filter(function(f) f$dist_id %in% c(3L, 5L), families)
  for (family in stacy) {
    for (rho in c(0.3, 0.05, -0.3)) {
      for (pwindow in c(1, 3)) {
        expected <- exptilt_pmf_reference(family, x, pwindow, rho)
        actual <- pcens_pmf(exptilt_object(family, rho), x, pwindow = pwindow)
        keep <- expected > 1e-8
        expect_lt(
          max_rel_diff(actual[keep], expected[keep]), 1e-6,
          label = exptilt_label(family, pwindow = pwindow, r = rho)
        )
      }
    }
  }
})

test_that("the Prentice generalised gamma maps to the Stacy one", {
  skip_if_not_installed("flexsurv")
  mu <- 0.4
  sigma <- 0.7
  Q <- 1.3
  prentice <- new_pcens(
    flexsurv::pgengamma, dexpgrowth, list(r = 0.3),
    mu = mu, sigma = sigma, Q = Q
  )
  stacy <- new_pcens(
    flexsurv::pgengamma.orig, dexpgrowth, list(r = 0.3),
    shape = Q / sigma, scale = exp(mu) * Q^(2 * sigma / Q), k = Q^-2
  )
  q <- c(0.2, 1, 3, 8, 20)
  expect_identical(pcens_cdf(prentice, q, 2), pcens_cdf(stacy, q, 2))
  # Q <= 0 is not in the Stacy family and uses the numerical method
  for (Q in c(0, -0.5)) {
    obj <- new_pcens(
      flexsurv::pgengamma, dexpgrowth, list(r = 0.3),
      mu = mu, sigma = sigma, Q = Q
    )
    expect_false(.pcens_tilt_available(obj, -0.3))
    expect_identical(pcens_cdf(obj, q, 2), pcens_cdf.default(obj, q, 2))
  }
})

test_that("the lognormal transform matches a reference integral in both
  tails", {
  z <- c(-12, -6, -3, -1, 0, 0.5, 1, 2, 3)
  lnorm <- Filter(function(f) f$dist_id == 1L, families)
  for (family in lnorm) {
    p <- family$args
    obj <- exptilt_object(family, 0.1)
    t <- exp(p$meanlog + p$sdlog * z)
    for (xi in c(-5, -0.25, -1e-6, 1e-3, 0.5, 1)) {
      for (upper in c(FALSE, if (xi < 0) TRUE)) {
        expected <- lnorm_tilt_reference(t, p$meanlog, p$sdlog, xi, upper)
        actual <- .pcens_tilt_transform(obj, t, xi, upper)
        keep <- expected > -700
        expect_lt(
          max(abs(actual[keep] - expected[keep])), 1e-9,
          label = exptilt_label(family, xi = xi, upper = upper)
        )
      }
      if (xi > 0) {
        # The total diverges for a positive tilt
        expect_identical(.pcens_tilt_transform(obj, t, xi, TRUE), rep(Inf, 9))
      }
    }
  }
  # Below the support the upper transform is the total
  upper <- .pcens_tilt_transform(
    exptilt_object(lnorm_family, 0.2), c(-2, 0, 1e-300), -0.3, TRUE
  )
  expect_identical(upper[1], upper[2])
  expect_equal(upper[3], upper[1], tolerance = 1e-12)
  expect_equal(
    upper[1], lnorm_tilt_integral(-45, 45, 1.6, 0.5, -0.3),
    tolerance = 1e-10
  )
  # The series for a large tilt times t
  t <- c(1, 50, 400)
  expect_lt(
    max(abs(
      .pcens_tilt_transform(exptilt_object(lnorm_family, 0.1), t, 0.5, FALSE) -
        lnorm_tilt_reference(t, 1.6, 0.5, 0.5, FALSE)
    )),
    1e-9
  )
})

test_that("the lognormal series and quadrature meet at zero tilt", {
  # The sign of the tilt chooses the method, so compare across zero by the
  # first order change in the tilt
  t <- c(0.5, 3, 9, 30)
  obj <- exptilt_object(lnorm_family, 0.1)
  minus <- .pcens_tilt_transform(obj, t, -1e-7, FALSE)
  plus <- .pcens_tilt_transform(obj, t, 1e-7, FALSE)
  expect_equal(minus, plus, tolerance = 1e-5)
  expect_equal(
    0.5 * (minus + plus), plnorm(t, 1.6, 0.5, log.p = TRUE), tolerance = 1e-8
  )
  # A tiny sdlog is a point mass at exp(meanlog), with a transform step of
  # exp(xi exp(meanlog)) there
  obj <- new_pcens(
    plnorm, dexpgrowth, list(r = 0.3), meanlog = log(2), sdlog = 0.02
  )
  lower <- .pcens_tilt_transform(obj, c(1, 3), -0.3, FALSE)
  expect_equal(exp(lower[1]), 0, tolerance = 1e-12)
  expect_equal(exp(lower[2]), exp(-0.3 * 2), tolerance = 2e-3)
})

test_that("the lognormal series is used only where it fits and is faster", {
  obj <- exptilt_object(exptilt_pick("lognormal 0 1")[[1]], 0.1)
  fits <- function(t, xi, pwindow) .pcens_tilt_fits(obj, t, xi, pwindow)
  # At least 10 points, or |xi| w above 1, use the closed forms
  many <- seq(1, 100, length.out = 10)
  expect_true(all(fits(many, 0.5, 1)))
  expect_true(all(fits(c(many, 1e8), -0.5, 1)))
  expect_false(any(fits(c(1, 2), 0.5, 2)))
  expect_true(all(fits(c(1, 2), 0.5, 2.1)))
  expect_identical(fits(c(-3, 0, many), 1, 1), rep(TRUE, 12))
  # The series up to xi t of 200, or with xi w above 2, up to 20000 terms
  expect_identical(.lnorm_series_max_xt, 200)
  expect_identical(
    fits(c(1, 100, 190, 210, 500, 1e4, many[1:4]), 1, 1),
    c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, rep(TRUE, 4))
  )
  expect_identical(
    fits(c(210, 500, 1e4, 2e4, many[1:6]), 1, 2.5),
    c(TRUE, TRUE, TRUE, FALSE, rep(TRUE, 6))
  )
  expect_identical(
    fits(c(1.8e4, 1.9e4, 1e6, many[1:7]), 1, 3),
    c(TRUE, FALSE, FALSE, rep(TRUE, 7))
  )
  # Other delays have no such limits
  gamma_obj <- exptilt_object(families[[3]], 0.2)
  expect_true(.pcens_tilt_fits(gamma_obj, 1e9, 0.5, 1))
})

test_that("pcens_cdf uses the numerical method for a few lognormal
  quantiles", {
  obj <- exptilt_object(lnorm_family, 0.3)
  few <- c(0.5, 2, 4, 8)
  expect_identical(pcens_cdf(obj, few, 2), pcens_cdf.default(obj, few, 2))
  # Infinite and missing quantiles do not count towards the 10
  many <- seq(0.5, 20, length.out = 7)
  mixed <- c(many, -Inf, Inf, Inf, NA, -Inf)
  expect_identical(
    pcens_cdf(obj, mixed, 2), c(pcens_cdf.default(obj, many, 2), 0, 1, 1, NA, 0)
  )
  # A tilt times the window above 1, where the numerical method is not
  # accurate or fails, uses the transform
  q <- c(0.05, 0.5, 3)
  cases <- list(
    list(meanlog = 0, sdlog = 2.5, rho = 50),
    list(meanlog = -5, sdlog = 3.5, rho = 50),
    list(meanlog = 0, sdlog = 1, rho = 1000),
    list(meanlog = 0, sdlog = 1, rho = -50)
  )
  for (case in cases) {
    delay <- list(
      pdist = plnorm, args = list(meanlog = case$meanlog, sdlog = case$sdlog)
    )
    obj <- exptilt_object(delay, case$rho)
    actual <- expect_no_error(pcens_cdf(obj, q, 1))
    expect_identical(actual, .exptilt_cdf_finite(obj, q, 1, case$rho))
    if (case$rho > 0) {
      expected <- exptilt_reference(q, 1, case$rho, exptilt_cdf(delay))
      expect_lt(max_rel_diff(actual, expected), 1e-9)
    }
  }
})

test_that("the lognormal CDF uses the numerical method past the series
  cut-off and where the series is too long", {
  delay <- list(pdist = plnorm, args = list(meanlog = log(1000), sdlog = 0.5))
  obj <- exptilt_object(delay, -1)
  q <- c(seq(20, 190, length.out = 8), seq(250, 1000, length.out = 8))
  actual <- pcens_cdf(obj, q, 1)
  expect_identical(actual[1:8], .exptilt_cdf_finite(obj, q[1:8], 1, -1))
  expect_identical(actual[9:16], pcens_cdf.default(obj, q[9:16], 1))
  expect_lt(
    max_rel_diff(actual, exptilt_reference(q, 1, -1, exptilt_cdf(delay))),
    1e-7
  )
  # A wide window keeps the series
  delay <- list(pdist = plnorm, args = list(meanlog = log(50), sdlog = 0.3))
  q <- 50 * c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1, 1.2, 1.5, 2, 3) + 0.5
  expected <- exptilt_reference(q, 20, -30, exptilt_cdf(delay))
  expect_lt(
    max_rel_diff(pcens_cdf(exptilt_object(delay, -30), q, 20), expected), 1e-9
  )
  # Quantiles that need more than 20000 terms
  delay <- list(pdist = plnorm, args = list(meanlog = 6, sdlog = 0.5))
  obj <- exptilt_object(delay, -20)
  q <- c(seq(200, 900, length.out = 6), seq(950, 1100, length.out = 6))
  expected <- exptilt_reference(q, 1, -20, exptilt_cdf(delay))
  actual <- expect_no_error(pcens_cdf(obj, q, 1))
  expect_lt(max(abs(actual - expected)), 1e-3)
  expect_lt(max_rel_diff(actual[1:6], expected[1:6]), 1e-7)
  expect_error(
    .lnorm_tilt_series(1e6, 0, 1, 1, 1e6), "needs more than 20000 terms"
  )
  # The series is the same in blocks
  t <- seq(0.5, 300, length.out = 41)
  whole <- .lnorm_tilt_series(t, 1, 0.7, 1, 1e6)
  expect_identical(.lnorm_tilt_series(t, 1, 0.7, 1, 1000), whole)
  expect_identical(.lnorm_tilt_series(t, 1, 0.7, 1, 1), whole)
})

test_that("the lognormal transform and CDF are accurate for a large sdlog", {
  expect_identical(.lnorm_n_panels(1), 1L)
  expect_identical(.lnorm_n_panels(1.8), 1L)
  expect_identical(.lnorm_n_panels(4), 3L)
  expect_identical(.lnorm_n_panels(15), 9L)
  for (sdlog in c(4, 10, 15)) {
    obj <- new_pcens(
      plnorm, dexpgrowth, list(r = 5), meanlog = 4, sdlog = sdlog
    )
    t <- exp(4 + sdlog * c(-2, -1.5, -1, -0.5, 0, 0.5))
    for (xi in c(-5, -200)) {
      for (upper in c(FALSE, TRUE)) {
        expected <- lnorm_tilt_reference(t, 4, sdlog, xi, upper)
        actual <- .pcens_tilt_transform(obj, t, xi, upper)
        keep <- expected > -700
        expect_lt(
          max(abs(actual[keep] - expected[keep])), 1e-9,
          label = sprintf("sdlog %g, xi %g, upper %s", sdlog, xi, upper)
        )
      }
    }
  }
  for (sdlog in c(4, 6, 10, 15)) {
    for (meanlog in c(0, 4)) {
      delay <- list(
        pdist = plnorm, args = list(meanlog = meanlog, sdlog = sdlog)
      )
      d <- exp(meanlog + sdlog * seq(-2, 0.5, by = 0.25))
      d <- d[d > 1e-9]
      for (rho in c(5, 200, -2)) {
        expected <- exptilt_reference(d, 1, rho, exptilt_cdf(delay))
        keep <- expected > 1e-100
        expect_lt(
          max_rel_diff(
            pcens_cdf(exptilt_object(delay, rho), d, 1)[keep],
            expected[keep]
          ),
          1e-8,
          label = sprintf("sdlog %g, meanlog %g, r %g", sdlog, meanlog, rho)
        )
      }
    }
  }
})

test_that(
  "exponential delays admit analytical CDFs with nonpositive tilted rates",
  {
    grid <- expand.grid(
      rate = c(0.05, 0.1, 1 / 3, 2),
      multiplier = c(1, 1 + 1e-10, 1.5, 5),
      pwindow = c(0.1, 1, 7)
    )

    # Any attempt to use the numerical fallback should fail
    # this test, even if the resulting CDF would be correct.
    testthat::local_mocked_bindings(
      pcens_cdf.default = function(...) {
        stop("Unexpected numerical fallback")
      }
    )

    for (i in seq_len(nrow(grid))) {
      rate <- grid$rate[i]
      rho <- -rate * grid$multiplier[i]
      w <- grid$pwindow[i]

      q <- c(
        1e-6,
        0.1 * w,
        0.5 * w,
        w,
        2 * w,
        w + 10 / rate,
        w + 50 / rate
      )

      obj <- new_pcens(
        pexp,
        dexpgrowth,
        list(r = rho),
        rate = rate
      )

      obj$survival <- TRUE

      # Independent high-accuracy quadrature reference.
      expected_cdf <- exptilt_reference(
        q, w, rho,
        function(x) pexp(x, rate)
      )

      expected_ccdf <- exptilt_reference(
        q, w, rho,
        function(x) {
          pexp(x, rate, lower.tail = FALSE)
        }
      )

      actual <- pcens_cdf(obj, q, w)

      # Compare relative errors to retain sensitivity
      # in both the lower and upper tails.
      expect_equal(
        as.numeric(actual) / expected_cdf,
        rep(1, length(q)),
        tolerance = 1e-9
      )

      expect_equal(
        attr(actual, "ccdf") / expected_ccdf,
        rep(1, length(q)),
        tolerance = 1e-9
      )

      # Check the boundaries of the distribution.
      boundary <- pcens_cdf(
        obj, c(-Inf, 0, Inf), w
      )

      expect_equal(
        as.numeric(boundary),
        c(0, 0, 1)
      )

      expect_equal(
        attr(boundary, "ccdf"),
        c(1, 1, 0)
      )
    }
  }
)
