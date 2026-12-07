skip_on_cran()

# Stan solutions for an exponentially tilted primary (primary_id 2 with
# primary_params = r), for every delay in exptilt_families(). The R methods
# are checked against reference integrals in test-pcens-exptilt.R, so the
# Stan functions are checked against them, then the cases specific to one
# delay.

# nolint start: object_usage_linter.
families <- exptilt_families()
lnorm_params <- c(1.6, 0.5)

stan_lower <- function(family) if (family$positive) 0 else -Inf

exptilt_lcdf <- function(d, family, pwindow, rho) {
  vapply(
    d, primarycensored_exptilt_lcdf, numeric(1),
    family$dist_id, family$params, pwindow, rho
  )
}

per_delay_lcdf <- function(d, family, pwindow, rho) {
  vapply(
    d, primarycensored_lcdf, numeric(1),
    family$dist_id, family$params, pwindow, stan_lower(family), Inf, 2L, rho
  )
}

# The ODE path is used where the log CDF is exactly that of the ODE
uses_ode <- function(d, family, pwindow, rho) {
  ode <- vapply(
    d, primarycensored_numeric_cdf, numeric(1),
    family$dist_id, family$params, pwindow, 2L, rho
  )
  exptilt_lcdf(d, family, pwindow, rho) == log(ode)
}
# nolint end

for_each_family <- function(rhos, check) {
  for (family in families) {
    for (rho in rhos) {
      if (exptilt_admissible(family, rho)) check(family, rho)
    }
  }
}

test_that("the checks follow the delay, the primary and the tilt", {
  for (family in families) {
    for (xi in c(-50, -0.29, 0, 0.29, 50)) {
      expect_identical(
        check_for_tilt_transform(family$dist_id, xi, family$params),
        as.integer(exptilt_admissible(family, -xi)),
        info = exptilt_label(family, xi = xi)
      )
    }
  }
  for (dist_id in c(1L, 2L, 3L, 4L, 5L, 18L)) {
    expect_identical(check_for_exptilt(dist_id, 2L), 1L)
    expect_identical(check_for_exptilt(dist_id, 1L), 0L)
    expect_identical(check_for_analytical_vectorized(dist_id, 2L, 3), 1L)
    expect_identical(check_for_analytical_vectorized(dist_id, 2L, 1.5), 0L)
  }
  for (dist_id in c(9L, 12L, 26L, 27L)) {
    expect_identical(check_for_exptilt(dist_id, 2L), 0L)
    expect_identical(check_for_tilt_transform(dist_id, 0, c(1, 1)), 0L)
  }
  expect_identical(check_for_analytical(4L, 2L), 0L)
  expect_identical(check_for_uniform_terms(2L, 2L), 0L)
  # The lognormal mode must not overflow
  expect_identical(check_for_tilt_transform(1L, -1e300, c(650, 1)), 0L)
  expect_identical(check_for_tilt_transform(1L, -1, c(1.6, 0)), 0L)
  checks <- list(
    list(2L, c(2, 0.4), 2L, 0.5, 1L),
    list(2L, c(2, 0.4), 2L, -0.4, 0L),
    list(4L, 0.3, 2L, -0.25, 1L),
    list(4L, 0.3, 2L, -0.5, 0L),
    list(18L, c(3, 2), 2L, -10, 1L),
    list(5L, c(1.3, 4, 2.5), 2L, 7, 1L),
    list(1L, c(650, 1), 2L, 1e300, 0L),
    list(2L, c(2, 0.4), 1L, numeric(0), 1L),
    list(9L, c(2, 1), 2L, 0.3, 0L),
    list(26L, c(0, 1, 2, 0.5, 0.5), 2L, 0.3, 1L)
  )
  for (check in checks) {
    expect_identical(
      do.call(check_for_analytical_params, c(check[1:4], 2)), check[[5]]
    )
  }
  # The lognormal series is used up to xi t of 60, beyond that where xi w is
  # above 2, and up to 20000 terms
  at <- function(t, pwindow, xi = 1, params = lnorm_params, dist_id = 1L) {
    vapply(
      t, function(x) {
        check_for_tilt_transform_at(dist_id, xi, params, x, pwindow)
      },
      integer(1)
    )
  }
  expect_identical(at(c(-5, 0, 1, 59, 61, 1e3), 1), c(1L, 1L, 1L, 1L, 0L, 0L))
  expect_identical(at(c(61, 1.8e4, 1.9e4), 3), c(1L, 1L, 0L))
  expect_identical(c(at(61, 2), at(61, 2.01)), c(0L, 1L))
  expect_identical(at(1e9, 1, -1), 1L)
  expect_identical(at(1e9, 1, 1, c(3, 2), 18L), 1L)
  expect_identical(at(1, 1, -1e300, c(650, 1)), 0L)
  expect_identical(at(1, 1, 0.6, 0.3, 4L), 0L)
})

test_that("Stan tilt transforms and moments match the R versions", {
  ts <- c(-1, 0, 1e-3, 0.4, 1, 3.5, 12, 40)
  for (family in families) {
    obj <- exptilt_object(family, 0.1)
    for (xi in c(0, -1, -0.25, -0.05, 0.1, 0.25)) {
      if (!exptilt_admissible(family, -xi)) next
      info <- exptilt_label(family, xi = xi)
      stan <- t(vapply(
        ts, log_tilt_transform_pair, numeric(3),
        family$dist_id, xi, family$params
      ))
      lower <- .pcens_tilt_transform(obj, ts, xi, FALSE)
      upper <- c(.pcens_tilt_transform(obj, ts, xi, TRUE))
      expect_identical(is.nan(stan[, 1]), is.na(c(lower)), info = info)
      keep <- !is.nan(stan[, 1])
      expect_equal(
        stan[keep, 1], c(lower)[keep], tolerance = 1e-9, info = info
      )
      expect_identical(is.nan(stan[, 2]), is.nan(upper), info = info)
      finite <- is.finite(upper)
      expect_identical(stan[!finite, 2], upper[!finite], info = info)
      expect_equal(
        stan[finite, 2], upper[finite], tolerance = 1e-9, info = info
      )
      if (!is.null(attr(lower, "log_loss"))) {
        expect_equal(
          stan[keep, 3], attr(lower, "log_loss")[keep],
          tolerance = 1e-9, info = info
        )
      }
    }
    expect_equal(
      t(vapply(
        ts, primarycensored_tilt_moments, numeric(3),
        family$dist_id, family$params
      )),
      unname(.pcens_tilt_moments(obj, ts)),
      tolerance = 1e-9, info = family$label
    )
  }
  # Deep in both gamma tails, and far above the mean
  ts <- c(10^seq(-8, 4, by = 0.5), 30, 60, 120)
  for (shape in c(0.05, 0.3, 1, 7, 100, 1000, 2.5)) {
    rate <- if (shape == 2.5) 0.4 else 1.7
    obj <- new_pcens(
      pgamma, dexpgrowth, list(r = 0.1), shape = shape, rate = rate
    )
    for (xi in c(0, -0.3, -0.5, 0.39)) {
      for (upper in c(FALSE, TRUE)) {
        actual <- vapply(
          ts, function(t) {
            log_tilt_transform_pair(t, 2L, xi, c(shape, rate))[upper + 1]
          },
          numeric(1)
        )
        expect_equal(
          actual, .pcens_tilt_transform(obj, ts, xi, upper),
          tolerance = 1e-8,
          info = sprintf("shape %g, xi %g, upper %s", shape, xi, upper)
        )
      }
    }
  }
  # Below the support the lower transform is 0 and the upper the total
  for (xi in c(-0.3, 0, 0.3)) {
    for (t in c(-3, -1e-9, 0)) {
      pair <- log_tilt_transform_pair(t, 1L, xi, lnorm_params)
      expect_identical(pair[1], -Inf)
      expect_identical(
        pair[2], log_tilt_transform_pair(-5, 1L, xi, lnorm_params)[2]
      )
    }
  }
  expect_equal(
    log_tilt_transform_pair(0, 1L, -0.3, lnorm_params)[2],
    lnorm_tilt_integral(-45, 45, 1.6, 0.5, -0.3),
    tolerance = 1e-10
  )
  expect_error(
    log_tilt_transform_pair(1, 9L, 0, c(1, 1)), "Invalid distribution"
  )
  expect_error(
    primarycensored_tilt_moments(1, 9L, c(1, 1)), "Invalid distribution"
  )
})

test_that("the shared lognormal setup gives the same transforms", {
  t <- c(-1, 0, 0.05, 0.8, 2, 7, 40)
  for (xi in c(-3, -0.2, 0, 0.3)) {
    context <- log_tilt_transform_context(1L, xi, lnorm_params)
    for (point in t) {
      expect_identical(
        log_tilt_transform_pair_shared(point, 1L, xi, lnorm_params, context),
        log_tilt_transform_pair(point, 1L, xi, lnorm_params)
      )
    }
    # The mode, the limits and the log total for xi < 0
    if (xi < 0) {
      expect_lt(context[2], context[1])
      expect_lt(context[1], context[3])
      expect_equal(
        context[4], lnorm_tilt_integral(-45, 45, 1.6, 0.5, xi),
        tolerance = 1e-10
      )
    } else {
      expect_identical(context, rep(0, 4))
    }
  }
  # Delays without a setup, and a tilt that overflows, have an empty one
  expect_identical(log_tilt_transform_context(2L, -0.2, c(2, 1)), rep(0, 4))
  expect_identical(
    log_tilt_transform_context(1L, -1e300, c(650, 1)), rep(0, 4)
  )
})

test_that("primarycensored_exptilt_lcdf matches the R closed forms", {
  rhos <- c(
    -1, -0.2, -0.05, -1e-4, -1e-6, -1e-8, 1e-8, 1e-6, 1e-4, 0.05, 0.3, 1
  )
  for (pwindow in c(0.5, 2, 7)) {
    d <- sort(c(
      1e-6, 1e-3, 0.3 * pwindow, pwindow - 1e-3, pwindow, pwindow + 1e-3,
      2, 3, 6, 12, 25
    ))
    for_each_family(rhos, function(family, rho) {
      ds <- c(d, if (!family$positive) c(-10, -3, -0.5))
      info <- exptilt_label(family, pwindow = pwindow, r = rho)
      actual <- exp(exptilt_lcdf(ds, family, pwindow, rho))
      expected <- exptilt_closed(family, rho, ds, pwindow)
      ode <- uses_ode(ds, family, pwindow, rho)
      expect_equal(
        actual[!ode], expected[!ode], tolerance = 1e-9, info = info
      )
      # Where the series is not reliable, both use numerical integration
      expect_lt(max(abs(actual - expected)[ode], 0), 1e-4, label = info)
    })
  }
})

test_that("the small tilt forms are accurate to 1e-8 at their limits", {
  for (case in exptilt_limit_cases()) {
    label <- toString(unlist(case))
    form <- vapply(
      case$q, primarycensored_exptilt_form, integer(1), 4L, case$rho,
      case$pwindow
    )
    expected_form <- if (abs(case$rho) * case$pwindow < 1e-2) {
      1L
    } else if (abs(case$rho) * case$q[1] < 5e-3) {
      2L
    } else {
      0L
    }
    expect_identical(form, rep(expected_form, length(case$q)), info = label)
    actual <- exp(vapply(
      case$q, primarycensored_exptilt_lcdf, numeric(1), 4L, case$rate,
      case$pwindow, case$rho
    ))
    expected <- exptilt_reference(
      case$q, case$pwindow, case$rho, function(x) pexp(x, case$rate)
    )
    expect_lt(max_rel_diff(actual, expected), 1e-8, label = label)
  }
})

test_that("the tilted CDF is accurate in the lower tail of a normal delay
  and for gamma delays with large shapes", {
  grid <- exptilt_normal_tail_grid()
  actual <- vapply(seq_len(nrow(grid)), function(i) {
    primarycensored_lcdf(
      grid$d[i], 18L, c(-4, 0.3), grid$pwindow[i], -Inf, Inf, 2L, grid$rho[i]
    )
  }, numeric(1))
  expect_lt(max(abs(expm1(actual - grid$expected))), 3e-7)
  q <- c(6, 8, 9.5, 10, 10.5)
  for (shape in c(500, 1000, 5000)) {
    for (pwindow in c(1, 7)) {
      for (rho in c(-1e-3, -1e-5, 2e-5, 1.5e-4, 1e-3, 1e-2)) {
        expected <- exptilt_gamma_log_reference(
          q, pwindow, rho, shape, shape / 10
        )
        actual <- vapply(
          q, primarycensored_lcdf, numeric(1),
          2L, c(shape, shape / 10), pwindow, 0, Inf, 2L, rho
        )
        expect_lt(
          max(abs(expm1(actual - expected))), 1e-6,
          label = sprintf("shape %g, pwindow %g, r %g", shape, pwindow, rho)
        )
      }
    }
  }
})

test_that("the tilted CDF is accurate far from the origin", {
  # The small window form applies only while |r| (|d| + w) is below 0.1, as
  # in R
  for (m in c(1e5, 1e6, 1e7, 1e8)) {
    d <- m * c(0.5, 1, 2)
    delays <- list(
      list(
        dist_id = 2L, params = c(4, 4 / m), rate = 4 / m, pdist = pgamma,
        args = list(shape = 4, rate = 4 / m)
      ),
      list(
        dist_id = 18L, params = c(m, m / 4), rate = Inf, pdist = pnorm,
        args = list(mean = m, sd = m / 4)
      ),
      list(
        dist_id = 1L, params = c(log(m), 0.5), rate = Inf, pdist = plnorm,
        args = list(meanlog = log(m), sdlog = 0.5)
      )
    )
    for (delay in delays) {
      for (rho in c(3e-5, -3e-5, 1e-6)) {
        if (!exptilt_admissible(delay, rho)) next
        expect_lt(
          max_rel_diff(
            exp(exptilt_lcdf(d, delay, 1, rho)),
            exptilt_reference(d, 1, rho, exptilt_cdf(delay))
          ),
          1e-7,
          label = sprintf("dist %d, m %g, r %g", delay$dist_id, m, rho)
        )
      }
      reach <- 0.1 / (2 * m + 1)
      for (sign in c(-1, 1)) {
        expect_lt(
          max_rel_diff(
            exp(exptilt_lcdf(d, delay, 1, sign * 0.999 * reach)),
            exp(exptilt_lcdf(d, delay, 1, sign * 1.001 * reach))
          ),
          1e-6,
          label = sprintf("dist %d, m %g, sign %g", delay$dist_id, m, sign)
        )
      }
    }
  }
})

test_that("the lognormal tilted CDF is accurate for a large sdlog", {
  for (sdlog in c(4, 6, 10, 15)) {
    for (meanlog in c(0, 4)) {
      delay <- list(
        dist_id = 1L, params = c(meanlog, sdlog), pdist = plnorm,
        args = list(meanlog = meanlog, sdlog = sdlog)
      )
      d <- exp(meanlog + sdlog * seq(-2, 0.5, by = 0.25))
      d <- d[d > 1e-9]
      # The series for a negative tilt needs xi d of at most about 2e4
      for (rho in c(5, 200, -0.005)) {
        expected <- exptilt_reference(d, 1, rho, exptilt_cdf(delay))
        keep <- expected > 1e-100
        expect_lt(
          max_rel_diff(
            exp(exptilt_lcdf(d, delay, 1, rho))[keep], expected[keep]
          ),
          1e-8,
          label = sprintf("sdlog %g, meanlog %g, r %g", sdlog, meanlog, rho)
        )
      }
    }
  }
})

test_that("primarycensored_lcdf and primarycensored_cdf use the solution and
  agree with the ODE path", {
  d <- c(0.2, 1, 2.5, 6, 15)
  for (pwindow in c(1, 3)) {
    for_each_family(c(-1, -1e-8, 0.5), function(family, rho) {
      info <- exptilt_label(family, pwindow = pwindow, r = rho)
      direct <- exptilt_lcdf(d, family, pwindow, rho)
      expect_identical(
        per_delay_lcdf(d, family, pwindow, rho), direct, info = info
      )
      plain <- vapply(
        d, primarycensored_cdf, numeric(1), family$dist_id, family$params,
        pwindow, stan_lower(family), Inf, 2L, rho
      )
      expect_equal(plain, exp(direct), tolerance = 1e-14, info = info)
      # ODE tolerances are 1e-6, and about 1e-4 for a shape below 1
      ode <- vapply(
        d, primarycensored_numeric_cdf, numeric(1),
        family$dist_id, family$params, pwindow, 2L, rho
      )
      expect_lt(max(abs(plain - ode)), 1e-4, label = info)
    })
  }
})

test_that("the ODE path is used where the solution does not apply", {
  d <- c(0.5, 2, 5, 10)
  ode <- function(dist_id, params, pwindow, rho, x = d) {
    vapply(
      x, primarycensored_numeric_cdf, numeric(1), dist_id, params, pwindow,
      2L, rho
    )
  }
  lcdf <- function(dist_id, params, pwindow, rho, x = d) {
    vapply(
      x, primarycensored_lcdf, numeric(1), dist_id, params, pwindow, 0, Inf,
      2L, rho
    )
  }
  # Inadmissible tilts and a lognormal tilt that overflows
  cases <- list(
    list(4L, 0.3, -0.5), list(4L, 0.3, -0.3), list(2L, c(2.5, 0.4), -0.5),
    list(2L, c(2.5, 0.4), -0.4), list(1L, c(650, 1), 1e300)
  )
  for (case in cases) {
    expected <- ode(case[[1]], case[[2]], 2, case[[3]])
    expect_equal(
      vapply(
        d, primarycensored_cdf, numeric(1), case[[1]], case[[2]], 2, 0, Inf,
        2L, case[[3]]
      ),
      expected,
      tolerance = 1e-12
    )
    expect_equal(
      lcdf(case[[1]], case[[2]], 2, case[[3]]), log(expected),
      tolerance = 1e-12
    )
    expect_equal(
      vapply(
        d, primarycensored_analytical_lcdf, numeric(1), case[[1]], case[[2]],
        2, 0, Inf, 2L, case[[3]]
      ),
      log(expected),
      tolerance = 1e-12
    )
  }
  # The Weibull series where its terms cancel or do not converge
  lower <- function(t, xi) log_tilt_transform_pair(t, 3L, xi, c(0.7, 5))[1]
  expect_true(is.nan(lower(30, -1)))
  expect_true(is.nan(lower(1000, 0.5)))
  expect_false(is.nan(lower(3, -1)))
  weibull <- exptilt_pick("weibull 0.7 5")[[1]]
  expect_true(uses_ode(30, weibull, 2, 1))
  for (family in exptilt_pick("weibull 1.5 5", "gengamma 1.3 4 2.5")) {
    for (rho in c(-0.5, -0.2, 0.05, 0.2)) {
      expect_false(
        any(uses_ode(c(0.3, 1, 2.5, 6, 12), family, 3, rho)),
        info = exptilt_label(family, r = rho)
      )
    }
  }
  # The lognormal past the series cut-off, unless the window is wide, and
  # where the series needs more than 20000 terms
  params <- c(log(300), 0.5)
  x <- c(30, 59, 61, 100, 300)
  actual <- lcdf(1L, params, 1, -1, x)
  expect_identical(
    actual[1:2],
    vapply(x[1:2], primarycensored_exptilt_lcdf, numeric(1), 1L, params, 1, -1)
  )
  expect_identical(actual[3:5], log(ode(1L, params, 1, -1, x[3:5])))
  expected <- exptilt_reference(x, 1, -1, function(u) plnorm(u, log(300), 0.5))
  expect_lt(max(abs(exp(actual) - expected)), 1e-6)
  expect_identical(
    lcdf(1L, params, 3, -1, x),
    vapply(x, primarycensored_exptilt_lcdf, numeric(1), 1L, params, 3, -1)
  )
  x <- c(200, 900, 950, 1100, 1e6)
  actual <- lcdf(1L, c(6, 0.5), 1, -20, x)
  expect_identical(actual[3:5], log(ode(1L, c(6, 0.5), 1, -20, x[3:5])))
  expected <- exptilt_reference(x[1:4], 1, -20, function(u) plnorm(u, 6, 0.5))
  expect_lt(max(abs(exp(actual[1:4]) - expected)), 1e-4)
  # The vectorised log CDF does the same past the cut-off
  expect_identical(
    primarycensored_lcdf_vectorized(990L, 1000L, 1L, c(6, 0.5), 1, 2L, -20)[
      990:1000
    ],
    lcdf(1L, c(6, 0.5), 1, -20, 990:1000)
  )
})

test_that("the numerical path returns 0 for non-positive delays without a
  lower truncation", {
  for (case in list(list(3L, c(1.5, 2), 0.2), list(4L, 1, -2))) {
    for (d in c(0, -1)) {
      expect_identical(
        primarycensored_cdf(
          d, case[[1]], case[[2]], 1, -Inf, Inf, 2L, case[[3]]
        ),
        0
      )
    }
  }
})

test_that("truncation is normalised", {
  for (family in exptilt_pick("normal 3 2", "weibull 1.5 5", "lognormal 0 1")) {
    ref <- function(x) exptilt_reference(x, 2, 0.3, exptilt_cdf(family))
    bounds <- list(c(0.5, 9), c(0.5, Inf), c(1, 7))
    if (!family$positive) bounds <- c(bounds, list(c(-2, 9), c(-Inf, 9)))
    for (b in bounds) {
      x <- c(1.5, 3, 5)
      lower <- if (is.finite(b[1])) ref(b[1]) else 0
      upper <- if (is.finite(b[2])) ref(b[2]) else 1
      expected <- (ref(x) - lower) / (upper - lower)
      info <- exptilt_label(family, L = b[1], D = b[2])
      actual <- vapply(
        x, primarycensored_cdf, numeric(1),
        family$dist_id, family$params, 2, b[1], b[2], 2L, 0.3
      )
      expect_equal(actual, expected, tolerance = 1e-7, info = info)
      actual <- vapply(
        x, primarycensored_lcdf, numeric(1),
        family$dist_id, family$params, 2, b[1], b[2], 2L, 0.3
      )
      expect_equal(exp(actual), expected, tolerance = 1e-7, info = info)
    }
  }
})

test_that("a zero width primary window gives the delay CDF and PMF", {
  d <- c(0.2, 1, 2.5, 6, 15)
  for_each_family(c(-0.2, 0, 1e-9, 0.3), function(family, rho) {
    info <- exptilt_label(family, r = rho)
    expected <- exptilt_cdf(family)(d)
    expect_equal(
      exp(exptilt_lcdf(d, family, 0, rho)), expected,
      tolerance = 1e-12, info = info
    )
    expect_equal(
      exp(per_delay_lcdf(d, family, 0, rho)), expected,
      tolerance = 1e-12, info = info
    )
    expect_equal(
      vapply(
        d, primarycensored_cdf, numeric(1), family$dist_id, family$params, 0,
        stan_lower(family), Inf, 2L, rho
      ),
      expected,
      tolerance = 1e-12, info = info
    )
  })
  for (family in families[c(2, 4, 8)]) {
    pmf <- exp(primarycensored_sone_lpmf_vectorized(
      10, 0, Inf, family$dist_id, family$params, 0, 2L, 0.3
    ))
    expect_equal(
      pmf, diff(exptilt_cdf(family)(0:11)), tolerance = 1e-10,
      info = family$label
    )
  }
})

test_that("the vectorised log CDF matches the per delay log CDF", {
  # Covers the small window, small delay and direct forms
  rhos <- c(-0.3, -2e-4, -2e-5, -1e-9, 0, 1e-9, 2e-5, 2e-4, 0.4)
  for (pwindow in c(1, 2, 7)) {
    for_each_family(rhos, function(family, rho) {
      for (start in c(1L, 5L)) {
        info <- exptilt_label(
          family, pwindow = pwindow, r = rho, start = start
        )
        vectorised <- primarycensored_analytical_lcdf_vectorized(
          start, 31L, family$dist_id, family$params, pwindow, 2L, rho
        )
        expect_length(vectorised, 31)
        per_delay <- exptilt_lcdf(start:31, family, pwindow, rho)
        # ODE values are shifted to the closed form value before them
        ode <- uses_ode(start:31, family, pwindow, rho)
        expect_identical(
          vectorised[start:31][!ode], per_delay[!ode], info = info
        )
        expect_equal(
          exp(vectorised[start:31]), exp(per_delay), tolerance = 1e-6,
          info = info
        )
      }
    })
  }
  # The small delay and direct forms in one call
  for (family in families[c(2, 4, 5, 11)]) {
    expect_identical(
      primarycensored_analytical_lcdf_vectorized(
        1L, 25L, family$dist_id, family$params, 10, 2L, 2e-3
      )[1:25],
      per_delay_lcdf(1:25, family, 10, 2e-3)
    )
  }
  # Ranges that cross |r| (d + w) = 0.1 mix the small window and direct forms
  far_lnorm <- list(dist_id = 1L, params = c(log(1e4), 0.5), positive = TRUE)
  for (family in c(families[c(4, 6)], list(far_lnorm))) {
    for (rho in c(5e-5, -5e-5)) {
      for (range in list(c(1L, 40L), c(1990L, 2010L), c(19980L, 20000L))) {
        expect_identical(
          primarycensored_analytical_lcdf_vectorized(
            range[1], range[2], family$dist_id, family$params, 1, 2L, rho
          )[range[1]:range[2]],
          per_delay_lcdf(range[1]:range[2], family, 1, rho),
          info = sprintf("dist %d, range %s", family$dist_id, toString(range))
        )
      }
    }
  }
  # primarycensored_lcdf_vectorized() uses it for integer windows only
  for (family in families) {
    expect_identical(
      primarycensored_lcdf_vectorized(
        1L, 20L, family$dist_id, family$params, 3, 2L, 0.25
      ),
      primarycensored_analytical_lcdf_vectorized(
        1L, 20L, family$dist_id, family$params, 3, 2L, 0.25
      )
    )
    expect_identical(
      primarycensored_lcdf_vectorized(
        1L, 10L, family$dist_id, family$params, 1.5, 2L, 0.2
      ),
      per_delay_lcdf(1:10, family, 1.5, 0.2)
    )
  }
  expect_identical(
    primarycensored_lcdf_vectorized(1L, 10L, 4L, 0.3, 3, 2L, -0.5),
    per_delay_lcdf(1:10, families[[2]], 3, -0.5)
  )
})

test_that("the vectorised log PMF matches the per delay log PMF with
  truncation", {
  settings <- list(
    list(max_delay = 10, L = 0, D = 11),
    list(max_delay = 10, L = 0, D = Inf),
    list(max_delay = 20, L = 2, D = 21),
    list(max_delay = 20, L = 2, D = 30),
    list(max_delay = 20, L = -Inf, D = Inf)
  )
  for (pwindow in c(1, 3)) {
    for_each_family(c(-0.2, 1e-9, 0.3), function(family, rho) {
      for (s in settings) {
        info <- exptilt_label(family, pwindow = pwindow, r = rho, L = s$L)
        vectorised <- primarycensored_sone_lpmf_vectorized(
          s$max_delay, s$L, s$D, family$dist_id, family$params, pwindow, 2L,
          rho
        )
        per_delay <- vapply(0:s$max_delay, function(d) {
          primarycensored_lpmf(
            d, family$dist_id, family$params, pwindow, d + 1, s$L, s$D, 2L,
            rho
          )
        }, numeric(1))
        expect_equal(vectorised, per_delay, tolerance = 1e-10, info = info)
      }
      # The lognormal log PMF shares its setup and is the difference of the
      # log CDFs
      if (family$dist_id != 1L) {
        return()
      }
      for (d in c(0, 3, 12)) {
        upper <- per_delay_lcdf(d + 1, family, pwindow, rho)
        lower <- per_delay_lcdf(d, family, pwindow, rho)
        expect_equal(
          primarycensored_lpmf(
            d, family$dist_id, family$params, pwindow, d + 1,
            stan_lower(family), Inf, 2L, rho
          ),
          upper + log1p(-exp(lower - upper)),
          tolerance = 1e-12, info = exptilt_label(family, d = d, r = rho)
        )
      }
    })
  }
  # The pair of log CDFs shares the lognormal setup
  for (pwindow in c(0, 1, 7)) {
    for (rho in c(-0.4, 1e-6, 2e-3, 0.2, 1.5)) {
      for (d in c(0, 0.5, 4, 30)) {
        expect_identical(
          primarycensored_exptilt_lcdf_pair(
            d, d + 1, 1L, lnorm_params, pwindow, rho
          ),
          c(
            primarycensored_exptilt_lcdf(d, 1L, lnorm_params, pwindow, rho),
            primarycensored_exptilt_lcdf(d + 1, 1L, lnorm_params, pwindow, rho)
          )
        )
      }
    }
  }
  # The intervals start at 0 and miss the mass of negative delays
  pmf <- primarycensored_sone_pmf_vectorized(
    60, -Inf, Inf, 18L, c(3, 2), 2, 2L, 0.2
  )
  expected <- diff(exptilt_reference(
    c(0, 61), 2, 0.2, function(x) pnorm(x, 3, 2)
  ))
  expect_equal(sum(pmf), expected, tolerance = 1e-9)
})

test_that("the vectorised PMF matches a survival based reference in the
  upper tail and across the switch to the ODE", {
  x <- 0:40
  stacy <- Filter(function(f) f$dist_id %in% c(3L, 5L), families)
  for (family in stacy) {
    for (pwindow in c(1, 3)) {
      for (rho in c(0.3, 0.05, -0.3)) {
        expected <- exptilt_pmf_reference(family, x, pwindow, rho)
        actual <- exp(primarycensored_sone_lpmf_vectorized(
          max(x), 0, Inf, family$dist_id, family$params, pwindow, 2L, rho
        ))
        info <- exptilt_label(family, pwindow = pwindow, r = rho)
        # The ODE is used where the terms of the direct form are large
        keep <- expected > 1e-6
        expect_lt(
          max_rel_diff(actual[keep], expected[keep]), 1e-4, label = info
        )
        if (family$label %in% c("weibull 3 2", "gengamma 3 1 0.2")) {
          keep <- expected > 1e-8
          expect_lt(
            max_rel_diff(actual[keep], expected[keep]), 1e-6, label = info
          )
        }
      }
    }
  }
  # Across the switch to the ODE
  for (family in exptilt_pick(
    "weibull 0.7 5", "gengamma 1.3 4 2.5", "gengamma 0.8 3 0.6"
  )) {
    ode <- uses_ode(1:41, family, 3, 0.3)
    expect_true(any(ode), info = family$label)
    expect_false(all(ode), info = family$label)
    expected <- exptilt_pmf_reference(family, x, 3, 0.3)
    actual <- exp(primarycensored_sone_lpmf_vectorized(
      max(x), 0, Inf, family$dist_id, family$params, 3, 2L, 0.3
    ))
    keep <- expected > 1e-4
    expect_lt(
      max_rel_diff(actual[keep], expected[keep]), 1e-5, label = family$label
    )
  }
})

# A model whose target is the log CDF (which = 0), the summed vectorised log
# PMF (1) or the log PMF (2), for `stan_gradient_at()` from
# helper-stan-gradient.R. The first delay parameter is on the identity scale
# and the others on the log scale.
exptilt_gradient_model <- function() {
  testthat::skip_if_not_installed("cmdstanr")
  testthat::skip_if(is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)))
  functions <- pcd_load_stan_functions(
    wrap_in_block = TRUE, write_to_file = FALSE, cpp = FALSE
  )
  path <- file.path(tempdir(), "pcdexptiltgradient.stan")
  writeLines(paste0(functions, "\n", paste(
    "data {",
    "  int dist_id;",
    "  int n_params;",
    "  int which;",
    "  real d;",
    "  real pwindow;",
    "  real L;",
    "}",
    "parameters {",
    "  real p1;",
    "  real<lower=0> p2;",
    "  real<lower=0> p3;",
    "  real rho;",
    "}",
    "model {",
    "  array[3] real all_params = {p1, p2, p3};",
    "  array[n_params] real params = all_params[1:n_params];",
    "  if (which == 1) {",
    "    target += sum(primarycensored_sone_lpmf_vectorized(",
    "      to_int(d), L, positive_infinity(), dist_id, params, pwindow, 2,",
    "      {rho}));",
    "  } else if (which == 2) {",
    "    target += primarycensored_lpmf(to_int(d) | dist_id, params, pwindow,",
    "      d + 1, L, positive_infinity(), 2, {rho});",
    "  } else {",
    "    target += primarycensored_lcdf(",
    "      d | dist_id, params, pwindow, L, positive_infinity(), 2, {rho});",
    "  }",
    "}",
    sep = "\n"
  )), path)
  suppressMessages(suppressWarnings(cmdstanr::cmdstan_model(path)))
}

# nolint start: object_usage_linter.
exptilt_gradient_at <- function(model, family, d, pwindow, rho, which = 0L) {
  p <- c(family$params, 1, 1)
  stan_gradient_at(
    model,
    data = list(
      dist_id = family$dist_id, n_params = length(family$params),
      which = which, d = d, pwindow = pwindow, L = stan_lower(family)
    ),
    init = list(p1 = p[1], p2 = p[2], p3 = p[3], rho = rho)
  )
}
# nolint end

# Expects the gradient to match CmdStan's finite differences, relative to
# each component with a floor for tiny ones
expect_fd_gradient <- function(res, label, scale = 1) {
  expect_false(res$gradient_not_finite, info = label)
  expect_false(res$rejected, info = label)
  expect_true(all(is.finite(res$gradient)), info = label)
  allowed <- 1e-4 * scale * pmax(abs(res$finite_diff), 1e-2)
  expect_true(
    all(abs(res$gradient - res$finite_diff) <= allowed),
    info = paste0(
      label, ": gradient ", toString(signif(res$gradient, 5)),
      ", finite difference ", toString(signif(res$finite_diff, 5))
    )
  )
}

test_that("tilted log CDFs and PMFs have gradients matching finite
  differences", {
  model <- exptilt_gradient_model()
  # The direct, small window and small delay forms, both tails and both signs
  # of the tilt. Finite differences amplify the small tilt error for tiny PMF
  # values, and the small delay form has a gradient in r with a relative
  # error of about 1e-4, which the scale allows for.
  points <- list(
    list(d = 0.3, pwindow = 2, rho = 0.4),
    list(d = 1, pwindow = 1, rho = -0.2),
    list(d = 2.5, pwindow = 2, rho = 0.4),
    list(d = 6, pwindow = 3, rho = -0.15),
    list(d = 20, pwindow = 3, rho = 0.5),
    list(d = 2.5, pwindow = 2, rho = 1e-6),
    list(d = 2.5, pwindow = 2, rho = -1e-6),
    list(d = 12, pwindow = 7, rho = 1e-5),
    list(d = 1e-4, pwindow = 2, rho = 0.4),
    list(d = 1e-4, pwindow = 2, rho = -0.4),
    list(d = 12, pwindow = 1, rho = -2e-4),
    # The derivative in the log scale is about -1, which the Jacobian
    # cancels, so the finite difference error shows in full. The gradient
    # matches quadrature of the PMFs to 1e-7.
    list(d = 12, pwindow = 3, rho = 0.4, which = 1L, scale = 20),
    list(d = 12, pwindow = 3, rho = -0.15, which = 1L),
    list(d = 6, pwindow = 2, rho = 1e-6, which = 1L),
    list(d = 6, pwindow = 10, rho = 1.5e-5, which = 1L, scale = 5),
    list(d = 6, pwindow = 3, rho = -0.15, which = 2L),
    list(d = 6, pwindow = 2, rho = 1e-6, which = 2L),
    list(d = 0, pwindow = 2, rho = 1e-3, which = 2L)
  )
  picked <- c(
    exptilt_pick(
      "exponential 0.3", "gamma 2.5 0.4", "gamma 20 4", "normal 3 2",
      "weibull 1.5 5", "weibull 0.7 5", "lognormal 1.6 0.5", "lognormal 0 1",
      "gengamma 1.3 4 2.5"
    ),
    # The series terms meet integer shapes k + n / shape at n = 3, 6, ...
    list(exptilt_family(
      "gengamma 1.5 4 1", list(), list(shape = 1.5, scale = 4, k = 1), 5L
    )),
    # A large sdlog
    list(exptilt_family(
      "lognormal 2 6", list(), list(meanlog = 2, sdlog = 6), 1L
    ))
  )
  for (family in picked) {
    for (point in points) {
      which <- if (is.null(point$which)) 0L else point$which
      if (!exptilt_admissible(family, point$rho)) next
      if (which > 0L && !family$positive) next
      res <- exptilt_gradient_at(
        model, family, point$d, point$pwindow, point$rho, which
      )
      # The series of the Weibull and generalised gamma adds noise of about
      # 1e-6 to the finite differences
      scale <- if (is.null(point$scale)) 1 else point$scale
      if (family$dist_id %in% c(3L, 5L)) scale <- max(scale, 5)
      expect_fd_gradient(
        res,
        exptilt_label(
          family, d = point$d, pwindow = point$pwindow, r = point$rho,
          which = which
        ),
        scale
      )
    }
  }
})

test_that("gamma log CDFs and PMFs have gradients matching finite
  differences for large shapes and far in the upper tail", {
  model <- exptilt_gradient_model()
  # Large gamma shapes, where Stan's own shape gradients are NaN
  for (shape in c(200, 250, 1000)) {
    family <- list(
      label = paste("gamma", shape), dist_id = 2L,
      params = c(shape, shape / 10), positive = TRUE
    )
    points <- list(
      list(d = 14, pwindow = 1, rho = 0.2),
      list(d = 20, pwindow = 3, rho = -0.1),
      list(d = 30, pwindow = 2, rho = 0.2),
      list(d = 20, pwindow = 1, rho = 0.2, which = 1L, scale = 3),
      list(d = 14, pwindow = 2, rho = -0.1, which = 1L)
    )
    for (point in points[if (shape == 1000) 1:3 else 1:5]) {
      which <- if (is.null(point$which)) 0L else point$which
      res <- exptilt_gradient_at(
        model, family, point$d, point$pwindow, point$rho, which
      )
      expect_fd_gradient(
        res, exptilt_label(family, d = point$d, which = which),
        if (is.null(point$scale)) 1 else point$scale
      )
    }
  }
  # The gamma upper tail far above the mean
  for (family in families[c(3, 4)]) {
    for (d in c(40, 80, 200)) {
      res <- exptilt_gradient_at(model, family, d, 2, 0.3)
      expect_false(res$gradient_not_finite)
      expect_true(all(is.finite(res$gradient)))
    }
  }
})

# Five point differences of the log reference in the first delay parameter,
# the log of the second and the tilt, for a gamma or normal delay
exptilt_log_gradient <- function(dist_id, params, d, pwindow, rho,
                                 vectorised) {
  log_reference <- function(params, rho) {
    if (vectorised) {
      cdf <- function(x) pgamma(x, params[1], params[2])
      return(sum(log(diff(exptilt_reference(0:(d + 1), pwindow, rho, cdf)))))
    }
    if (dist_id == 2L) {
      exptilt_gamma_log_reference(d, pwindow, rho, params[1], params[2])
    } else {
      exptilt_normal_log_reference(d, pwindow, rho, params[1], params[2])
    }
  }
  theta <- c(params, rho)
  steps <- c(1e-5 * pmax(abs(params), 1), 1e-3 / pwindow)
  grad <- vapply(1:3, function(i) {
    at <- function(k) {
      shifted <- theta
      shifted[i] <- theta[i] + k * steps[i]
      log_reference(shifted[1:2], shifted[3])
    }
    (-at(2) + 8 * at(1) - 8 * at(-1) + at(-2)) / (12 * steps[i])
  }, numeric(1))
  grad[2] <- grad[2] * theta[2] + 1
  grad
}

test_that("gamma and normal gradients match differences of the reference
  integral", {
  model <- exptilt_gradient_model()
  point <- function(dist_id, params, d, pwindow, rho, vectorised = FALSE,
                    tol = rep(1e-5, 3), floor = 1e-2) {
    list(
      family = list(
        dist_id = dist_id, params = params, positive = dist_id == 2L
      ),
      d = d, pwindow = pwindow, rho = rho, vectorised = vectorised, tol = tol,
      floor = floor
    )
  }
  tilts <- expand.grid(
    pwindow = c(1, 7), scaled = c(1.1e-5, 1e-4, 1e-3, 3e-3),
    z = c(-6, -12), sign = c(-1, 1)
  )
  points <- c(
    # Gamma lower tail of the vectorised PMF
    Map(
      function(params, pwindow) point(2L, params, 12, pwindow, 0.3, TRUE),
      list(c(20, 4), c(20, 4), c(100, 10), c(100, 10)), c(1, 3, 1, 3)
    ),
    # Large shapes in the small tilt and direct forms. Shapes of 1000 are
    # left out, as Stan's gamma_lcdf() shape gradient fails there (#381).
    Map(
      function(d, pwindow, rho) {
        point(2L, c(200, 20), d, pwindow, rho, tol = rep(3e-5, 3))
      },
      c(10, 11, 9), c(2, 1, 3), c(-1e-5, 1e-5, -1e-3)
    ),
    # The tilt gradient near the small window and small delay limits
    Map(
      function(params, d, pwindow, rho) {
        point(2L, params, d, pwindow, rho, tol = c(Inf, Inf, 3e-5))
      },
      list(c(100, 10), c(100, 10), c(2.5, 0.4), c(2.5, 0.4), c(20, 4),
           c(2.5, 0.4)),
      c(3.744, 12, 6, 6, 5, 0.0009), c(3, 3, 10, 2, 1, 2),
      c(1e-5, 1e-5, 9.9e-6, -4.9e-5, 9e-5, 0.04)
    ),
    # The small window form in the vectorised PMF
    lapply(c(-3e-5, 3e-5, -1e-3, 4e-3), function(rho) {
      point(2L, c(3, 1), 12, 2, rho, TRUE, c(1e-4, 1e-4, 1e-5))
    }),
    # The shape gradient at large shapes in both tails, down to 1e-7
    Map(
      function(shape, d, rho) {
        point(
          2L, c(shape, shape / 3), d, 1, rho, tol = c(1e-5, Inf, Inf),
          floor = 1e-9
        )
      },
      rep(c(80, 150, 250), each = 3),
      c(4.6, 4.9, 1.2, 4.6, 4.9, 1.2, 4.7, 4.9, 1.8),
      c(0.3, -0.3, 0.3, 0.3, -0.3, -0.3, 0.3, -0.3, 0.3)
    ),
    # Normal delays far below the mean, across the small window limit
    lapply(c(1, 3, 1e-3), function(pwindow) {
      point(18L, c(8, 3), -96.5, pwindow, -3)
    }),
    Map(
      function(pwindow, scaled, z, sign) {
        point(18L, c(0, 1), z, pwindow, sign * scaled / pwindow)
      },
      tilts$pwindow, tilts$scaled, tilts$z, tilts$sign
    ),
    Map(
      function(rho, pwindow, z) {
        point(18L, c(-4, 0.3), -4 + 0.3 * z, pwindow, rho)
      },
      c(2e-5, -1e-4, 3e-4), c(7, 7, 1), c(-30, -12, -12)
    )
  )
  for (p in points) {
    family <- p$family
    expected <- exptilt_log_gradient(
      family$dist_id, family$params, p$d, p$pwindow, p$rho, p$vectorised
    )
    res <- exptilt_gradient_at(
      model, family, p$d, p$pwindow, p$rho, as.integer(p$vectorised)
    )
    label <- sprintf(
      "dist %d, params %s, d %g, pwindow %g, r %g", family$dist_id,
      toString(family$params), p$d, p$pwindow, p$rho
    )
    gradient <- res$gradient[c(1, 2, 4)]
    expect_false(res$gradient_not_finite, info = label)
    expect_true(
      all(abs(gradient - expected) <= p$tol * pmax(abs(expected), p$floor)),
      info = paste0(
        label, ": gradient ", toString(signif(gradient, 6)),
        ", reference ", toString(signif(expected, 6))
      )
    )
  }
})

test_that("the summed Weibull and generalised gamma log PMF has the
  gradient of the reference PMF", {
  # The upper tail PMF is a difference of CDFs close to 1, so finite
  # differences of the Stan density are noisy
  model <- exptilt_gradient_model()
  reference_gradient <- function(family, pwindow, rho) {
    n <- length(family$params)
    theta <- c(log(family$params), rho)
    total <- function(theta) {
      delay <- family
      delay$args <- as.list(stats::setNames(
        exp(theta[seq_len(n)]), names(family$args)
      ))
      sum(log(exptilt_pmf_reference(delay, 0:40, pwindow, theta[n + 1])))
    }
    grad <- vapply(seq_along(theta), function(i) {
      shift <- replace(numeric(length(theta)), i, 1e-5)
      (total(theta + shift) - total(theta - shift)) / 2e-5
    }, numeric(1))
    # The first parameter is on the identity scale in the model
    grad[1] <- grad[1] / family$params[1]
    grad
  }
  points <- list(
    list("weibull 1.5 5", 1, 0.3), list("weibull 1.5 5", 1, -0.15),
    list("gengamma 1.3 4 2.5", 1, 0.2), list("gengamma 1.3 4 2.5", 3, 0.3)
  )
  for (p in points) {
    family <- exptilt_pick(p[[1]])[[1]]
    n <- length(family$params)
    res <- exptilt_gradient_at(model, family, 40, p[[2]], p[[3]], 1L)
    # The Jacobian of the log transform adds 1 to the other delay parameters
    actual <- res$gradient[c(seq_len(n), 4)] - c(0, rep(1, n - 1), 0)
    expect_false(res$rejected)
    expect_equal(
      actual, reference_gradient(family, p[[2]], p[[3]]),
      tolerance = 1e-3, info = exptilt_label(family, pwindow = p[[2]])
    )
  }
})

# A model whose target is one statement in the data `x` and parameter `a`
exptilt_unary_gradient <- function(statement, name, x, a) {
  testthat::skip_if_not_installed("cmdstanr")
  testthat::skip_if(is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)))
  path <- file.path(tempdir(), paste0(name, ".stan"))
  writeLines(paste0(
    pcd_load_stan_functions(
      wrap_in_block = TRUE, write_to_file = FALSE, cpp = FALSE
    ),
    "\ndata {\n  real x;\n}\nparameters {\n  real a;\n}\n",
    "model {\n  target += ", statement, ";\n}\n"
  ), path)
  model <- suppressMessages(suppressWarnings(cmdstanr::cmdstan_model(path)))
  lapply(seq_along(x), function(i) {
    stan_gradient_at( # nolint: object_usage_linter.
      model, data = list(x = x[i]), init = list(a = a[i])
    )
  })
}

test_that("the rate gradient of the tilted log CDF is accurate where the CDF
  is close to 1", {
  # The log CDF is about -U for an upper tail U far below 1
  d <- c(12, 14, 16, 18, 20)
  res <- exptilt_unary_gradient(
    paste0(
      "primarycensored_lcdf(x | 2, {200.0, a}, 1.0, 0.0, ",
      "positive_infinity(), 2, {0.2})"
    ),
    "pcdexptiltlcdfrate", d, rep(20, 5)
  )
  # Log of the upper tail 1 - F_rho(d) of a gamma delay
  log_upper <- function(d, rate) {
    log_integrand <- function(z) {
      stats::pgamma(d - z, 200, rate, lower.tail = FALSE, log.p = TRUE) +
        log(exptilt_window_density(z, 1, 0.2))
    }
    shift <- log_integrand(0)
    shift + log(stats::integrate(
      function(z) exp(vapply(z, log_integrand, numeric(1)) - shift),
      0, 1, rel.tol = 1e-13, abs.tol = 0
    )$value)
  }
  h <- 1e-4
  for (i in seq_along(d)) {
    slope <- (
      -log_upper(d[i], 20 * exp(2 * h)) + 8 * log_upper(d[i], 20 * exp(h)) -
        8 * log_upper(d[i], 20 * exp(-h)) + log_upper(d[i], 20 * exp(-2 * h))
    ) / (12 * h * 20)
    upper <- exp(log_upper(d[i], 20))
    expect_equal(
      res[[i]]$gradient, -upper * slope / (1 - upper),
      tolerance = 1e-4, info = as.character(d[i])
    )
  }
})

test_that("the normal log CDF has an exact gradient in the deep lower tail", {
  z <- c(-5, -20, -36.9, -37.1, -38, -45, -60, -150)
  expect_equal(
    vapply(z, primarycensored_log_std_normal_cdf, numeric(1)),
    stats::pnorm(z, log.p = TRUE),
    tolerance = 1e-13
  )
  res <- exptilt_unary_gradient(
    "primarycensored_log_std_normal_cdf(a)", "pcdlogstdnormalcdf",
    rep(0, length(z)), z
  )
  for (i in seq_along(z)) {
    # d/dz log Phi(z) = phi(z) / Phi(z). CmdStan prints 6 significant digits
    expected <- exp(
      stats::dnorm(z[i], log = TRUE) - stats::pnorm(z[i], log.p = TRUE)
    )
    expect_false(res[[i]]$gradient_not_finite, info = as.character(z[i]))
    expect_equal(
      res[[i]]$gradient, expected, tolerance = 1e-5, info = as.character(z[i])
    )
  }
})

test_that("the lognormal tilt leaves costly and non-finite parameters to the
  ODE", {
  # The quadrature costs a panel per 1.8 of sdlog and the series needs
  # finite parameters, so both stop at sdlog 18 and at non-finite values
  expect_identical(check_for_tilt_transform(1L, -0.5, c(0, 18)), 1L)
  expect_identical(check_for_tilt_transform(1L, 0.5, c(0, 18)), 1L)
  for (xi in c(-0.5, 0.5, 535)) {
    expect_identical(check_for_tilt_transform(1L, xi, c(0, 18.5)), 0L)
    expect_identical(check_for_tilt_transform(1L, xi, c(0, Inf)), 0L)
    expect_identical(check_for_tilt_transform(1L, xi, c(Inf, 1)), 0L)
    expect_identical(check_for_tilt_transform(1L, xi, c(-Inf, 1)), 0L)
  }
  expect_identical(check_for_tilt_transform(1L, -0.5, c(-600, 1e7)), 0L)
  # A series that does not settle is `nan`, so the caller uses the ODE
  expect_true(is.nan(primarycensored_lognormal_tilt_series(1, 0, Inf, 535)))
  # Such parameters take the ODE path, without a long quadrature
  far <- list(dist_id = 1L, params = c(-600, 1e7), positive = TRUE)
  start <- Sys.time()
  expect_true(all(uses_ode(c(1, 5), far, 1, 0.5)))
  expect_lt(as.numeric(difftime(Sys.time(), start, units = "secs")), 1)
  # The log CDF and its slope in sdlog are continuous across the cut-off
  lcdf_at <- function(sdlog, rho) {
    primarycensored_lcdf(
      5, 1L, c(1.6, sdlog), 2, 0, Inf, 2L, rho
    )
  }
  for (rho in c(-0.2, 0.2)) {
    below <- lcdf_at(18 - 1e-6, rho)
    above <- lcdf_at(18 + 1e-6, rho)
    expect_equal(above, below, tolerance = 1e-6, info = paste("rho", rho))
    h <- 1e-3
    slope_below <- (lcdf_at(18 - 1e-6, rho) - lcdf_at(18 - h, rho)) / h
    slope_above <- (lcdf_at(18 + h, rho) - lcdf_at(18 + 1e-6, rho)) / h
    expect_equal(
      slope_above, slope_below, tolerance = 1e-3, info = paste("rho", rho)
    )
  }
})
