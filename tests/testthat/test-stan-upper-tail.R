skip_on_cran()

# Upper tail of the uniform primary log PMF and log CDF in Stan, against the
# R functions and a reference from the delay survival function.

# Log of the primary event censored survival function at d, integrating the
# delay survival function over the window. It is -Inf where the delay
# survival function underflows over the whole window.
ref_log_ccdf <- function(log_s, d, pwindow) {
  vapply(d, function(t) {
    if (log_s(t - pwindow) < -800) {
      return(-Inf)
    }
    scale <- log_s(t)
    area <- stats::integrate(
      function(p) exp(log_s(t - p) - scale),
      lower = 0, upper = pwindow, rel.tol = 1e-12, abs.tol = 0
    )$value
    log(area / pwindow) + scale
  }, numeric(1))
}

# Log mass of [d, d + 1) from the survival function
ref_log_mass <- function(log_s, d, pwindow) {
  vapply(d, function(t) {
    scale <- log_s(t)
    area <- stats::integrate(
      function(p) {
        a <- log_s(t - p)
        exp(a - scale) * -expm1(log_s(t + 1 - p) - a)
      },
      lower = 0, upper = pwindow, rel.tol = 1e-12, abs.tol = 0
    )$value
    log(area / pwindow) + scale
  }, numeric(1))
}

upper_tail_cases <- list(
  list(
    name = "gamma", dist_id = 2L,
    params = c(1.5883901752433618, 4.3731605878353275),
    log_s = function(t, p) {
      pgamma(t, p[1], p[2], lower.tail = FALSE, log.p = TRUE)
    }
  ),
  list(
    name = "gamma", dist_id = 2L, params = c(5.92, 5.92 / 1.34),
    log_s = function(t, p) {
      pgamma(t, p[1], p[2], lower.tail = FALSE, log.p = TRUE)
    }
  ),
  list(
    name = "lognormal", dist_id = 1L, params = c(-1, 0.25),
    log_s = function(t, p) {
      plnorm(t, p[1], p[2], lower.tail = FALSE, log.p = TRUE)
    }
  ),
  list(
    name = "lognormal", dist_id = 1L, params = c(0.5, 0.8),
    log_s = function(t, p) {
      plnorm(t, p[1], p[2], lower.tail = FALSE, log.p = TRUE)
    }
  ),
  list(
    name = "Weibull", dist_id = 3L, params = c(2, 1.5),
    log_s = function(t, p) {
      pweibull(t, p[1], p[2], lower.tail = FALSE, log.p = TRUE)
    }
  ),
  list(
    name = "Weibull", dist_id = 3L, params = c(0.8, 0.3),
    log_s = function(t, p) {
      pweibull(t, p[1], p[2], lower.tail = FALSE, log.p = TRUE)
    }
  )
)

upper_tail_label <- function(case, ...) {
  paste0(case$name, " (", toString(signif(case$params, 4)), ")", ...)
}

# Delays 0 to max_delay where the reference log mass is above -700
upper_tail_delays <- function(case, max_delay, pwindow) {
  d <- 0:max_delay
  ref <- ref_log_mass(function(t) case$log_s(t, case$params), d, pwindow)
  list(d = d[ref > -700], ref = ref[ref > -700])
}

test_that("primarycensored_sone_lpmf_vectorized keeps upper tail masses", {
  for (case in upper_tail_cases) {
    for (pwindow in c(1, 2)) {
      label <- upper_tail_label(case, ", pwindow = ", pwindow)
      lpmf <- primarycensored_sone_lpmf_vectorized(
        59, -Inf, Inf, case$dist_id, case$params, pwindow, 1L, numeric(0)
      )
      expect_false(anyNA(lpmf), info = label)
      tail <- upper_tail_delays(case, 59, pwindow)
      keep <- tail$d >= pwindow
      expect_true(all(is.finite(lpmf[tail$d + 1])), info = label)
      expect_lte(
        max(abs(lpmf[tail$d[keep] + 1] - tail$ref[keep]) /
          abs(tail$ref[keep])),
        1e-8,
        label = label
      )
    }
  }
})

test_that("primarycensored_sone_pmf_vectorized has no NaN in the upper tail
   and matches dprimarycensored()", {
  shape <- 5.92
  rate <- shape / 1.34
  pmf <- primarycensored_sone_pmf_vectorized(
    59, 0, 60, 2L, c(shape, rate), 1, 1L, numeric(0)
  )
  expect_false(anyNA(pmf))
  lpmf <- primarycensored_sone_lpmf_vectorized(
    59, 0, 60, 2L, c(shape, rate), 1, 1L, numeric(0)
  )
  expected <- dprimarycensored(
    0:59, pgamma,
    pwindow = 1, D = 60, shape = shape, rate = rate, log = TRUE
  )
  expect_true(all(is.finite(lpmf)))
  expect_equal(lpmf, expected, tolerance = 1e-8)
})

test_that("primarycensored_sone_pmf_vectorized matches the high precision
   gamma upper tail", {
  lpmf <- primarycensored_sone_lpmf_vectorized(
    14, 0, 15, 2L, c(1.5883901752433618, 4.3731605878353275), 1, 1L,
    numeric(0)
  )
  # mpmath at 400 and 1200 digits
  expected <- c(
    9.829227e-14, 1.335228e-15, 1.798734e-17, 2.407058e-19, 3.203649e-21,
    4.244623e-23, 5.602391e-25
  )
  expect_equal(lpmf[9:15], log(expected), tolerance = 1e-6)
})

test_that("Stan log PMFs match dprimarycensored() where the upper tail is
   before the delay mean", {
  # The survival function is below 1e-4 from delay 1, and the mean is exp(8)
  params <- c(-42, 10)
  expected <- dprimarycensored(
    0:9, plnorm,
    pwindow = 1, D = 10, meanlog = params[1], sdlog = params[2], log = TRUE
  )
  lpmf <- primarycensored_sone_lpmf_vectorized(
    9, 0, 10, 1L, params, 1, 1L, numeric(0)
  )
  expect_equal(lpmf, expected, tolerance = 1e-8)
  lpmf <- vapply(0:9, function(d) {
    primarycensored_lpmf(d, 1L, params, 1, d + 1, 0, 10, 1L, numeric(0))
  }, numeric(1))
  expect_equal(lpmf, expected, tolerance = 1e-8)
})

test_that("primarycensored_lpmf keeps upper tail masses", {
  for (case in upper_tail_cases) {
    for (pwindow in c(1, 2.5)) {
      tail <- upper_tail_delays(case, 40, pwindow)
      keep <- tail$d >= pwindow
      d <- tail$d[keep]
      lpmf <- vapply(d, function(x) {
        primarycensored_lpmf(
          x, case$dist_id, case$params, pwindow, x + 1, 0, Inf, 1L,
          numeric(0)
        )
      }, numeric(1))
      label <- upper_tail_label(case, ", pwindow = ", pwindow)
      expect_true(all(is.finite(lpmf)), info = label)
      expect_lte(
        max(abs(lpmf - tail$ref[keep]) / abs(tail$ref[keep])), 1e-8,
        label = label
      )
    }
  }
})

test_that("primarycensored_analytical_lcdf is right far in the upper tail", {
  cases <- list(
    list(dist_id = 2L, params = c(2, 1), log_s = function(t) {
      pgamma(t, 2, 1, lower.tail = FALSE, log.p = TRUE)
    }),
    list(dist_id = 1L, params = c(0, 1), log_s = function(t) {
      plnorm(t, 0, 1, lower.tail = FALSE, log.p = TRUE)
    }),
    list(dist_id = 3L, params = c(1.5, 1), log_s = function(t) {
      pweibull(t, 1.5, 1, lower.tail = FALSE, log.p = TRUE)
    })
  )
  for (case in cases) {
    for (d in c(1e3, 1e5, 1e8, 1e12, 1e15)) {
      label <- sprintf("dist_id = %d, d = %g", case$dist_id, d)
      lcdf <- primarycensored_analytical_lcdf(
        d, case$dist_id, case$params, 0.1, 0, Inf, 1L, numeric(0)
      )
      expected <- -exp(ref_log_ccdf(case$log_s, d, 0.1))
      expect_lte(lcdf, 0, label = label)
      expect_equal(lcdf, expected, tolerance = 1e-8, info = label)
    }
  }
})

# Derivative of f at x, by a fifth order central difference
central_diff <- function(f, x, h = 1e-3) {
  vapply(seq_along(x), function(j) {
    shifted <- function(e) {
      y <- x
      y[j] <- y[j] + e
      f(y)
    }
    (-shifted(2 * h) + 8 * shifted(h) - 8 * shifted(-h) +
      shifted(-2 * h)) / (12 * h)
  }, numeric(1))
}

test_that("primarycensored_sone_lpmf_vectorized has accurate upper tail
   gradients", {
  skip_if_no_log_prob()
  models <- compile_cpp_and_stan(
    cpp_probe_code(
      "  int max_delay;\n  real pwindow;",
      paste(
        "  out = primarycensored_sone_lpmf_vectorized(max_delay,",
        "negative_infinity(), positive_infinity(), dist_id, params,",
        "pwindow, primary_id, primary_params);"
      )
    ),
    "pcdupperpmf"
  )
  for (case in upper_tail_cases) {
    pwindow <- 1
    tail <- upper_tail_delays(case, 40, pwindow)
    weights <- numeric(41)
    in_tail <- tail$d >= pwindow & tail$ref < -10
    weights[tail$d[in_tail] + 1] <- 1
    theta <- cpp_probe_theta(case$dist_id, case$params, numeric(0))
    to_params <- function(theta) {
      if (case$dist_id == 1L) c(theta[1], exp(theta[2])) else exp(theta)
    }
    target <- function(theta) {
      p <- to_params(theta)
      sum(ref_log_mass(
        function(t) case$log_s(t, p), tail$d[in_tail], pwindow
      ))
    }
    expected <- central_diff(target, theta)
    data <- list(
      dist_id = case$dist_id, n_params = 2L, primary_id = 1L,
      n_primary = 0L, N = 41L, max_delay = 40L, pwindow = pwindow,
      w = weights
    )
    for (model in c("stan", "cpp")) {
      label <- upper_tail_label(case, ", ", model)
      res <- stan_log_prob(models[[model]], data, list(theta = theta))
      expect_true(all(is.finite(res$grad)), info = label)
      expect_equal(res$lp, target(theta), tolerance = 1e-9, info = label)
      expect_equal(res$grad, expected, tolerance = 1e-6, info = label)
    }
  }
})

# `lognormal_lcdf()` underflows 38 log SDs from the median. `z` is the
# standardised log of the start of the window of a delay of 30 days.
far_lognormal_cases <- expand.grid(
  z = c(37.5, 38.5, 39, 45, 60), sdlog = c(0.05, 0.1, 0.5)
)

far_lognormal_label <- function(case) {
  sprintf("sdlog %g, z %g", case$sdlog, case$z)
}

far_lognormal_mass <- function(meanlog, sdlog) {
  ref_log_mass(function(t) {
    plnorm(t, meanlog, sdlog, lower.tail = FALSE, log.p = TRUE)
  }, 30, 1)
}

test_that("the lognormal log PMF is finite and right more than 38 log SDs
   above the median", {
  for (i in seq_len(nrow(far_lognormal_cases))) {
    case <- far_lognormal_cases[i, ]
    params <- c(log(29) - case$sdlog * case$z, case$sdlog)
    expected <- far_lognormal_mass(params[1], params[2])
    scalar <- primarycensored_lpmf(
      30, 1L, params, 1, 31, -Inf, Inf, 1L, numeric(0)
    )
    vectorized <- primarycensored_sone_lpmf_vectorized(
      30, -Inf, Inf, 1L, params, 1, 1L, numeric(0)
    )[31]
    label <- far_lognormal_label(case)
    expect_equal(scalar, expected, tolerance = 1e-9, info = label)
    expect_equal(vectorized, expected, tolerance = 1e-9, info = label)
  }
})

test_that("the lognormal log PMF has the right gradient more than 38 log SDs
   above the median", {
  skip_if_no_log_prob()
  models <- compile_cpp_and_stan(
    cpp_probe_code(
      "  array[N] int d;\n  real pwindow;",
      paste(
        "  for (i in 1:N) out[i] = primarycensored_lpmf(d[i] | dist_id,",
        "params, pwindow, d[i] + 1, negative_infinity(),",
        "positive_infinity(), primary_id, primary_params);"
      )
    ),
    "pcdfarlognormal"
  )
  for (i in seq_len(nrow(far_lognormal_cases))) {
    case <- far_lognormal_cases[i, ]
    theta <- c(log(29) - case$sdlog * case$z, log(case$sdlog))
    expected <- central_diff(
      function(x) far_lognormal_mass(x[1], exp(x[2])), theta,
      h = 1e-4
    )
    data <- list(
      dist_id = 1L, n_params = 2L, primary_id = 1L, n_primary = 0L,
      N = 1L, d = array(30L), pwindow = 1, w = array(1)
    )
    for (model in names(models)) {
      res <- stan_log_prob(models[[model]], data, list(theta = theta))
      expect_equal(
        res$grad, expected,
        tolerance = 1e-6,
        info = paste0(far_lognormal_label(case), ", ", model)
      )
    }
  }
})

test_that("R and Stan PMFs agree when almost no delay is below D", {
  # The delays are lognormal, gamma and Weibull. The primary is uniform.
  # weibull_lcdf() underflows in Stan for a larger shape than this.
  settings <- list(
    list(
      id = 1L, pdist = plnorm,
      params = c(meanlog = 4.1587, sdlog = 0.0038877)
    ),
    list(id = 2L, pdist = pgamma, params = c(shape = 5000, rate = 50)),
    list(id = 3L, pdist = pweibull, params = c(shape = 200, scale = 300))
  )
  for (s in settings) {
    stan <- primarycensored_sone_pmf_vectorized(
      29L, 0, 30, s$id, unname(s$params), 1, 1L, numeric(0)
    )
    r <- do.call(dpcens, c(list(0:29, s$pdist, L = 0, D = 30), s$params))
    expect_equal(r, stan[1:30], tolerance = 1e-6)
  }
})
