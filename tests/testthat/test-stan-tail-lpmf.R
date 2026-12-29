skip_on_cran()

# Upper tail log masses of the vectorised Stan log PMF, which integrate the
# delay density against the primary

# nolint start: object_usage_linter.
tail_lpmf_models <- function() {
  compile_cpp_and_stan(
    cpp_probe_code(
      "  int max_delay;\n  real pwindow;",
      paste(
        "  out = primarycensored_sone_lpmf_vectorized(max_delay,",
        "negative_infinity(), positive_infinity(), dist_id, params,",
        "pwindow, primary_id, primary_params);"
      )
    ),
    "pcdtaillpmf"
  )
}

test_that("the tail log masses match integrals of the survival function", {
  for (case in growth_tail_cases) {
    log_s <- function(t) case$log_s(t, case$params)
    for (pwindow in c(1, 3, 7)) {
      d <- growth_tail_delays(case, pwindow)
      for (r in c(-0.5, -0.005, 0, 1e-6, 0.005, 0.5)) {
        # The log-logistic and normal have no uniform primary survival form
        if (r == 0 && case$dist_id %in% c(18L, 29L)) next
        primary_id <- if (r == 0) 1L else 2L
        primary_params <- if (r == 0) numeric(0) else r
        start <- min(d)
        n <- max(d)
        out <- primarycensored_tail_lpmf_vectorized(
          start, n, case$dist_id, case$params, pwindow, primary_id,
          primary_params
        )[start:n]
        expect_lt(
          max(abs(out - ref_growth_log_mass(log_s, start:n, pwindow, r))),
          1e-8,
          label = sprintf("%s, r = %g, pwindow = %g", case$name, r, pwindow)
        )
      }
    }
  }
})

test_that("the tail log masses are right for steep delays", {
  # The density changes too much over a day for the rule, from the first day
  # or from a later one
  cases <- list(
    list(dist_id = 2L, params = c(3, 14), log_s = function(t, p) {
      pgamma(t, p[1], p[2], lower.tail = FALSE, log.p = TRUE)
    }),
    list(dist_id = 3L, params = c(2.5, 5), log_s = function(t, p) {
      -(t / p[2])^p[1]
    }),
    list(dist_id = 2L, params = c(3, 25), log_s = function(t, p) {
      pgamma(t, p[1], p[2], lower.tail = FALSE, log.p = TRUE)
    })
  )
  for (case in cases) {
    log_s <- function(t) case$log_s(t, case$params)
    d <- 5:40
    d <- d[log_s(d - 1) < log(1e-4) & log_s(d - 1) > -600]
    for (r in c(0, 0.2)) {
      out <- primarycensored_tail_lpmf_vectorized(
        min(d), max(d), case$dist_id, case$params, 1, if (r == 0) 1L else 2L,
        if (r == 0) numeric(0) else r
      )[d]
      expect_lt(
        max(abs(out - ref_growth_log_mass(log_s, d, 1, r))), 1e-6,
        label = toString(c(case$params, r))
      )
    }
  }
})

test_that("the tail log masses are right for a steep density in a wide
  window and for a large growth rate over the window", {
  # The density is too steep from the first day of the window
  log_s <- function(t) pgamma(t, 3, 25, lower.tail = FALSE, log.p = TRUE)
  for (primary in list(numeric(0), 0.2)) {
    out <- primarycensored_tail_lpmf_vectorized(
      6, 12, 2L, c(3, 25), 5, 1L + length(primary), primary
    )
    r <- if (length(primary)) primary else 0
    expect_identical(which(!is.nan(out)), 6:12)
    expect_lt(max(abs(out[6:12] - ref_growth_log_mass(log_s, 6:12, 5, r))),
      1e-6,
      label = r
    )
  }
  # exp(r * pwindow) overflows
  log_s <- function(t) pgamma(t, 3, 0.5, lower.tail = FALSE, log.p = TRUE)
  out <- primarycensored_tail_lpmf_vectorized(
    120, 122, 2L, c(3, 0.5), 80, 2L, 10
  )[120:122]
  # Almost every primary event is at the end of the window
  expected <- vapply(120:122, function(d) {
    f <- function(u) {
      exp(log_s(d - 80 + u) - 10 * u) - exp(log_s(d - 79 + u) - 10 * u)
    }
    log(10 * stats::integrate(f, 0, 5, rel.tol = 1e-10, abs.tol = 0)$value)
  }, numeric(1))
  expect_lt(max(abs(out - expected)), 1e-6)
})

# Log masses of the least smooth ordinary delays, with a gamma or Weibull shape
# below 1 or a small sdlog, by adaptive integration in Python's mpmath with 30
# digits. A growth rate of 0 is a uniform primary.
tail_exact <- matrix(
  c(
    2, 0.5, 0.2, 1, 59, 0.1, -15.21048521273,
    2, 0.5, 0.2, 3, 41, -0.1, -11.21851674011,
    2, 0.5, 0.2, 7, 45, 0, -11.55334312817,
    2, 0.1, 0.1, 1, 75, 0.1, -13.8667191366,
    2, 0.1, 0.1, 3, 57, -0.1, -11.70875698445,
    2, 0.1, 0.1, 7, 61, 0, -11.90913960967,
    2, 0.5, 1.9, 1, 25, 0.1, -49.04747420076,
    2, 0.5, 1.9, 3, 7, -0.1, -11.28895236808,
    2, 0.5, 1.9, 7, 11, 0, -12.0303829104,
    3, 0.7, 1.5, 1, 57, 0.1, -14.60974176501,
    3, 0.7, 1.5, 3, 39, -0.1, -11.33765748706,
    3, 0.7, 1.5, 7, 43, 0, -11.63401010659,
    3, 0.4, 0.3, 1, 99, 0.1, -13.36315126371,
    3, 0.4, 0.3, 3, 81, -0.1, -12.40744455339,
    3, 0.4, 0.3, 7, 85, 0, -12.50550955239,
    3, 0.7, 0.05, 1, 23, 0.1, -71.88033766615,
    3, 0.7, 0.05, 3, 5, -0.1, -15.97203269719,
    3, 0.7, 0.05, 7, 9, 0, -16.68875594043,
    1, 2, 0.1, 1, 32, 0.1, -107.9277814934,
    1, 2, 0.1, 3, 14, -0.1, -12.88246909177,
    1, 2, 0.1, 7, 18, 0, -13.60125192116,
    1, 1.5, 0.2, 1, 31, 0.1, -49.27499086905,
    1, 1.5, 0.2, 3, 13, -0.1, -12.50219142607,
    1, 1.5, 0.2, 7, 17, 0, -13.24153807722,
    1, 3, 0.05, 1, 46, 0.1, -135.7845438655,
    1, 3, 0.05, 3, 28, -0.1, -14.59953865395,
    1, 3, 0.05, 7, 32, 0, -15.31913334405
  ),
  ncol = 7, byrow = TRUE,
  dimnames = list(NULL, c("dist_id", "a", "b", "pwindow", "d", "r", "log"))
)

test_that("the tail log masses are exact for the least smooth delays", {
  for (i in seq_len(nrow(tail_exact))) {
    case <- as.list(tail_exact[i, ])
    out <- primarycensored_tail_lpmf_vectorized(
      case$d, case$d, case$dist_id, c(case$a, case$b), case$pwindow,
      if (case$r == 0) 1L else 2L, if (case$r == 0) numeric(0) else case$r
    )[case$d]
    expect_lt(abs(out - case$log), 1e-8, label = toString(case))
  }
})

test_that("the log PMF and its gradient do not jump where the tail starts", {
  skip_if_no_log_prob()
  models <- tail_lpmf_models()
  # The tail starts a day earlier once the bound on the survival function at 10
  # is below 1e-4, which a small step in the rate or scale moves across
  cases <- list(
    list(2L, function(x) c(3, x), c(1, 3)),
    list(2L, function(x) c(0.6, x), c(0.3, 3)),
    list(3L, function(x) c(0.7, x), c(0.1, 2)),
    list(1L, function(x) c(x, 0.2), c(1, 2))
  )
  for (case in cases) {
    edge <- stats::uniroot(
      function(x) {
        primarycensored_log_survival_bound(10, case[[1]], case[[2]](x)) -
          log(1e-4)
      },
      case[[3]],
      tol = 1e-13
    )$root
    for (pwindow in c(1, 3)) {
      d <- 10 + pwindow
      params <- lapply(edge * c(1 - 1e-9, 1 + 1e-9), case[[2]])
      starts <- vapply(params, function(p) {
        primarycensored_tail_start(1L, 40L, case[[1]], p, pwindow, 1L)
      }, numeric(1))
      expect_setequal(starts, c(d, d + 1))
      for (r in list(NULL, 0.1)) {
        for (model in names(models)) {
          at <- lapply(params, function(p) {
            theta <- cpp_probe_theta(case[[1]], p, r)
            stan_data <- list(
              dist_id = case[[1]], n_params = 2L, primary_id = 1L + length(r),
              n_primary = length(r), N = 40L, max_delay = 39L,
              pwindow = pwindow, w = as.numeric(0:39 == d)
            )
            c(
              list(theta = theta),
              stan_log_prob(models[[model]], stan_data, list(theta = theta))
            )
          })
          info <- toString(c(params[[1]], pwindow, r, model))
          step <- at[[2]]$theta - at[[1]]$theta
          grad <- (at[[1]]$grad + at[[2]]$grad) / 2
          jump <- at[[2]]$lp - at[[1]]$lp - sum(grad * step)
          expect_lt(abs(jump), 1e-10, label = info)
          expect_lt(
            max(abs(at[[2]]$grad - at[[1]]$grad)), 1e-6,
            label = info
          )
        }
      }
    }
  }
})

test_that("skipping CDFs in the tail does not change the log PMF", {
  # The per delay log PMF computes every CDF
  for (case in growth_tail_cases) {
    for (r in list(NULL, 0.1, 0.005, -0.1)) {
      primary_id <- if (is.null(r)) 1L else 2L
      primary_params <- if (is.null(r)) numeric(0) else r
      for (trunc in list(c(0, 60), c(0, Inf), c(2, 60), c(0, 75))) {
        out <- primarycensored_sone_lpmf_vectorized(
          59, trunc[1], trunc[2], case$dist_id, case$params, 1, primary_id,
          primary_params
        )
        d <- which(out > -500) - 1
        d <- d[d >= trunc[1]]
        expected <- vapply(d, function(x) {
          primarycensored_lpmf(
            x, case$dist_id, case$params, 1, x + 1, trunc[1], trunc[2],
            primary_id, primary_params
          )
        }, numeric(1))
        expect_lt(
          max(abs(out[d + 1] - expected)), 1e-6,
          label = toString(c(case$name, r, trunc))
        )
      }
    }
  }
})

test_that("gradients are right on each side of each switch in the tail", {
  skip_if_no_log_prob()
  models <- tail_lpmf_models()
  # The rate sets how steep the density is. 6 points a day are used up to
  # about 2, 12 up to about 15, and then the survival function.
  for (rate in c(0.8, 1.9, 2.2, 14, 16)) {
    for (pwindow in c(1, 3)) {
      for (r in list(NULL, 0.05, -0.3, 1e-13)) {
        growth <- if (is.null(r)) 0 else r
        log_s <- function(t, p) {
          pgamma(t, p[1], p[2], lower.tail = FALSE, log.p = TRUE)
        }
        # From before the switch away from the CDF
        d <- (pwindow + 1):60
        at_start <- log_s(d - pwindow, c(3, rate))
        d <- d[at_start < log(1e-2) & at_start > -400]
        target <- function(theta) {
          sum(ref_growth_log_mass(
            function(t) log_s(t, exp(theta[1:2])), d, pwindow,
            if (is.null(r)) 0 else theta[3]
          ))
        }
        theta <- c(log(c(3, rate)), r)
        # The reference cannot step over a growth rate of 0
        steps <- if (abs(growth) == 1e-13) 1:2 else seq_along(theta)
        expected <- vapply(steps, function(j) {
          at <- function(e) target(replace(theta, j, theta[j] + e))
          (8 * (at(1e-3) - at(-1e-3)) - at(2e-3) + at(-2e-3)) / 12e-3
        }, numeric(1))
        data <- list(
          dist_id = 2L, n_params = 2L, primary_id = 1L + length(r),
          n_primary = length(r), N = 61L, max_delay = 60L, pwindow = pwindow,
          w = as.numeric(0:60 %in% d)
        )
        for (model in names(models)) {
          res <- stan_log_prob(models[[model]], data, list(theta = theta))
          info <- toString(c(rate, pwindow, growth, model))
          expect_equal(res$lp, target(theta), tolerance = 1e-8, info = info)
          expect_equal(res$grad[steps], expected, tolerance = 1e-6, info = info)
        }
      }
    }
  }
})

test_that("gradients are finite where the delay density overflows", {
  skip_if_no_log_prob()
  models <- tail_lpmf_models()
  # All delays are in the first day, where the log mass is log(1 - mean), so
  # only that day is in the target
  cases <- list(
    list(3L, c(100, 0.001), function(p) p[2] * gamma(1 + 1 / p[1])),
    list(5L, c(100, 0.001, 2), function(p) {
      p[2] * gamma(p[3] + 1 / p[1]) / gamma(p[3])
    }),
    list(29L, c(0.001, 100), function(p) {
      p[1] * (pi / p[2]) / sin(pi / p[2])
    })
  )
  for (case in cases) {
    n <- length(case[[2]])
    for (r in if (case[[1]] == 29L) 0.1 else list(NULL, 0.1)) {
      data <- list(
        dist_id = case[[1]], n_params = n, primary_id = 1L + length(r),
        n_primary = length(r), N = 40L, max_delay = 39L, pwindow = 1,
        w = as.numeric(1:40 == 1)
      )
      theta <- log(case[[2]])
      for (model in names(models)) {
        res <- stan_log_prob(models[[model]], data, list(theta = c(theta, r)))
        info <- toString(c(case[[1]], r, model))
        expect_true(all(is.finite(res$grad)), info = info)
        if (is.null(r)) {
          target <- function(x) log1p(-case[[3]](exp(x)))
          expected <- vapply(seq_len(n), function(j) {
            at <- function(e) target(replace(theta, j, theta[j] + e))
            (at(1e-4) - at(-1e-4)) / 2e-4
          }, numeric(1))
          expect_lt(max(abs(res$grad - expected)), 1e-8, label = info)
        }
      }
    }
  }
})

test_that("the growth rate gradient is right on each side of the smallest
  growth rate that is divided by", {
  skip_if_no_log_prob()
  models <- tail_lpmf_models()
  log_s <- function(t) pgamma(t, 3, 1.2, lower.tail = FALSE, log.p = TRUE)
  d <- 20:40
  # The derivative at a growth rate of 0
  expected <- (sum(ref_growth_log_mass(log_s, d, 1, 1e-4)) -
    sum(ref_growth_log_mass(log_s, d, 1, -1e-4))) / 2e-4
  data <- list(
    dist_id = 2L, n_params = 2L, primary_id = 2L, n_primary = 1L, N = 61L,
    max_delay = 60L, pwindow = 1, w = as.numeric(0:60 %in% d)
  )
  for (r in c(1e-13, 2e-12, 0.9e-8, 1.1e-8, -1.1e-8, 1e-6)) {
    for (model in names(models)) {
      res <- stan_log_prob(
        models[[model]], data, list(theta = c(log(c(3, 1.2)), r))
      )
      expect_equal(
        res$grad[3], expected,
        tolerance = 1e-6, info = toString(c(r, model))
      )
    }
  }
})
# nolint end
