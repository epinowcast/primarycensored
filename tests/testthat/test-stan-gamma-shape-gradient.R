skip_on_cran()

# The shape gradient of gamma type delays has to be right, or the proposal
# rejected, at every shape a sampler can try

# nolint start: object_usage_linter.
shape_gradient_models <- function() {
  compile_cpp_and_stan(
    cpp_probe_code(
      "  vector[N] d;",
      paste(
        "  for (i in 1:N) out[i] = primarycensored_lcdf(d[i] | dist_id,",
        "params, 1, 0, positive_infinity(), primary_id, primary_params);"
      )
    ),
    "pcdshapegradient"
  )
}

shape_gradient_at <- function(model, d, dist_id, params, r = NULL) {
  stan_data <- list(
    dist_id = dist_id, n_params = length(params),
    primary_id = if (is.null(r)) 1L else 2L, n_primary = length(r), N = 1L,
    d = array(d), w = array(1)
  )
  stan_log_prob(model, stan_data, list(theta = c(log(params), r)))
}

test_that("the gradient is right far in the upper tail of gamma type
  delays", {
  skip_if_no_log_prob()
  models <- shape_gradient_models()
  # The log CDF of the first window is log(1 - E), with E the delay mean
  cases <- list(
    list(dist_id = 2L, params = c(20, 2000), log_mean = function(p) {
      log(p[1] / p[2])
    }),
    list(dist_id = 2L, params = c(40, 40000), log_mean = function(p) {
      log(p[1] / p[2])
    }),
    list(dist_id = 2L, params = c(100, 1e5), log_mean = function(p) {
      log(p[1] / p[2])
    }),
    list(dist_id = 3L, params = c(100, 0.001), log_mean = function(p) {
      log(p[2]) + lgamma(1 + 1 / p[1])
    }),
    list(dist_id = 5L, params = c(2, 0.001, 20), log_mean = function(p) {
      log(p[2]) + lgamma(p[3] + 1 / p[1]) - lgamma(p[3])
    })
  )
  for (case in cases) {
    target <- function(theta) log1p(-exp(case$log_mean(exp(theta))))
    theta <- log(case$params)
    expected <- vapply(seq_along(theta), function(j) {
      at <- function(e) target(replace(theta, j, theta[j] + e))
      (at(1e-4) - at(-1e-4)) / 2e-4
    }, numeric(1))
    for (model in names(models)) {
      info <- paste(case$dist_id, toString(case$params), model)
      res <- shape_gradient_at(models[[model]], 1, case$dist_id, case$params)
      expect_equal(res$lp, target(theta), tolerance = 1e-8, info = info)
      expect_lt(max(abs(res$grad - expected)), 1e-8, label = info)
      # Past the first window the log CDF is 0 and flat
      res <- shape_gradient_at(models[[model]], 3, case$dist_id, case$params)
      expect_lt(max(abs(c(res$lp, res$grad))), 1e-12, label = info)
    }
  }
})

test_that("the gradient is right for a large shape with a uniform or growing
  primary", {
  skip_if_no_log_prob()
  models <- shape_gradient_models()
  d <- 5
  for (shape in c(500, 1e3, 1e4, 1e6)) {
    for (z in c(-3, -0.5, 0.2, 3)) {
      rate <- (shape + z * sqrt(shape)) / d
      for (r in list(NULL, 0.1)) {
        growth <- if (is.null(r)) 0 else r
        # The CDF rises over a small part of the window, so split there
        target <- function(theta) {
          k <- exp(theta[1])
          b <- exp(theta[2])
          spread <- sqrt(k) / b
          breaks <- pmin(pmax(d - k / b + c(-12, -4, 0, 4, 12) * spread, 0), 1)
          breaks <- unique(c(0, breaks, 1))
          area <- sum(vapply(seq_along(breaks)[-1], function(i) {
            stats::integrate(
              function(p) pgamma(d - p, k, b) * exp(growth * p),
              breaks[i - 1], breaks[i],
              rel.tol = 1e-12, abs.tol = 0
            )$value
          }, numeric(1)))
          log(area)
        }
        theta <- log(c(shape, rate))
        h <- 0.02 / sqrt(shape)
        expected <- vapply(1:2, function(j) {
          at <- function(e) target(replace(theta, j, theta[j] + e))
          (8 * (at(h) - at(-h)) - at(2 * h) + at(-2 * h)) / (12 * h)
        }, numeric(1))
        for (model in names(models)) {
          info <- paste(shape, z, growth, model)
          gamma <- shape_gradient_at(
            models[[model]], d, 2L, c(shape, rate), r
          )$grad
          expect_equal(gamma[1:2], expected, tolerance = 1e-4, info = info)
          # A generalised gamma with a power of 1 is the same delay
          gengamma <- shape_gradient_at(
            models[[model]], d, 5L, c(1, 1 / rate, shape), r
          )$grad
          expect_equal(
            gengamma[3:2] * c(1, -1), expected,
            tolerance = 1e-3, info = paste(info, "gengamma")
          )
        }
      }
    }
  }
})
# nolint end
