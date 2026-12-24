skip_on_cran()

# The partial expectation of a lognormal, exp(mu + sigma^2 / 2) times a normal
# CDF at z - sigma, is not small where that normal CDF underflows, at sigma
# above about 38. The log CDF and its gradient must stay exact across that
# point, in the Stan code and in the C++ version. Values are compared with
# integrals of the delay CDF over the primary window, which do not use the
# partial expectation.

# Mean over x in [max(d - pwindow, 0), d] of fn((log(x) - mu) / sigma), as an
# integral over a standard variable. x = lower + width * v^4 removes the
# singularity of log(x) at 0.
window_mean <- function(fn, d, mu, sigma, pwindow) {
  lower <- max(d - pwindow, 0)
  width <- d - lower
  integrand <- function(v) {
    fn((log(lower + width * v^4) - mu) / sigma) * 4 * v^3
  }
  # Split where the delay CDF is steepest
  middle <- min(max((exp(min(mu, 700)) - lower) / width, 0), 1)^(1 / 4)
  breaks <- unique(c(0, middle, 1))
  parts <- vapply(seq_along(breaks)[-1], function(i) {
    stats::integrate(
      integrand, breaks[i - 1], breaks[i],
      rel.tol = 1e-11, abs.tol = 1e-15, subdivisions = 2000L
    )$value
  }, numeric(1))
  sum(parts) * width / pwindow
}

# The exact log CDF and its derivatives by mu and log(sigma)
lognormal_reference <- function(d, mu, sigma, pwindow = 1) {
  cdf <- window_mean(stats::pnorm, d, mu, sigma, pwindow)
  d_mu <- window_mean(
    function(z) -stats::dnorm(z) / sigma, d, mu, sigma, pwindow
  )
  d_log_sigma <- window_mean(
    function(z) -stats::dnorm(z) * z, d, mu, sigma, pwindow
  )
  list(value = log(cdf), grad = c(d_mu, d_log_sigma) / cdf)
}

# nolint start: object_usage_linter.
large_sdlog_models <- function() {
  compile_cpp_and_stan(
    cpp_probe_code(
      "  vector[N] d;\n  real pwindow;",
      paste(
        "  for (i in 1:N) out[i] = primarycensored_uniform_lcdf(d[i] |",
        "dist_id, params, pwindow);"
      )
    ),
    "pcdlargesdlog"
  )
}

large_sdlog_vectorized_models <- function() {
  compile_cpp_and_stan(
    cpp_probe_code(
      "  vector[N] d;\n  real pwindow;",
      paste(
        "  out = primarycensored_uniform_lcdf_vectorized(1, N, dist_id,",
        "params, pwindow);"
      )
    ),
    "pcdlargesdlogvec"
  )
}

large_sdlog_data <- function(d, pwindow = 1, w = rep(1, length(d))) {
  list(
    dist_id = 1L, n_params = 2L, primary_id = 1L, n_primary = 0L,
    N = length(d), d = as.array(d), pwindow = pwindow, w = as.array(w)
  )
}

# The underflow is at sigma = 38 + z, with z near 0 for these delays
large_sdlog_cases <- expand.grid(
  sigma = c(0.5, 5, 30, 37, 37.9, 37.97, 38, 38.05, 38.5, 47, 89, 200, 1e4),
  mu = c(-2, 1.7, 5)
)

test_that("the reference reproduces the lognormal CDF of a narrow window", {
  ref <- lognormal_reference(3, 1.7, 47, pwindow = 1e-6)
  expect_equal(
    ref$value, stats::plnorm(3, 1.7, 47, log.p = TRUE),
    tolerance = 1e-7
  )
})

for (version in c("stan", "cpp")) {
  test_that(paste(version, "lognormal log CDF is exact at a large sdlog"), {
    models <- list(
      scalar = large_sdlog_models()[[version]],
      vectorized = large_sdlog_vectorized_models()[[version]]
    )
    delays <- c(1, 2, 3, 30)
    for (name in names(models)) {
      # The vectorised version needs every delay up to the last
      at <- if (name == "scalar") delays else seq_len(max(delays))
      for (i in seq_len(nrow(large_sdlog_cases))) {
        case <- large_sdlog_cases[i, ]
        value <- stan_gq(
          models[[name]], large_sdlog_data(at),
          list(theta = c(case$mu, log(case$sigma))), "out"
        )[match(delays, at)]
        exact <- vapply(delays, function(d) {
          lognormal_reference(d, case$mu, case$sigma)$value
        }, numeric(1))
        expect_close(
          value, exact,
          rtol = 1e-8,
          info = sprintf("%s, mu %g, sigma %g", name, case$mu, case$sigma)
        )
      }
    }
  })

  test_that(paste(version, "lognormal gradient is exact at a large sdlog"), {
    skip_if_no_log_prob()
    models <- list(
      scalar = large_sdlog_models()[[version]],
      vectorized = large_sdlog_vectorized_models()[[version]]
    )
    for (name in names(models)) {
      for (i in seq_len(nrow(large_sdlog_cases))) {
        case <- large_sdlog_cases[i, ]
        for (d in c(1, 2, 30)) {
          at <- if (name == "scalar") d else seq_len(d)
          grad <- stan_log_prob(
            models[[name]], large_sdlog_data(at, w = as.numeric(at == d)),
            list(theta = c(case$mu, log(case$sigma)))
          )$grad
          expect_close(
            grad, lognormal_reference(d, case$mu, case$sigma)$grad,
            rtol = 1e-7, atol = 1e-8,
            info = sprintf(
              "%s, d %g, mu %g, sigma %g", name, d, case$mu, case$sigma
            )
          )
        }
      }
    }
  })

  test_that(paste(version, "lognormal log CDF keeps both terms where one
    underflows in the lower tail"), {
    model <- large_sdlog_models()[[version]]
    # From above to below the point where `lognormal_lcdf` underflows, at
    # delays inside the first window
    for (z in c(-37, -37.7, -38, -38.4, -45)) {
      d <- exp(3 + 0.5 * z)
      value <- stan_gq(
        model, large_sdlog_data(d), list(theta = c(3, log(0.5))), "out"
      )
      # Integrated relative to the CDF at d, in s = (z - x) / sigma
      top <- stats::pnorm(z, log.p = TRUE)
      ratio <- stats::integrate(
        function(s) {
          exp(stats::pnorm(z - s / 0.5, log.p = TRUE) - top - s)
        }, 0, Inf,
        rel.tol = 1e-10
      )$value
      expect_equal(
        value, log(d) + top + log(ratio),
        tolerance = 1e-9, info = paste("z =", z)
      )
    }
  })
}
# nolint end
