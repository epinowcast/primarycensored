skip_on_cran()
skip_if_not_installed("cmdstanr")
skip_if(is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)))

# The grouped overload of primarycensored_lpmf() computes the log CDF once
# per unique point of a group. These tests check it, and the likelihood of
# pcens_model.stan that uses it, against the per-row overload exposed in
# setup.R.

# cmdstanr cannot expose overloaded functions, so expose the grouped
# overload and its dependencies on their own, without replacing the per-row
# one in the global environment
grouped_path <- file.path(tempdir(), "pcdgrouped.stan")
suppressMessages(pcd_load_stan_functions(
  "primarycensored_lpmf",
  wrap_in_block = TRUE, write_to_file = TRUE, output_file = grouped_path,
  dependencies = TRUE,
  overloads = list(primarycensored_lpmf = "array[] int n"), cpp = FALSE
))
grouped_model <- suppressMessages(suppressWarnings(
  cmdstanr::cmdstan_model(grouped_path)
))
suppressMessages(grouped_model$expose_functions())
grouped_stan_lpmf <- grouped_model$functions$primarycensored_lpmf

# Delays with repeats, secondary windows of 1, 2 and 3, and counts
group_rows <- data.frame(
  d = c(0, 0, 1, 2, 2, 2, 3, 5, 8, 1, 4),
  swindow = c(1, 1, 1, 1, 1, 2, 3, 1, 2, 2, 1),
  n = c(3, 2, 4, 1, 5, 2, 1, 2, 1, 3, 2)
)

per_row_lpmf <- function(rows, dist_id, params, pwindow, L, D,
                         primary_id = 1L, primary_params = numeric(0)) {
  lpmf <- mapply(
    function(d, d_upper) {
      primarycensored_lpmf( # nolint: object_usage_linter.
        d, dist_id, params, pwindow, d_upper, L, D, primary_id,
        primary_params
      )
    },
    rows$d, rows$d + rows$swindow
  )
  sum(rows$n * lpmf)
}

grouped_lpmf <- function(rows, dist_id, params, pwindow, L, D,
                         primary_id = 1L, primary_params = numeric(0)) {
  n_rows <- nrow(rows)
  groups <- .pcd_stan_groups( # nolint: object_usage_linter.
    rows$d, rows$d + rows$swindow, rows$n, rep(pwindow, n_rows),
    rep(L, n_rows), rep(D, n_rows)
  )
  grouped_stan_lpmf(
    groups$interval_n, groups$points, groups$interval_lower,
    groups$interval_upper, dist_id, params, pwindow, L, D, primary_id,
    primary_params
  )
}

test_that("grouped primarycensored_lpmf matches the summed per-row one", {
  cases <- list(
    list(dist_id = 1L, params = c(1.2, 0.6)),
    list(dist_id = 2L, params = c(2, 0.5)),
    list(dist_id = 3L, params = c(1.5, 4)),
    list(
      dist_id = 1L, params = c(1.2, 0.6), primary_id = 2L,
      primary_params = 0.2
    )
  )
  bounds <- list(c(-Inf, Inf), c(0, Inf), c(0, 12), c(-Inf, 10.5))
  for (case in cases) {
    primary_id <- if (is.null(case$primary_id)) 1L else case$primary_id
    for (pwindow in c(1, 2)) {
      for (b in bounds) {
        args <- list(
          group_rows, case$dist_id, case$params, pwindow, b[1], b[2],
          primary_id, as.numeric(case$primary_params)
        )
        expect_equal(
          do.call(grouped_lpmf, args), do.call(per_row_lpmf, args),
          tolerance = 1e-10,
          info = paste(
            "dist", case$dist_id, "primary", primary_id,
            "pwindow", pwindow, "L", b[1], "D", b[2]
          )
        )
      }
    }
  }
})

test_that("grouped primarycensored_lpmf keeps upper tail masses", {
  rows <- data.frame(
    d = c(1, 8, 9, 9, 12), swindow = c(1, 1, 1, 2, 1), n = c(2, 1, 3, 1, 2)
  )
  shape <- 1.5883901752433618
  rate <- 4.3731605878353275
  for (b in list(c(-Inf, Inf), c(0, 15))) {
    args <- list(rows, 2L, c(shape, rate), 1, b[1], b[2])
    expected <- sum(rows$n * dprimarycensored(
      rows$d, pgamma,
      pwindow = 1, swindow = rows$swindow, L = b[1], D = b[2],
      shape = shape, rate = rate, log = TRUE
    ))
    expect_true(is.finite(do.call(grouped_lpmf, args)))
    expect_equal(do.call(grouped_lpmf, args), expected, tolerance = 1e-8)
  }
})

test_that("grouped primarycensored_lpmf is right for an L close to the upper
  tail", {
  # Exponential delays past L are exponential again. With r = -1 the CDF has
  # no closed form.
  rows <- data.frame(d = c(8, 9, 10), swindow = c(1, 1, 2), n = c(1, 2, 1))
  for (L in c(7, 7.5)) {
    expected <- sum(rows$n * (L - rows$d + log(-expm1(-rows$swindow))))
    expect_equal(
      do.call(grouped_lpmf, list(rows, 4L, 1, 3, L, Inf, 2L, -1)), expected,
      tolerance = 1e-9
    )
  }
})

test_that("grouped primarycensored_lpmf matches the per-row one through the
  upper tail", {
  days <- data.frame(d = 0:39, swindow = 1, n = rep(1:2, 20))
  rows <- list(
    days,
    # Few delays, and intervals over several days that start before the tail,
    # in it and above it
    data.frame(d = c(3, 5, 12, 20, 38), swindow = c(30, 7, 2, 14, 1), n = 1:5),
    # Not a whole number of days
    data.frame(d = c(2, 15, 30), swindow = c(0.5, 1.5, 1), n = 1:3)
  )
  cases <- growth_tail_cases
  cases$below <- list(dist_id = 18L, params = c(-9, 1), name = "normal below 0")
  for (case in cases) {
    for (r in list(numeric(0), 0.1)) {
      # The normal and log-logistic uniform solutions have no survival form
      if (!length(r) && case$dist_id %in% c(18L, 29L)) next
      for (pwindow in c(1, 3)) {
        for (b in list(c(0, 60), c(-Inf, Inf), c(2, 60))) {
          for (x in rows) {
            x <- x[x$d >= b[1], ]
            args <- list(
              x, case$dist_id, case$params, pwindow, b[1], b[2],
              1L + length(r), r
            )
            expect_equal(
              do.call(grouped_lpmf, args), do.call(per_row_lpmf, args),
              tolerance = 1e-9,
              info = toString(c(case$name, r, pwindow, b, nrow(x)))
            )
          }
        }
      }
    }
  }
})

test_that("grouped primarycensored_lpmf matches for a delay on the reals", {
  rows <- data.frame(
    d = c(-2, -1, -1, 0, 3), swindow = c(1, 1, 1, 2, 1),
    n = c(1, 2, 3, 4, 5)
  )
  for (b in list(c(-Inf, Inf), c(-3, 6))) {
    args <- list(rows, 18L, c(0.5, 2), 1, b[1], b[2])
    expect_equal(
      do.call(grouped_lpmf, args), do.call(per_row_lpmf, args),
      tolerance = 1e-10
    )
  }
})

test_that("grouped primarycensored_lpmf rejects points outside [L, D]", {
  expect_error(grouped_stan_lpmf(
    1L, c(0, 1), 1L, 2L, 1L, c(1, 0.5), 1, 0, 0.5, 1L, numeric(0)
  ))
})

# Mixed pwindows, secondary windows, L and D with heavy repetition
simulate_delays <- function(n_rows) {
  set.seed(101)
  delays <- data.frame(
    swindow = sample(c(1, 1, 1, 2), n_rows, replace = TRUE),
    pwindow = sample(c(1, 2), n_rows, replace = TRUE),
    relative_obs_time = sample(c(Inf, 20, 25.5), n_rows, replace = TRUE),
    start_relative_obs_time = sample(c(-Inf, 0, 1.5), n_rows, replace = TRUE),
    n = sample.int(3, n_rows, replace = TRUE)
  )
  delays$delay <- pmax(
    pmin(floor(rlnorm(n_rows, 1.2, 0.5)), 15),
    ceiling(pmax(delays$start_relative_obs_time, 0))
  )
  delays$delay_upper <- delays$delay + delays$swindow
  delays
}

# The package model, compiled from a copy so it does not replace the
# executable used by pcd_cmdstan_model()
model_path <- file.path(tempdir(), "pcensgrouped.stan")
file.copy(
  system.file("stan", "pcens_model.stan", package = "primarycensored"),
  model_path,
  overwrite = TRUE
)
pcens_test_model <- suppressMessages(suppressWarnings(
  cmdstanr::cmdstan_model(model_path, include_paths = pcd_stan_path())
))

expect_matches_per_row <- function(delays, case) {
  info <- paste(
    "dist", case$dist_id, "primary", case$primary_id,
    "reduce_sum", case$use_reduce_sum
  )
  n_params <- length(case$params)
  n_primary <- length(case$primary_params)
  stan_data <- pcd_as_stan_data( # nolint: object_usage_linter.
    delays,
    dist_id = case$dist_id,
    primary_id = case$primary_id,
    param_bounds = list(
      lower = rep(0.01, n_params), upper = rep(50, n_params)
    ),
    primary_param_bounds = list(
      lower = rep(0, n_primary), upper = rep(10, n_primary)
    ),
    priors = list(location = rep(1, n_params), scale = rep(1, n_params)),
    primary_priors = list(
      location = rep(0.1, n_primary), scale = rep(1, n_primary)
    ),
    use_reduce_sum = case$use_reduce_sum,
    truncation_check_multiplier = NULL,
    dist_options = case$dist_options
  )
  init <- list(
    params = as.array(case$params),
    primary_params = as.array(case$primary_params),
    np_pmf = as.array(if (is.null(case$np_pmf)) 1 else case$np_pmf),
    np_alpha = numeric(0), np_sigma = numeric(0), np_eps = numeric(0)
  )
  # The likelihood is the log density less its value with all counts 0
  # nolint start: object_usage_linter.
  log_prob <- stan_model_log_prob(pcens_test_model, stan_data, init)
  stan_data$interval_n[] <- 0L
  prior <- stan_model_log_prob(pcens_test_model, stan_data, init)
  lpmf_params <- if (is.null(case$np_pmf)) {
    case$params
  } else {
    c(case$dist_options$boundaries, case$np_pmf)
  }
  per_row <- mapply(
    function(d, d_upper, pwindow, L, D) {
      primarycensored_lpmf(
        d, case$dist_id, lpmf_params, pwindow, d_upper, L, D,
        case$primary_id, case$primary_params
      )
    },
    stan_data$d, stan_data$d_upper, stan_data$pwindow, stan_data$L,
    stan_data$D
  )
  # nolint end
  testthat::expect_true(is.finite(log_prob), info = info)
  testthat::expect_equal(
    log_prob - prior, sum(stan_data$n * per_row),
    tolerance = 1e-10, info = info
  )
}

test_that("pcens_model likelihood matches summed primarycensored_lpmf", {
  delays <- simulate_delays(200)
  # Analytical cases only: the numerical integration gives slightly
  # different values with autodiff parameters than in R, and is checked
  # against primarycensored_lpmf() above
  cases <- list(
    list(
      dist_id = 1L, primary_id = 1L, params = c(1.3, 0.6),
      primary_params = numeric(0), use_reduce_sum = FALSE
    ),
    list(
      dist_id = 2L, primary_id = 1L, params = c(2, 0.5),
      primary_params = numeric(0), use_reduce_sum = TRUE
    ),
    list(
      dist_id = 3L, primary_id = 1L, params = c(1.5, 5),
      primary_params = numeric(0), use_reduce_sum = FALSE
    )
  )
  for (case in cases) {
    expect_matches_per_row(delays, case)
  }
})

test_that("pcens_model likelihood matches summed primarycensored_lpmf for a
  non-parametric delay", {
  delays <- data.frame(
    delay = c(2, 3, 2, 3), delay_upper = c(3, 4, 3, 5), n = c(5, 3, 2, 1),
    pwindow = 1, relative_obs_time = c(5, 5, 6, 6)
  )
  expect_matches_per_row(delays, list(
    dist_id = 26L, primary_id = 1L, params = numeric(0),
    primary_params = numeric(0), use_reduce_sum = FALSE,
    dist_options = list(K = 6, boundaries = 0:6),
    np_pmf = c(0.1, 0.2, 0.3, 0.2, 0.1, 0.1)
  ))
})
