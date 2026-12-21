skip_on_cran()

test_that("pcd_cmdstan_model throws error when cmdstanr is not installed", {
  with_mocked_bindings(
    expect_error(
      pcd_cmdstan_model(),
      "Package 'cmdstanr' is required but not installed for this function"
    ),
    requireNamespace = function(...) FALSE,
    .package = "base"
  )
})

skip_if_not_installed("cmdstanr")
skip_if_not_installed("dplyr")

test_that("pcd_cmdstan_model creates a valid CmdStanModel object", {
  model <- suppressMessages(suppressWarnings(pcd_cmdstan_model()))
  expect_s3_class(model, "CmdStanModel")
})

test_that("pcd_cmdstan_model handles custom include paths", {
  custom_path <- tempdir()
  model <- suppressMessages(suppressWarnings(pcd_cmdstan_model(
    include_paths = c(custom_path, pcd_stan_path()),
    force_recompile = TRUE
  )))
  expect_true(
    normalizePath(custom_path) %in% normalizePath(model$include_paths())
  )
})

test_that("pcd_cmdstan_model recovers true values for simple lognormal data", {
  # Simulate data
  set.seed(123)
  n <- 2000
  true_meanlog <- 1.5
  true_sdlog <- 0.5

  simulated_delays <- rprimarycensored(
    n = n,
    rdist = rlnorm,
    meanlog = true_meanlog,
    sdlog = true_sdlog,
    pwindow = 1,
    D = 10
  )

  simulated_data <- data.frame(
    delay = simulated_delays,
    delay_upper = simulated_delays + 1,
    pwindow = 1,
    relative_obs_time = 10
  )

  delay_counts <- simulated_data |>
    dplyr::summarise(
      n = dplyr::n(),
      .by = c(pwindow, relative_obs_time, delay, delay_upper)
    )

  # Prepare data for Stan
  stan_data <- pcd_as_stan_data(
    delay_counts,
    dist_id = 1, # Lognormal
    primary_id = 1, # Uniform
    param_bounds = list(lower = c(-Inf, 0), upper = c(Inf, Inf)),
    primary_param_bounds = list(lower = numeric(0), upper = numeric(0)),
    priors = list(location = c(0, 1), scale = c(1, 1)),
    primary_priors = list(location = numeric(0), scale = numeric(0))
  )

  # Fit model
  model <- suppressMessages(suppressWarnings(pcd_cmdstan_model()))
  fit <- suppressMessages(suppressWarnings(model$sample(
    data = stan_data,
    # Own output_dir per fit: same-seed fits can otherwise reuse CSV names.
    output_dir = withr::local_tempdir(),
    seed = 123,
    # Inits far in the upper tail have steep gradients that can take a chain
    # to very large sdlog, where the lognormal gradient is inaccurate
    init = 0.5,
    chains = 4,
    parallel_chains = 4,
    refresh = 0,
    show_messages = FALSE,
    iter_warmup = 500
  )))

  # Extract posterior
  posterior <- fit$draws(c("params[1]", "params[2]"), format = "df")

  # Check mean estimates
  expect_equal(mean(posterior$`params[1]`), true_meanlog, tolerance = 0.05)
  expect_equal(mean(posterior$`params[2]`), true_sdlog, tolerance = 0.05)

  # Check credible intervals
  ci_meanlog <- quantile(posterior$`params[1]`, c(0.05, 0.95))
  ci_sdlog <- quantile(posterior$`params[2]`, c(0.05, 0.95))

  expect_gt(true_meanlog, ci_meanlog[1])
  expect_lt(true_meanlog, ci_meanlog[2])
  expect_gt(true_sdlog, ci_sdlog[1])
  expect_lt(true_sdlog, ci_sdlog[2])
})

test_that(
  "pcd_cmdstan_model recovers true values for complex gamma data with
   censoring",
  {
    # Simulate data
    set.seed(456)
    n <- 2000
    true_shape <- 2
    true_rate <- 0.5

    simulated_delays <- rprimarycensored(
      n = n,
      rdist = rgamma,
      shape = true_shape,
      rate = true_rate,
      pwindow = 2,
      D = 8,
      rprimary = rexpgrowth,
      rprimary_args = list(r = 0.1)
    )

    simulated_data <- data.frame(
      delay = simulated_delays,
      delay_upper = simulated_delays + 1,
      n = 1,
      pwindow = 2,
      relative_obs_time = 8
    )

    delay_counts <- simulated_data |>
      dplyr::summarise(
        n = dplyr::n(),
        .by = c(pwindow, relative_obs_time, delay, delay_upper)
      )

    # Prepare data for Stan
    stan_data <- pcd_as_stan_data(
      delay_counts,
      dist_id = 2, # Gamma
      primary_id = 2, # Exponential growth
      param_bounds = list(lower = c(0, 0), upper = c(Inf, Inf)),
      primary_param_bounds = list(lower = 0, upper = Inf),
      priors = list(location = c(2, 1), scale = c(0.5, 0.5)),
      primary_priors = list(location = 0.1, scale = 0.1)
    )

    # Fit model
    model <- suppressMessages(suppressWarnings(pcd_cmdstan_model()))
    fit <- suppressMessages(suppressWarnings(model$sample(
      data = stan_data,
      output_dir = withr::local_tempdir(),
      seed = 456,
      chains = 2,
      parallel_chains = 2,
      refresh = 0,
      show_messages = FALSE
    )))

    # Extract posterior
    posterior <- fit$draws(
      c("params[1]", "params[2]", "primary_params[1]"),
      format = "df"
    )

    # Check mean estimates
    expect_equal(mean(posterior$`params[1]`), true_shape, tolerance = 0.1)
    expect_equal(mean(posterior$`params[2]`), true_rate, tolerance = 0.1)
    expect_equal(mean(posterior$`primary_params[1]`), 0.1, tolerance = 0.1)

    # Check credible intervals
    ci_shape <- quantile(posterior$`params[1]`, c(0.05, 0.95))
    ci_rate <- quantile(posterior$`params[2]`, c(0.05, 0.95))
    ci_growth <- quantile(posterior$`primary_params[1]`, c(0.05, 0.95))

    expect_gt(true_shape, ci_shape[1])
    expect_lt(true_shape, ci_shape[2])
    expect_gt(true_rate, ci_rate[1])
    expect_lt(true_rate, ci_rate[2])
    expect_gt(0.1, ci_growth[1])
    expect_lt(0.1, ci_growth[2])
  }
)

test_that(
  "pcd_cmdstan_model works with within-chain parallelization",
  {
    # Simulate simple data
    set.seed(789)
    n <- 2000
    true_meanlog <- 1.6
    true_sdlog <- 0.5

    simulated_delays <- rprimarycensored(
      n = n,
      rdist = rlnorm,
      meanlog = true_meanlog,
      sdlog = true_sdlog,
      pwindow = 1,
      D = 8
    )

    simulated_data <- data.frame(
      delay = simulated_delays,
      delay_upper = simulated_delays + 1,
      n = 1,
      pwindow = 1,
      relative_obs_time = 8
    )

    delay_counts <- simulated_data |>
      dplyr::summarise(
        n = dplyr::n(),
        .by = c(pwindow, relative_obs_time, delay, delay_upper)
      )

    # Prepare data for Stan
    stan_data <- pcd_as_stan_data(
      delay_counts,
      dist_id = 1, # Lognormal
      primary_id = 1, # Uniform
      param_bounds = list(lower = c(-Inf, 0), upper = c(Inf, Inf)),
      primary_param_bounds = list(lower = numeric(0), upper = numeric(0)),
      priors = list(location = c(1, 0.5), scale = c(1, 1)),
      primary_priors = list(location = numeric(0), scale = numeric(0)),
      use_reduce_sum = TRUE
    )

    # Fit model with within-chain parallelization
    model_parallel <- suppressMessages(suppressWarnings(
      pcd_cmdstan_model(cpp_options = list(stan_threads = TRUE))
    ))
    fit <- suppressMessages(suppressWarnings(model_parallel$sample(
      data = stan_data,
      output_dir = withr::local_tempdir(),
      seed = 789,
      chains = 2,
      parallel_chains = 1,
      threads_per_chain = 2,
      refresh = 0,
      show_messages = FALSE
    )))

    # Extract posterior
    posterior <- fit$draws(c("params[1]", "params[2]"), format = "df")

    # Check mean estimates
    expect_equal(mean(posterior$`params[1]`), true_meanlog, tolerance = 0.05)
    expect_equal(mean(posterior$`params[2]`), true_sdlog, tolerance = 0.05)

    # Check credible intervals
    ci_meanlog <- quantile(posterior$`params[1]`, c(0.05, 0.95))
    ci_sdlog <- quantile(posterior$`params[2]`, c(0.05, 0.95))

    expect_gt(true_meanlog, ci_meanlog[1])
    expect_lt(true_meanlog, ci_meanlog[2])
    expect_gt(true_sdlog, ci_sdlog[1])
    expect_lt(true_sdlog, ci_sdlog[2])
  }
)


test_that(
  "pcd_cmdstan_model recovers parameters with swindow and pwindow of 2",
  {
    # Set seed for reproducibility
    set.seed(123)

    # Generate simulated data with swindow and pwindow of 2
    n_obs <- 1000
    true_meanlog <- 1.5
    true_sdlog <- 0.5
    pwindow <- 2
    swindow <- 2
    D <- 30

    simulated_data <- data.frame(
      delay = rprimarycensored(
        n = n_obs,
        rdist = rlnorm,
        meanlog = true_meanlog,
        sdlog = true_sdlog,
        pwindow = pwindow,
        swindow = swindow,
        D = D
      ),
      n = 1
    )
    simulated_data$delay_upper <- simulated_data$delay + swindow
    simulated_data$pwindow <- pwindow
    simulated_data$relative_obs_time <- D

    delay_counts <- simulated_data |>
      dplyr::summarise(
        n = dplyr::n(),
        .by = c(pwindow, relative_obs_time, delay, delay_upper)
      )

    # Prepare data for Stan
    stan_data <- pcd_as_stan_data(
      delay_counts,
      dist_id = 1, # Lognormal
      primary_id = 1, # Uniform
      param_bounds = list(lower = c(-Inf, 0), upper = c(Inf, Inf)),
      primary_param_bounds = list(lower = numeric(0), upper = numeric(0)),
      priors = list(location = c(0, 1), scale = c(1, 1)),
      primary_priors = list(location = numeric(0), scale = numeric(0))
    )

    # Fit model
    model <- suppressMessages(suppressWarnings(pcd_cmdstan_model()))
    fit <- suppressMessages(suppressWarnings(model$sample(
      data = stan_data,
      output_dir = withr::local_tempdir(),
      seed = 456,
      chains = 2,
      parallel_chains = 2,
      refresh = 0,
      show_messages = FALSE
    )))

    # Extract posterior summaries
    summary <- fit$summary()

    # Check if true parameters are within 95% credible intervals
    expect_lt(summary$q5[summary$variable == "params[1]"], true_meanlog)
    expect_gt(summary$q95[summary$variable == "params[1]"], true_meanlog)
    expect_lt(summary$q5[summary$variable == "params[2]"], true_sdlog)
    expect_gt(summary$q95[summary$variable == "params[2]"], true_sdlog)

    # Check if posterior means are close to true values
    expect_equal(
      summary$mean[summary$variable == "params[1]"],
      true_meanlog,
      tolerance = 0.1
    )
    expect_equal(
      summary$mean[summary$variable == "params[2]"],
      true_sdlog,
      tolerance = 0.1
    )
  }
)

test_that("pcd_cmdstan_model recovers true values with no bound on D", {
  # Simulate data
  set.seed(123)
  n <- 2000
  true_meanlog <- 1.5
  true_sdlog <- 0.5

  simulated_delays <- rprimarycensored(
    n = n,
    rdist = rlnorm,
    meanlog = true_meanlog,
    sdlog = true_sdlog,
    pwindow = 1,
    D = Inf
  )

  simulated_data <- data.frame(
    delay = simulated_delays,
    delay_upper = simulated_delays + 1,
    pwindow = 1,
    relative_obs_time = Inf
  )

  delay_counts <- simulated_data |>
    dplyr::summarise(
      n = dplyr::n(),
      .by = c(pwindow, relative_obs_time, delay, delay_upper)
    )

  # Prepare data for Stan
  stan_data <- pcd_as_stan_data(
    delay_counts,
    dist_id = 1, # Lognormal
    primary_id = 1, # Uniform
    param_bounds = list(lower = c(-Inf, 0), upper = c(Inf, Inf)),
    primary_param_bounds = list(lower = numeric(0), upper = numeric(0)),
    priors = list(location = c(0, 1), scale = c(1, 1)),
    primary_priors = list(location = numeric(0), scale = numeric(0))
  )

  # Fit model
  model <- suppressMessages(suppressWarnings(pcd_cmdstan_model()))
  fit <- suppressMessages(suppressWarnings(model$sample(
    data = stan_data,
    output_dir = withr::local_tempdir(),
    seed = 123,
    chains = 2,
    parallel_chains = 2,
    refresh = 0,
    show_messages = FALSE,
    iter_warmup = 500
  )))

  # Extract posterior
  posterior <- fit$draws(c("params[1]", "params[2]"), format = "df")

  # Check mean estimates
  expect_equal(mean(posterior$`params[1]`), true_meanlog, tolerance = 0.05)
  expect_equal(mean(posterior$`params[2]`), true_sdlog, tolerance = 0.05)

  # Check credible intervals
  ci_meanlog <- quantile(posterior$`params[1]`, c(0.05, 0.95))
  ci_sdlog <- quantile(posterior$`params[2]`, c(0.05, 0.95))

  expect_gt(true_meanlog, ci_meanlog[1])
  expect_lt(true_meanlog, ci_meanlog[2])
  expect_gt(true_sdlog, ci_sdlog[1])
  expect_lt(true_sdlog, ci_sdlog[2])
})

test_that(
  "pcd_cmdstan_model fits non-parametric delays via the package model",
  {
    set.seed(2024)
    K <- 4
    boundaries <- 0:K
    true_pmf <- c(0.1, 0.4, 0.3, 0.2)
    delays <- rpcens(
      300,
      rdiscretestep,
      boundaries = boundaries, pmf = true_pmf,
      pwindow = 1, swindow = 1, D = K
    )
    delay_data <- data.frame(
      delay = delays,
      delay_upper = delays + 1,
      pwindow = 1,
      relative_obs_time = K
    )
    # Drop delay = 1 to avoid log(0) on the lower edge of the analytic step
    # CDF (tracked as a follow-up to the convolution semantics).
    delay_data <- delay_data[delay_data$delay > 1, ]
    delay_counts <- delay_data |>
      dplyr::summarise(
        n = dplyr::n(),
        .by = c(pwindow, relative_obs_time, delay, delay_upper)
      )

    empty_bounds <- list(lower = numeric(0), upper = numeric(0))
    empty_priors <- list(location = numeric(0), scale = numeric(0))
    np_opts <- list(K = K, boundaries = boundaries)
    model <- suppressMessages(suppressWarnings(pcd_cmdstan_model()))
    # Each row picks the np family by dist_id and exercises the fit.
    np_specs <- list(
      list(dist_id = 26L, seed = 1, weight_var = "np_pmf"),
      list(dist_id = 27L, seed = 2, weight_var = "np_weights"),
      list(dist_id = 28L, seed = 3, weight_var = "np_weights")
    )
    for (spec in np_specs) {
      stan_data <- pcd_as_stan_data(
        delay_counts,
        dist_id = spec$dist_id, primary_id = 1,
        param_bounds = empty_bounds,
        primary_param_bounds = empty_bounds,
        priors = empty_priors, primary_priors = empty_priors,
        dist_options = np_opts
      )
      expect_identical(stan_data$dist_id, spec$dist_id)
      fit <- suppressMessages(suppressWarnings(model$sample(
        data = stan_data, seed = spec$seed, chains = 1,
        output_dir = withr::local_tempdir(),
        iter_warmup = 200, iter_sampling = 200,
        refresh = 0, show_messages = FALSE
      )))
      s <- fit$summary(
        variables = paste0(spec$weight_var, "[", seq_len(K), "]")
      )
      expect_identical(nrow(s), as.integer(K))
      expect_true(all(is.finite(s$mean)),
                  info = sprintf("dist_id %d", spec$dist_id))
    }
  }
)

test_that(
  "pcd_cmdstan_model recovers true values for a signed-support delay
   (normal) with negative observed delays",
  {
    set.seed(789)
    n <- 2000
    true_mean <- 1
    true_sd <- 2

    simulated_delays <- rprimarycensored(
      n = n,
      rdist = rnorm,
      mean = true_mean,
      sd = true_sd,
      pwindow = 1,
      L = -5,
      D = 8
    )

    simulated_data <- data.frame(
      delay = simulated_delays,
      delay_upper = simulated_delays + 1,
      pwindow = 1,
      start_relative_obs_time = -5,
      relative_obs_time = 8
    )

    delay_counts <- simulated_data |>
      dplyr::summarise(
        n = dplyr::n(),
        .by = c(
          pwindow, start_relative_obs_time, relative_obs_time,
          delay, delay_upper
        )
      )

    stan_data <- pcd_as_stan_data(
      delay_counts,
      dist_id = pcd_stan_dist_id("normal", "delay"),
      primary_id = 1,
      param_bounds = list(lower = c(-Inf, 0.01), upper = c(Inf, Inf)),
      primary_param_bounds = list(lower = numeric(0), upper = numeric(0)),
      priors = list(location = c(0, 0), scale = c(5, 2.5)),
      primary_priors = list(location = numeric(0), scale = numeric(0))
    )

    model <- suppressMessages(suppressWarnings(pcd_cmdstan_model()))
    fit <- suppressMessages(suppressWarnings(model$sample(
      data = stan_data,
      output_dir = withr::local_tempdir(),
      seed = 789,
      chains = 2,
      parallel_chains = 2,
      refresh = 0,
      show_messages = FALSE,
      iter_warmup = 500,
      iter_sampling = 500
    )))

    posterior <- fit$draws(c("params[1]", "params[2]"), format = "df")

    expect_equal(mean(posterior$`params[1]`), true_mean, tolerance = 0.1)
    expect_equal(mean(posterior$`params[2]`), true_sd, tolerance = 0.1)

    ci_mean <- quantile(posterior$`params[1]`, c(0.05, 0.95))
    ci_sd <- quantile(posterior$`params[2]`, c(0.05, 0.95))

    expect_gt(true_mean, ci_mean[1])
    expect_lt(true_mean, ci_mean[2])
    expect_gt(true_sd, ci_sd[1])
    expect_lt(true_sd, ci_sd[2])
  }
)

test_that(
  "pcd_cmdstan_model recovers true values for a normal delay with an
   exponentially tilted primary and negative observed delays",
  {
    set.seed(321)
    n <- 2000
    true_mean <- 1
    true_sd <- 2
    true_r <- 0.3

    simulated_delays <- rprimarycensored(
      n = n,
      rdist = rnorm,
      mean = true_mean,
      sd = true_sd,
      pwindow = 2,
      L = -5,
      D = 8,
      rprimary = rexpgrowth,
      rprimary_args = list(r = true_r)
    )

    simulated_data <- data.frame(
      delay = simulated_delays,
      delay_upper = simulated_delays + 1,
      pwindow = 2,
      start_relative_obs_time = -5,
      relative_obs_time = 8
    )

    delay_counts <- simulated_data |>
      dplyr::summarise(
        n = dplyr::n(),
        .by = c(
          pwindow, start_relative_obs_time, relative_obs_time,
          delay, delay_upper
        )
      )

    # The normal with an exponentially tilted primary has an analytical
    # solution, so this fit uses it with the vectorised shared terms. The
    # delay mean and the tilt are confounded, so the tilt has an informative
    # prior as in the gamma fit above.
    stan_data <- pcd_as_stan_data(
      delay_counts,
      dist_id = pcd_stan_dist_id("normal", "delay"),
      primary_id = pcd_stan_dist_id("expgrowth", "primary"),
      param_bounds = list(lower = c(-Inf, 0.01), upper = c(Inf, Inf)),
      primary_param_bounds = list(lower = -Inf, upper = Inf),
      priors = list(location = c(0, 0), scale = c(5, 2.5)),
      primary_priors = list(location = 0.3, scale = 0.1)
    )

    model <- suppressMessages(suppressWarnings(pcd_cmdstan_model()))
    fit <- suppressMessages(suppressWarnings(model$sample(
      data = stan_data,
      seed = 321,
      chains = 2,
      parallel_chains = 2,
      refresh = 0,
      show_messages = FALSE,
      iter_warmup = 500,
      iter_sampling = 500
    )))

    posterior <- fit$draws(
      c("params[1]", "params[2]", "primary_params[1]"),
      format = "df"
    )

    expect_equal(mean(posterior$`params[1]`), true_mean, tolerance = 0.1)
    expect_equal(mean(posterior$`params[2]`), true_sd, tolerance = 0.1)

    ci_mean <- quantile(posterior$`params[1]`, c(0.05, 0.95))
    ci_sd <- quantile(posterior$`params[2]`, c(0.05, 0.95))
    ci_r <- quantile(posterior$`primary_params[1]`, c(0.05, 0.95))

    expect_gt(true_mean, ci_mean[1])
    expect_lt(true_mean, ci_mean[2])
    expect_gt(true_sd, ci_sd[1])
    expect_lt(true_sd, ci_sd[2])
    expect_gt(true_r, ci_r[1])
    expect_lt(true_r, ci_r[2])
  }
)

test_that(
  "pcd_cmdstan_model recovers true values for a gamma delay with a truncated
   logistic primary",
  {
    set.seed(654)
    n <- 2000
    true_shape <- 2
    true_rate <- 0.5
    true_location <- 4
    true_scale <- 0.6

    simulated_delays <- rprimarycensored(
      n = n,
      rdist = rgamma,
      shape = true_shape,
      rate = true_rate,
      pwindow = 2,
      D = 10,
      rprimary = rtlogis,
      rprimary_args = list(location = true_location, scale = true_scale)
    )

    simulated_data <- data.frame(
      delay = simulated_delays,
      delay_upper = simulated_delays + 1,
      pwindow = 2,
      relative_obs_time = 10
    )

    delay_counts <- simulated_data |>
      dplyr::summarise(
        n = dplyr::n(),
        .by = c(pwindow, relative_obs_time, delay, delay_upper)
      )

    # A location after the window has an analytical solution for a gamma
    # delay, with the vectorised shared terms. The delay and the primary are
    # confounded, so the primary has informative priors.
    stan_data <- pcd_as_stan_data(
      delay_counts,
      dist_id = pcd_stan_dist_id("gamma", "delay"),
      primary_id = pcd_stan_dist_id("tlogis", "primary"),
      param_bounds = list(lower = c(0, 0), upper = c(Inf, Inf)),
      primary_param_bounds = list(lower = c(2.5, 0.1), upper = c(Inf, Inf)),
      priors = list(location = c(2, 1), scale = c(0.5, 0.5)),
      primary_priors = list(location = c(4, 0.6), scale = c(0.3, 0.1))
    )

    model <- suppressMessages(suppressWarnings(pcd_cmdstan_model()))
    fit <- suppressMessages(suppressWarnings(model$sample(
      data = stan_data,
      seed = 654,
      chains = 2,
      parallel_chains = 2,
      refresh = 0,
      show_messages = FALSE,
      iter_warmup = 500,
      iter_sampling = 500
    )))

    posterior <- fit$draws(
      c("params[1]", "params[2]", "primary_params[1]", "primary_params[2]"),
      format = "df"
    )

    expect_equal(mean(posterior$`params[1]`), true_shape, tolerance = 0.15)
    expect_equal(mean(posterior$`params[2]`), true_rate, tolerance = 0.15)
    ci_shape <- quantile(posterior$`params[1]`, c(0.05, 0.95))
    ci_rate <- quantile(posterior$`params[2]`, c(0.05, 0.95))
    expect_gt(true_shape, ci_shape[1])
    expect_lt(true_shape, ci_shape[2])
    expect_gt(true_rate, ci_rate[1])
    expect_lt(true_rate, ci_rate[2])
  }
)
