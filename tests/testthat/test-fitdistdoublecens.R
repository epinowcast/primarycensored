# fmt: skip file
# Skip tests if fitdistrplus is not installed
if (!requireNamespace("fitdistrplus", quietly = TRUE)) {
  skip("Package 'fitdistrplus' is required for these tests")
}

test_that("fitdistdoublecens works correctly with column names", {
  # Set seed for reproducibility
  set.seed(123)

  # Define true distribution parameters
  n <- 1000
  shape <- 1.77
  rate <- 0.44

  # Generate samples
  samples <- rprimarycensored(
    n,
    rgamma,
    shape = shape,
    rate = rate,
    pwindow = 1,
    swindow = 1,
    D = 8
  )

  # Create data frame with column names
  delay_data <- data.frame(
    left = samples,
    right = samples + 1,
    pwindow = rep(1, n),
    D = rep(8, n)
  )

  # Fit the model using fitdistdoublecens
  fit <- fitdistdoublecens(
    delay_data,
    distr = "gamma",
    start = list(shape = 1, rate = 1)
  )

  # Check that the function returns a fitdist object
  expect_s3_class(fit, "fitdist")

  # Check that the estimated parameters are close to the true values
  expect_equal(unname(fit$estimate["shape"]), shape, tolerance = 0.2)
  expect_equal(unname(fit$estimate["rate"]), rate, tolerance = 0.2)

  # Check that the log-likelihood is not NA or -Inf
  expect_false(is.na(fit$loglik))
  expect_false(is.infinite(fit$loglik))

  # Check that the AIC and BIC are calculated
  expect_false(is.na(fit$aic))
  expect_false(is.na(fit$bic))
})

test_that("fitdistdoublecens fits gamma with a (shape, scale) start", {
  # Covers the (shape, scale) parameterisation of gamma: the fit uses the
  set.seed(1)
  n <- 1000
  shape <- 4
  scale <- 1.5
  samples <- rprimarycensored(
    n,
    rgamma,
    shape = shape,
    scale = scale,
    pwindow = 1,
    swindow = 1,
    D = 15
  )
  delay_data <- data.frame(
    left = samples,
    right = samples + 1,
    pwindow = 1,
    L = 0,
    D = 15
  )

  fit <- fitdistdoublecens(
    delay_data,
    distr = "gamma",
    start = list(shape = 4, scale = 1.5)
  )

  expect_s3_class(fit, "fitdist")
  expect_named(fit$estimate, c("shape", "scale"))
  expect_identical(colnames(fit$vcov), c("shape", "scale"))
  expect_identical(rownames(fit$vcov), c("shape", "scale"))
  expect_equal(unname(fit$estimate["shape"]), shape, tolerance = 0.2)
  expect_equal(unname(fit$estimate["scale"]), scale, tolerance = 0.2)
})

test_that("fitdistdoublecens accepts parameters fixed via fix.arg", {
  set.seed(1)
  n <- 1000
  shape <- 4
  scale <- 1.5
  samples <- rprimarycensored(
    n,
    rgamma,
    shape = shape,
    scale = scale,
    pwindow = 1,
    swindow = 1,
    D = 15
  )
  delay_data <- data.frame(
    left = samples,
    right = samples + 1,
    pwindow = 1,
    D = 15
  )

  fit <- fitdistdoublecens(
    delay_data,
    distr = "gamma",
    start = list(shape = 2),
    fix.arg = list(scale = scale)
  )

  expect_s3_class(fit, "fitdist")
  expect_named(fit$estimate, "shape")
  expect_identical(fit$fix.arg, list(scale = scale))
  expect_equal(unname(fit$estimate["shape"]), shape, tolerance = 0.2)

  # fitdistrplus also accepts fix.arg as a function of the data.
  fit_fun <- fitdistdoublecens(
    delay_data,
    distr = "gamma",
    start = list(shape = 2),
    fix.arg = function(x) list(scale = scale)
  )
  expect_named(fit_fun$estimate, "shape")
  expect_identical(fit_fun$fix.arg, list(scale = scale))
  expect_identical(fit_fun$estimate, fit$estimate)
})

test_that(".build_pcens_closures reads parameter names when start is NULL", {
  # Parametric path: when `start` is NULL the closure builder reads the
  # formals of the d<distr> function instead. (fitdistdoublecens always
  # forwards `start` to fitdistrplus which insists on it for our synthetic
  # `pcens_dist`, so this fallback only matters when the helper is invoked
  # directly.)
  closures <- .build_pcens_closures(
    pdist          = pgamma,
    ddist          = dgamma,
    params         = NULL,
    dprimary       = stats::dunif,
    primary_args   = list(),
    pprimary       = stats::punif,
    vector_param   = NULL,
    fit_penalty    = NULL,
    prior          = NULL,
    N              = 10,
    start          = NULL
  )
  expect_type(closures$dpcens_dist, "closure")
  # Closure formals carry the parameter names from `dgamma` (minus x, log).
  expect_true(all(c("shape", "rate") %in% names(formals(closures$dpcens_dist))))
})

test_that("fitdistdoublecens reports a missing D column before using it", {
  expect_error(
    fitdistdoublecens(
      data.frame(left = 1:3, right = 2:4, pwindow = 1),
      distr = "gamma", start = list(shape = 1, rate = 1)
    ),
    "Missing required columns: D"
  )
})

test_that("fitdistdoublecens handles errors correctly", {
  # Test with missing columns
  expect_error(
    fitdistdoublecens(
      data.frame(x = 1:10), # Missing required columns
      distr = "gamma"
    ),
    "Missing required columns"
  )

  # Test with non-existent distribution
  expect_error(
    fitdistdoublecens(
      data.frame(
        left = 1:10,
        right = 2:11,
        pwindow = rep(1, 10),
        D = rep(10, 10)
      ),
      distr = "nonexistent_dist"
    )
  )

  # Test with observations below L
  expect_error(
    fitdistdoublecens(
      data.frame(
        left = 0:9,
        right = 1:10,
        pwindow = rep(1, 10),
        L = rep(2, 10),
        D = rep(15, 10)
      ),
      distr = "gamma",
      start = list(shape = 1, rate = 1)
    ),
    "Observations must be >= L"
  )

  # Test with L >= D
  expect_error(
    fitdistdoublecens(
      data.frame(
        left = 1:10,
        right = 2:11,
        pwindow = rep(1, 10),
        L = rep(10, 10),
        D = rep(10, 10)
      ),
      distr = "gamma",
      start = list(shape = 1, rate = 1)
    ),
    "L must be less than D"
  )
})

test_that("fitdistdoublecens works with different distributions", {
  set.seed(123)
  n <- 1000

  # Test with normal distribution. `fitdistdoublecens()` treats a missing
  # `L` column as `L = -Inf`, so the sampler uses the default upper-only
  # truncation as well.
  true_mean <- 5
  true_sd <- 2
  samples <- rprimarycensored(
    n,
    rnorm,
    mean = true_mean,
    sd = true_sd,
    pwindow = 2,
    swindow = 2,
    D = 10
  )

  delay_data <- data.frame(
    left = samples,
    right = samples + 2,
    pwindow = rep(2, n),
    D = rep(10, n)
  )

  fit_norm <- fitdistdoublecens(
    delay_data,
    distr = "norm",
    start = list(mean = 0, sd = 1)
  )

  expect_s3_class(fit_norm, "fitdist")
  expect_equal(unname(fit_norm$estimate["mean"]), true_mean, tolerance = 0.2)
  expect_equal(unname(fit_norm$estimate["sd"]), true_sd, tolerance = 0.2)
})

test_that("fitdistdoublecens works with mixed secondary windows", {
  set.seed(456)
  n <- 1000

  # True parameters for gamma distribution
  true_shape <- 3
  true_rate <- 0.5

  # Generate samples with mixed secondary windows
  generate_sample <- function(pwindow, swindow, obs_time) {
    rpcens(
      1,
      rgamma,
      shape = true_shape,
      rate = true_rate,
      pwindow = pwindow,
      swindow = swindow,
      D = obs_time
    )
  }

  pwindows <- rep(1, n)
  swindows <- sample(c(1, 2), n, replace = TRUE)
  obs_times <- rep(10, n)

  samples <- mapply(generate_sample, pwindows, swindows, obs_times)

  delay_data <- data.frame(
    left = samples,
    right = samples + swindows,
    pwindow = pwindows,
    D = obs_times
  )

  fit_gamma <- fitdistdoublecens(
    delay_data,
    distr = "gamma",
    start = list(shape = 2, rate = 1)
  )

  expect_s3_class(fit_gamma, "fitdist")
  expect_equal(unname(fit_gamma$estimate["shape"]), true_shape, tolerance = 0.3)
  expect_equal(unname(fit_gamma$estimate["rate"]), true_rate, tolerance = 0.2)
})

test_that("fitdistdoublecens works with mixed D and primary windows", {
  set.seed(789)
  n <- 1000

  # True parameters for gamma distribution
  true_shape <- 2.5
  true_rate <- 0.6

  # Generate samples with mixed D and primary windows
  generate_sample <- function(pwindow, swindow, obs_time) {
    rpcens(
      1,
      rgamma,
      shape = true_shape,
      rate = true_rate,
      pwindow = pwindow,
      swindow = swindow,
      D = obs_time
    )
  }

  # Create mixed pwindows and D values
  pwindows <- sample(c(1, 2), n, replace = TRUE)
  swindows <- rep(1, n)
  obs_times <- sample(c(8, 12), n, replace = TRUE)

  samples <- mapply(generate_sample, pwindows, swindows, obs_times)

  delay_data <- data.frame(
    left = samples,
    right = samples + swindows,
    pwindow = pwindows,
    D = obs_times
  )

  fit_gamma <- fitdistdoublecens(
    delay_data,
    distr = "gamma",
    start = list(shape = 2, rate = 1)
  )

  expect_s3_class(fit_gamma, "fitdist")
  expect_equal(unname(fit_gamma$estimate["shape"]), true_shape, tolerance = 0.3)
  expect_equal(unname(fit_gamma$estimate["rate"]), true_rate, tolerance = 0.3)
})

test_that("fitdistdoublecens works with custom column names", {
  set.seed(123)
  n <- 1000
  shape <- 1.77
  rate <- 0.44

  samples <- rprimarycensored(
    n,
    rgamma,
    shape = shape,
    rate = rate,
    pwindow = 1,
    swindow = 1,
    D = 8
  )

  # Create data frame with custom column names
  delay_data <- data.frame(
    lower_bound = samples,
    upper_bound = samples + 1,
    primary_window = rep(1, n),
    truncation_time = rep(8, n)
  )

  fit <- fitdistdoublecens(
    delay_data,
    distr = "gamma",
    start = list(shape = 1, rate = 1),
    left = "lower_bound",
    right = "upper_bound",
    pwindow = "primary_window",
    D = "truncation_time"
  )

  expect_s3_class(fit, "fitdist")
  expect_equal(unname(fit$estimate["shape"]), shape, tolerance = 0.2)
  expect_equal(unname(fit$estimate["rate"]), rate, tolerance = 0.2)
})

test_that("fitdistdoublecens handles additional columns correctly", {
  set.seed(123)
  n <- 1000
  shape <- 1.77
  rate <- 0.44

  samples <- rprimarycensored(
    n,
    rgamma,
    shape = shape,
    rate = rate,
    pwindow = 1,
    swindow = 1,
    D = 8
  )

  # Create data frame with extra columns that should be ignored
  delay_data <- data.frame(
    left = samples,
    right = samples + 1,
    pwindow = rep(1, n),
    D = rep(8, n),
    extra_column = rep("extra", n),
    another_extra = seq_len(n),
    metadata = rep(TRUE, n),
    stringsAsFactors = FALSE
  )

  # Should work without error despite extra columns
  fit <- fitdistdoublecens(
    delay_data,
    distr = "gamma",
    start = list(shape = 1, rate = 1)
  )

  expect_s3_class(fit, "fitdist")
  expect_equal(unname(fit$estimate["shape"]), shape, tolerance = 0.2)
  expect_equal(unname(fit$estimate["rate"]), rate, tolerance = 0.2)
})

test_that("fitdistdoublecens handles additional columns with custom names", {
  set.seed(123)
  n <- 1000
  shape <- 1.77
  rate <- 0.44

  samples <- rprimarycensored(
    n,
    rgamma,
    shape = shape,
    rate = rate,
    pwindow = 1,
    swindow = 1,
    D = 8
  )

  # Create data frame with custom column names AND extra columns
  delay_data <- data.frame(
    lower_bound = samples,
    upper_bound = samples + 1,
    primary_window = rep(1, n),
    truncation_time = rep(8, n),
    spurious_data = runif(n),
    id = seq_len(n),
    notes = rep("test", n),
    stringsAsFactors = FALSE
  )

  fit <- fitdistdoublecens(
    delay_data,
    distr = "gamma",
    start = list(shape = 1, rate = 1),
    left = "lower_bound",
    right = "upper_bound",
    pwindow = "primary_window",
    D = "truncation_time"
  )

  expect_s3_class(fit, "fitdist")
  expect_equal(unname(fit$estimate["shape"]), shape, tolerance = 0.2)
  expect_equal(unname(fit$estimate["rate"]), rate, tolerance = 0.2)
})

test_that("fitdistdoublecens handles truncation_check_multiplier correctly", {
  set.seed(123)
  n <- 100
  shape <- 1.77
  rate <- 0.44

  samples <- rprimarycensored(
    n,
    rgamma,
    shape = shape,
    rate = rate,
    pwindow = 1,
    swindow = 1,
    D = 100 # Very large D
  )

  delay_data <- data.frame(
    left = samples,
    right = samples + 1,
    pwindow = rep(1, n),
    D = rep(100, n)
  )

  # Should show a message about large D
  expect_message(
    fitdistdoublecens(
      delay_data,
      distr = "gamma",
      start = list(shape = 1, rate = 1),
      truncation_check_multiplier = 2
    ),
    "truncation time D"
  )

  # Should not show a message when check is disabled
  expect_no_message(
    fitdistdoublecens(
      delay_data,
      distr = "gamma",
      start = list(shape = 1, rate = 1),
      truncation_check_multiplier = NULL
    )
  )
})

test_that(
  "fitdistdoublecens throws error when required packages are not installed",
  {
    # Create dummy data
    dummy_data <- data.frame(
      left = 1:5,
      right = 2:6,
      pwindow = rep(1, 5),
      D = rep(10, 5)
    )

    # Test for fitdistrplus
    with_mocked_bindings(
      expect_error(
        fitdistdoublecens(dummy_data, "norm"),
        "Package 'fitdistrplus' is required but not installed for this",
        fixed = TRUE
      ),
      requireNamespace = function(pkg, ...) {
        if (pkg == "fitdistrplus") {
          return(FALSE)
        }
        TRUE
      },
      .package = "base"
    )

    # Test for withr
    with_mocked_bindings(
      expect_error(
        fitdistdoublecens(dummy_data, "norm"),
        "Package 'withr' is required but not installed for this function.",
        fixed = TRUE
      ),
      requireNamespace = function(pkg, ...) {
        if (pkg == "withr") {
          return(FALSE)
        }
        TRUE
      },
      .package = "base"
    )

    # Test when both packages are missing
    with_mocked_bindings(
      expect_error(
        fitdistdoublecens(dummy_data, "norm"),
        "Package 'fitdistrplus' is required but not installed",
        fixed = TRUE
      ),
      requireNamespace = function(...) FALSE,
      .package = "base"
    )
  }
)

# ---- non-parametric tests --------------------------------------------------

test_that("fitdistdoublecens discretestep: recovers approximate PMF", {
  skip_if_not(
    exists("pdiscretestep"),
    message = "pdiscretestep not yet available"
  )
  set.seed(101)
  true_pmf <- c(0.1, 0.3, 0.4, 0.15, 0.05)
  K <- 5L
  # D = K + 1 keeps the rightmost bin observable with swindow = 1; the
  # `right > D` boundary case is exercised separately below.
  D_val <- K + 1L
  n <- 800

  samples <- rprimarycensored(
    n, rdiscretestep,
    boundaries = 0:K, pmf = true_pmf,
    pwindow = 1, swindow = 1, D = D_val
  )

  step_data <- data.frame(
    left = samples,
    right = samples + 1,
    pwindow = rep(1, n),
    D = rep(D_val, n)
  )

  start <- as.list(stats::setNames(rep(1 / K, K - 1L), paste0("p", 1:(K - 1))))
  fit <- fitdistdoublecens(
    step_data,
    distr = "discretestep",
    start = start,
    boundaries = 0:K,
    truncation_check_multiplier = NULL
  )

  expect_s3_class(fit, "fitdist")
  expect_false(is.na(fit$loglik))
  expect_false(is.infinite(fit$loglik))

  # Reconstruct full PMF from estimated free parameters
  p_free <- unname(fit$estimate)
  p_last <- 1 - sum(p_free)
  est_pmf <- c(p_free, p_last)

  expect_equal(sum(est_pmf), 1, tolerance = 1e-6)
  expect_true(all(est_pmf >= -0.01)) # allow tiny numeric noise
  expect_equal(est_pmf, true_pmf, tolerance = 0.1)
})

test_that(
  "fitdistdoublecens discretehazard: produces valid PMF close to truth",
  {
    skip_if_not(
      exists("pdiscretestep"),
      message = "pdiscretestep not yet available"
    )
    set.seed(303)
    true_pmf <- c(0.1, 0.3, 0.4, 0.15, 0.05)
    K <- 5L
    D_val <- K + 1L
    n <- 800

    samples <- rprimarycensored(
      n, rdiscretestep,
      boundaries = 0:K, pmf = true_pmf,
      pwindow = 1, swindow = 1, D = D_val
    )

    haz_data <- data.frame(
      left = samples,
      right = samples + 1,
      pwindow = rep(1, n),
      D = rep(D_val, n)
    )

    haz_start <- discretehazard_start(K, log_sigma = log(0.5))
    fit <- fitdistdoublecens(
      haz_data,
      distr = "discretehazard",
      start = haz_start,
      boundaries = 0:K,
      truncation_check_multiplier = NULL
    )

    expect_s3_class(fit, "fitdist")
    expect_false(is.na(fit$loglik))
    expect_false(is.infinite(fit$loglik))

    # Reconstruct PMF from estimated parameters
    est <- fit$estimate
    alpha_val <- est[["alpha"]]
    log_sigma_val <- est[["log_sigma"]]
    eps_vals <- unname(est[grep("^eps_", names(est))])
    sigma <- exp(log_sigma_val)
    logit_h <- alpha_val + sigma * cumsum(c(0, eps_vals))
    h <- 1 / (1 + exp(-logit_h))
    h[K] <- 1
    est_pmf <- hazards_to_pmf(h)

    expect_equal(sum(est_pmf), 1, tolerance = 1e-6)
    expect_true(all(est_pmf >= 0))
    expect_equal(est_pmf, true_pmf, tolerance = 0.1)
  }
)

test_that(
  "fitdistdoublecens discretehazard re: produces valid PMF close to truth",
  {
    skip_if_not(
      exists("pdiscretestep"),
      message = "pdiscretestep not yet available"
    )
    set.seed(404)
    true_pmf <- c(0.1, 0.3, 0.4, 0.15, 0.05)
    K <- 5L
    D_val <- K + 1L
    n <- 800

    samples <- rprimarycensored(
      n, rdiscretestep,
      boundaries = 0:K, pmf = true_pmf,
      pwindow = 1, swindow = 1, D = D_val
    )

    haz_data <- data.frame(
      left = samples,
      right = samples + 1,
      pwindow = rep(1, n),
      D = rep(D_val, n)
    )

    haz_start <- discretehazard_start(K, log_sigma = log(0.5))
    fit <- fitdistdoublecens(
      haz_data,
      distr = "discretehazard",
      hazard_model = "re",
      start = haz_start,
      boundaries = 0:K,
      truncation_check_multiplier = NULL
    )

    expect_s3_class(fit, "fitdist")
    expect_false(is.na(fit$loglik))
    expect_false(is.infinite(fit$loglik))

    # Reconstruct PMF from estimated parameters using the IID transform.
    est <- fit$estimate
    alpha_val <- est[["alpha"]]
    log_sigma_val <- est[["log_sigma"]]
    eps_vals <- unname(est[grep("^eps_", names(est))])
    sigma <- exp(log_sigma_val)
    logit_h <- alpha_val + sigma * c(0, eps_vals)
    h <- 1 / (1 + exp(-logit_h))
    h[K] <- 1
    est_pmf <- hazards_to_pmf(h)

    expect_equal(sum(est_pmf), 1, tolerance = 1e-6)
    expect_true(all(est_pmf >= 0))
    expect_equal(est_pmf, true_pmf, tolerance = 0.15)
  }
)

test_that("fitdistdoublecens discretehazard defaults to hazard_model = 'rw'", {
  skip_if_not(
    exists("pdiscretestep"),
    message = "pdiscretestep not yet available"
  )
  set.seed(505)
  true_pmf <- c(0.2, 0.5, 0.3)
  K <- 3L
  D_val <- K + 1L
  n <- 200
  samples <- rprimarycensored(
    n, rdiscretestep,
    boundaries = 0:K, pmf = true_pmf,
    pwindow = 1, swindow = 1, D = D_val
  )
  haz_data <- data.frame(
    left = samples,
    right = samples + 1,
    pwindow = rep(1, n),
    D = rep(D_val, n)
  )
  haz_start <- discretehazard_start(K, log_sigma = log(0.5))
  fit_default <- suppressWarnings(fitdistdoublecens(
    haz_data,
    distr = "discretehazard",
    start = haz_start,
    boundaries = 0:K,
    truncation_check_multiplier = NULL
  ))
  fit_rw <- suppressWarnings(fitdistdoublecens(
    haz_data,
    distr = "discretehazard",
    hazard_model = "rw",
    start = haz_start,
    boundaries = 0:K,
    truncation_check_multiplier = NULL
  ))
  expect_identical(unname(fit_default$estimate), unname(fit_rw$estimate))
})

test_that(
  "fitdistdoublecens discretestep: error when start is missing",
  {
    skip_if_not(
      exists("pdiscretestep"),
      message = "pdiscretestep not yet available"
    )
    dummy <- data.frame(
      left = 1:5,
      right = 2:6,
      pwindow = rep(1, 5),
      D = rep(6, 5)
    )
    expect_error(
      fitdistdoublecens(
        dummy,
        distr = "discretestep",
        truncation_check_multiplier = NULL
      ),
      "`start` must be supplied"
    )
  }
)

test_that("fitdistdoublecens discretehazard: error when start is missing", {
  skip_if_not(
    exists("pdiscretestep"),
    message = "pdiscretestep not yet available"
  )
  dummy <- data.frame(
    left = 1:5,
    right = 2:6,
    pwindow = rep(1, 5),
    D = rep(6, 5)
  )
  expect_error(
    fitdistdoublecens(dummy, distr = "discretehazard"),
    "`start` must be supplied"
  )
})

test_that(
  "fitdistdoublecens discretestep: structural zeros in PMF",
  {
    skip_if_not(
      exists("pdiscretestep"),
      message = "pdiscretestep not yet available"
    )
    set.seed(404)
    # PMF with a zero bin
    true_pmf <- c(0.0, 0.5, 0.5)
    K <- 3L
    D_val <- K + 1L
    n <- 500

    samples <- rprimarycensored(
      n, rdiscretestep,
      boundaries = 0:K, pmf = true_pmf,
      pwindow = 1, swindow = 1, D = D_val
    )

    step_data <- data.frame(
      left = samples,
      right = samples + 1,
      pwindow = rep(1, n),
      D = rep(D_val, n)
    )

    par_names <- paste0("p", 1:(K - 1))
    start <- as.list(stats::setNames(rep(1 / K, K - 1L), par_names))
    # Should complete without error
    fit <- fitdistdoublecens(
      step_data,
      distr = "discretestep",
      start = start,
      boundaries = 0:K,
      truncation_check_multiplier = NULL
    )
    expect_s3_class(fit, "fitdist")
    p_free <- unname(fit$estimate)
    p_last <- 1 - sum(p_free)
    est_pmf <- c(p_free, p_last)
    expect_equal(sum(est_pmf), 1, tolerance = 1e-6)
    # The first bin is a structural zero in `true_pmf`; check the
    # optimiser actually pushes the corresponding free parameter close
    # to zero rather than just returning a feasible PMF.
    expect_lt(est_pmf[1], 0.05)
  }
)

test_that("fitdistdoublecens discretehazard: prior argument changes penalty", {
  skip_if_not(
    exists("pdiscretestep"),
    message = "pdiscretestep not yet available"
  )
  set.seed(606)
  true_pmf <- c(0.2, 0.5, 0.3)
  K <- 3L
  D_val <- K + 1L
  n <- 200
  samples <- rprimarycensored(
    n, rdiscretestep,
    boundaries = 0:K, pmf = true_pmf,
    pwindow = 1, swindow = 1, D = D_val
  )
  haz_data <- data.frame(
    left = samples,
    right = samples + 1,
    pwindow = rep(1, n),
    D = rep(D_val, n)
  )
  haz_start <- discretehazard_start(K, log_sigma = log(0.5))
  fit_default <- suppressWarnings(fitdistdoublecens(
    haz_data,
    distr = "discretehazard",
    start = haz_start,
    boundaries = 0:K,
    truncation_check_multiplier = NULL
  ))
  fit_tight <- suppressWarnings(fitdistdoublecens(
    haz_data,
    distr = "discretehazard",
    start = haz_start,
    boundaries = 0:K,
    prior = list(
      alpha = list(mean = 0, sd = 0.1),
      log_sigma = list(mean = 0, sd = 0.05)
    ),
    truncation_check_multiplier = NULL
  ))
  expect_false(
    isTRUE(all.equal(
      unname(fit_default$estimate), unname(fit_tight$estimate)
    ))
  )
})

test_that(
  "fitdistdoublecens accepts deprecated dprimary_args with a warning",
  {
    set.seed(123)
    n <- 200
    samples <- rprimarycensored(
      n, rgamma,
      shape = 2, rate = 1,
      pwindow = 1, swindow = 1, D = 8
    )
    delay_data <- data.frame(
      left = samples,
      right = samples + 1,
      pwindow = rep(1, n),
      D = rep(8, n)
    )
    lifecycle::expect_deprecated(
      fitdistdoublecens(
        delay_data,
        distr = "gamma",
        start = list(shape = 1, rate = 1),
        dprimary_args = list()
      )
    )
  }
)

test_that(
  "fitdistdoublecens accepts right > D without erroring",
  {
    skip_if_not(
      exists("pdiscretestep"),
      message = "pdiscretestep not yet available"
    )
    set.seed(707)
    true_pmf <- c(0.1, 0.3, 0.4, 0.15, 0.05)
    K <- 5L
    D_val <- K
    n <- 800
    # swindow = 2 ensures `right > D` for samples at the rightmost
    # observable bins (e.g. sample = 4 gives right = 6 > D = 5). Pre-fix
    # this would have errored with "Upper truncation point is greater than
    # D"; the relaxation now clips internally and the fit completes.
    samples <- rprimarycensored(
      n, rdiscretestep,
      boundaries = 0:K, pmf = true_pmf,
      pwindow = 1, swindow = 2, D = D_val
    )
    step_data <- data.frame(
      left = samples,
      right = samples + 2,
      pwindow = rep(1, n),
      D = rep(D_val, n)
    )
    # Confirm the boundary case is actually present in the data.
    expect_true(any(step_data$right > step_data$D))

    start <- as.list(stats::setNames(
      rep(1 / K, K - 1L), paste0("p", seq_len(K - 1L))
    ))
    fit <- fitdistdoublecens(
      step_data,
      distr = "discretestep",
      start = start,
      boundaries = 0:K,
      truncation_check_multiplier = NULL
    )
    expect_s3_class(fit, "fitdist")
    expect_false(is.na(fit$loglik))
    expect_false(is.infinite(fit$loglik))
    p_free <- unname(fit$estimate)
    est_pmf <- c(p_free, 1 - sum(p_free))
    expect_equal(sum(est_pmf), 1, tolerance = 1e-6)
    # Mass identifiability is limited under swindow = 2 with D = K (only
    # even sample values are observed), so we tolerate moderate departure
    # while confirming the fit is well-behaved on every bin.
    expect_true(all(est_pmf >= -0.01))
    expect_true(all(est_pmf <= 1.01))
  }
)

test_that(
  "fitdistdoublecens rejects left > D",
  {
    skip_if_not(
      exists("pdiscretestep"),
      message = "pdiscretestep not yet available"
    )
    set.seed(123)
    K <- 5L
    D_val <- K
    n <- 50
    # Construct a data frame with a single offending row where left > D.
    samples <- rep(2L, n)
    bad_data <- data.frame(
      left = c(samples, D_val + 1L),
      right = c(samples + 1L, D_val + 2L),
      pwindow = rep(1, n + 1L),
      D = rep(D_val, n + 1L)
    )
    start <- as.list(stats::setNames(
      rep(1 / K, K - 1L), paste0("p", seq_len(K - 1L))
    ))
    expect_error(
      fitdistdoublecens(
        bad_data,
        distr = "discretestep",
        start = start,
        boundaries = 0:K,
        truncation_check_multiplier = NULL
      ),
      "Upper truncation point is greater than D"
    )
    # left == D is also rejected (degenerate observation).
    boundary_data <- bad_data
    boundary_data$left[n + 1L] <- D_val
    boundary_data$right[n + 1L] <- D_val + 1L
    expect_error(
      fitdistdoublecens(
        boundary_data,
        distr = "discretestep",
        start = start,
        boundaries = 0:K,
        truncation_check_multiplier = NULL
      ),
      "Upper truncation point is greater than D"
    )
  }
)

test_that(
  "fitdistdoublecens discretestep: recovers PMF under mixed windows",
  {
    skip_if_not(
      exists("pdiscretestep"),
      message = "pdiscretestep not yet available"
    )
    set.seed(404)
    true_pmf <- c(0.05, 0.20, 0.35, 0.20, 0.10, 0.05, 0.03, 0.02)
    K <- 8L
    n <- 1500
    boundaries <- 0:K

    pwindows <- sample(c(1, 2), n, replace = TRUE)
    swindows <- sample(c(1, 2), n, replace = TRUE)
    obs_times <- sample(c(K + 1L, K + 2L), n, replace = TRUE)

    samples <- mapply(
      function(pw, sw, ot) {
        rprimarycensored(
          1, rdiscretestep,
          boundaries = boundaries, pmf = true_pmf,
          pwindow = pw, swindow = sw, D = ot
        )
      },
      pwindows, swindows, obs_times
    )

    # `right > D` is now allowed (e.g. samples + 2 may exceed obs_times);
    # fitdistdoublecens internally clips the upper end at D.
    step_data <- data.frame(
      left    = samples,
      right   = samples + swindows,
      pwindow = pwindows,
      D       = obs_times
    )

    start <- as.list(stats::setNames(
      rep(1 / K, K - 1L), paste0("p", seq_len(K - 1L))
    ))
    fit <- fitdistdoublecens(
      step_data,
      distr = "discretestep",
      start = start,
      boundaries = boundaries,
      truncation_check_multiplier = NULL
    )

    p_free <- unname(fit$estimate)
    est_pmf <- c(p_free, 1 - sum(p_free))
    expect_equal(sum(est_pmf), 1, tolerance = 1e-6)
    # Mixed windows + 1500 obs: the recovered PMF should be within
    # ~0.05 absolute on every bin
    expect_lt(max(abs(est_pmf - true_pmf)), 0.05)
  }
)

test_that("fitdistdoublecens loglik matches per-row dprimarycensored", {
  skip_if_not_installed("fitdistrplus")
  skip_if_not_installed("withr")
  set.seed(3)
  samples <- rprimarycensored(
    500, rgamma,
    shape = 2.5, scale = 2, pwindow = 1, swindow = 1, D = 25
  )
  dat <- data.frame(
    left = floor(samples), right = floor(samples) + 1,
    pwindow = 1, D = 25
  )
  fit <- suppressMessages(fitdistdoublecens(
    dat, "gamma",
    start = list(shape = 2, scale = 2), truncation_check_multiplier = NULL
  ))
  # Reference log-likelihood computed one row at a time
  est <- as.list(fit$estimate)
  expected <- sum(vapply(seq_len(nrow(dat)), function(i) {
    log(do.call(
      dprimarycensored,
      c(list(dat$left[i], pgamma, pwindow = 1, swindow = 1, D = 25), est)
    ))
  }, numeric(1)))
  expect_equal(fit$loglik, expected, tolerance = 1e-8)
})

test_that(".dpcens gives NaN for delays outside the truncation limits", {
  one <- data.frame(swindow = 1, pwindow = 1, L = 2, D = 10)
  dens <- function(x, params) {
    .dpcens(x, params, pgamma, dunif, list(), shape = 2, rate = 1)
  }
  # Short vectors, as probed by fitdistrplus
  expect_identical(dens(c(0, 1, 5, 12), one), rep(NaN, 4))
  expect_true(all(is.finite(dens(c(2, 5, 9, 9.5), one))))
  # Full-length vectors, below L and at or above D
  three <- one[rep(1, 3), ]
  expect_identical(dens(c(1, 5, 6), three), rep(NaN, 3))
  expect_identical(dens(c(2, 5, 10), three), rep(NaN, 3))
  expect_true(all(is.finite(dens(c(2, 5, 9), three))))
})

test_that(".dpcens gives no messages when secondary intervals pass D", {
  params <- data.frame(swindow = 2, pwindow = 1, L = 0, D = 5)
  x <- c(1, 3, 4)
  dens <- function(x, params) {
    .dpcens(x, params, pgamma, dunif, list(), shape = 2, rate = 1)
  }
  expect_no_message(dens(x, params[rep(1, 3), ]))
  full <- dens(x, params[rep(1, 3), ])
  expect_true(all(is.finite(full)))
  # Short vectors, as probed by fitdistrplus
  expect_no_message(dens(x[1:2], params))
  short <- dens(x[1:2], params)
  expect_identical(short, full[1:2])
})
