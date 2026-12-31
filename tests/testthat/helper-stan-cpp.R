# Helpers for testing the C++ versions of Stan functions (see
# pcd_stan_header()) against their Stan bodies.

# Compiles the Stan program `code`, with the C++ header `user_header` if it
# is given. Models are shared by every test file of a session. The file name
# is a hash of the code and of all the C++ files beside the header, so
# cmdstanr reuses a model until one of them changes. `code` holds the text of
# the Stan functions, so it changes with their files.
compile_test_model <- function(code, user_header = NULL) {
  testthat::skip_if_not_installed("cmdstanr")
  testthat::skip_if(
    is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE))
  )
  headers <- character(0)
  if (!is.null(user_header)) {
    headers <- list.files(
      dirname(user_header),
      pattern = "[.]hpp$", recursive = TRUE, full.names = TRUE
    )
  }
  # write_stan_file() only leaves an unchanged file alone if it gets lines
  path <- suppressWarnings(cmdstanr::write_stan_file(
    unlist(strsplit(code, "\n", fixed = TRUE)),
    dir = file.path(tempdir(), "pcdtestmodels"),
    hash_salt = toString(tools::md5sum(headers))
  ))
  model_args <- list(path)
  model_args$user_header <- user_header
  suppressMessages(suppressWarnings(
    do.call(cmdstanr::cmdstan_model, model_args)
  ))
}

# Compiles `model_code` (a model without a functions block) with the Stan
# bodies (`stan`), and with the C++ functions declared and the header
# included (`cpp`). Returns a named list of CmdStanModel objects.
compile_cpp_and_stan <- function(model_code) {
  build <- function(cpp) {
    # nolint next: object_usage_linter.
    functions <- pcd_load_stan_functions(wrap_in_block = TRUE, cpp = cpp)
    compile_test_model(
      paste0(functions, "\n", model_code),
      if (cpp) pcd_stan_header() # nolint: object_usage_linter.
    )
  }
  list(stan = build(FALSE), cpp = build(TRUE))
}

# Code for a probe model. Its parameters are on the unconstrained scale, so
# there is no Jacobian term: theta holds the delay parameters, the first on
# the identity scale for the lognormal (1) and normal (18) and the others on
# the log scale, then the primary parameters. `out_code` fills
# `vector[N] out` from `dist_id`, `params`, `primary_id`, `primary_params`
# and the data declared in `data_code`. The target is the weighted sum of the
# finite elements of `out`, and `out` is also a generated quantity.
cpp_probe_code <- function(data_code, out_code) {
  paste0(
    "data {\n  int dist_id;\n  int n_params;\n  int primary_id;\n",
    "  int n_primary;\n  int N;\n", data_code, "\n  vector[N] w;\n}\n",
    "parameters {\n  vector[n_params + n_primary] theta;\n}\n",
    "transformed parameters {\n  array[n_params] real params;\n",
    "  for (j in 1:n_params) {\n",
    "    params[j] = (dist_id == 1 || dist_id == 18) && j == 1 ? theta[j]\n",
    "      : exp(theta[j]);\n  }\n",
    "  array[n_primary] real primary_params = to_array_1d(\n",
    "    theta[(n_params + 1):(n_params + n_primary)]\n  );\n}\n",
    "model {\n  vector[N] out;\n", out_code, "\n",
    "  for (i in 1:N) {\n",
    "    if (!is_inf(out[i]) && !is_nan(out[i])) {\n",
    "      target += w[i] * out[i];\n    }\n  }\n}\n",
    "generated quantities {\n  vector[N] out;\n", out_code, "\n}\n"
  )
}

# Unconstrained parameters of the probe models.
cpp_probe_theta <- function(dist_id, params, primary_params) {
  location <- seq_along(params) == 1L & dist_id %in% c(1L, 18L)
  c(ifelse(location, params, log(abs(params))), primary_params)
}

# Expects the C++ and Stan values of `out` to match, including which are
# infinite or NaN. `theta` is the unconstrained parameter vector of the
# probe model.
expect_cpp_values_match <- function(models, data, theta, info) {
  init <- list(theta = theta)
  stan <- stan_gq(models$stan, data, init, "out")
  cpp <- stan_gq(models$cpp, data, init, "out")
  testthat::expect_identical(is.nan(cpp), is.nan(stan), info = info)
  testthat::expect_identical(
    is.infinite(cpp) & !is.nan(cpp), is.infinite(stan) & !is.nan(stan),
    info = info
  )
  finite <- is.finite(stan)
  # The C++ tilt transforms sum their series in a different order from Stan,
  # and the tilted direct form cancels for small tilts
  tol <- if (data$primary_id == 2L) 1e-10 else 1e-13
  testthat::expect_equal(
    cpp[finite], stan[finite],
    tolerance = tol, info = info
  )
}

# Expects the C++ log density and gradient to match Stan's autodiff. The
# weights are positive, so the target does not cancel: far in the lower
# tail each gradient is large, and cancelling weights would turn small
# relative errors into a large relative error of the sum. Below a log CDF
# of about -700 the terms are close to the smallest doubles and both
# gradients are rounding error. A log PMF also uses the log CDF one delay
# below, so elements below -500 get zero weight. With
# `upper_tail = TRUE` (for log PMFs), elements past the mode with a log PMF
# below -10 also get zero weight. There the log PMF is a difference of log
# CDFs close to 0, so small differences in how Stan and the C++ code
# differentiate the special functions are amplified by about 1 / PMF, as
# described in issue 404. The C++ gradient is checked against a 50-digit
# reference there instead. With a uniform primary, elements whose
# cancellation error (see pmf_cancellation_error()) is above 1e-12, the lp
# tolerance, also get zero weight.
expect_cpp_gradient_matches <- function(models, data, theta, info,
                                        upper_tail, model) {
  upars <- list(theta = theta)
  out <- stan_gq(models$stan, data, upars, "out")
  data$w[!is.na(out) & out < -500] <- 0
  if (upper_tail) {
    past_mode <- seq_along(out) > which.max(out)
    data$w[past_mode & out < -10] <- 0
    if (data$primary_id == 1L) {
      err <- pmf_cancellation_error(
        models$stan, data, data$fixed, upars, out
      )
      data$w[is.na(err) | err > 1e-12] <- 0
    }
  }
  stan <- stan_log_prob(models$stan, data, upars)
  cpp <- stan_log_prob(models[[model]], data, upars)
  # As for the values, with the tilt the C++ and Stan sums differ in order.
  # A weighted sum of log CDFs near 0 is small, so it is looser again.
  lp_tol <- if (data$primary_id == 2L) 1e-9 else 1e-12
  testthat::expect_equal(cpp$lp, stan$lp, tolerance = lp_tol, info = info)
  # Stan's gamma_lcdf() has a shape gradient that is right to about 1e-11,
  # and the Weibull (3) and generalised gamma (5) tilt series can amplify
  # this by up to 1e5. The C++ gradient does not use it.
  series <- data$primary_id == 2L && data$dist_id %in% c(3L, 5L)
  testthat::expect_equal(
    cpp$grad, stan$grad,
    tolerance = if (series) 1e-6 else 1e-8, info = info
  )
}

# Survival function S_T of delay `dist_id` with parameters `params` at
# `at`, which may be a vector.
delay_survival <- function(dist_id, params, at) {
  if (dist_id != 18L) {
    at <- pmax(at, 0)
  }
  switch(as.character(dist_id),
    "1" = stats::plnorm(at, params[1], params[2], lower.tail = FALSE),
    "2" = stats::pgamma(at, params[1], params[2], lower.tail = FALSE),
    "3" = stats::pweibull(at, params[1], params[2], lower.tail = FALSE),
    "4" = stats::pexp(at, params[1], lower.tail = FALSE),
    "5" = stats::pgamma(
      (at / params[2])^params[1], params[3],
      lower.tail = FALSE
    ),
    "13" = stats::pchisq(at, params[1], lower.tail = FALSE),
    "16" = stats::pgamma(params[2] / at, params[1]),
    "18" = stats::pnorm(at, params[1], params[2], lower.tail = FALSE),
    "19" = stats::pgamma(0.5 / at, params[1] / 2),
    "21" = pmin(1, (params[1] / at)^params[2]),
    "22" = stats::pgamma(params[1] * params[2]^2 / 2 / at, params[1] / 2),
    "29" = 1 / (1 + (at / params[1])^params[2])
  )
}

# Rough error of each element of a log PMF probe from rounding alone.
# Each log CDF is (G(d) - G(q)) / pwindow with G(t) = t F_T(t) - M(t).
# Its terms are about t F_T(t), or (t - mu) F_T(t) for the normal, so
# G(d) - G(q) loses about eps * |t| F_T(t) / pwindow to cancellation, in
# Stan and in C++ alike. The log PMF at delay d, and the truncation
# normaliser at L, turn this into an error of that loss divided by the
# PMF without truncation, and by F(D) - F(L). In the light upper tail of
# the normal this is past the tolerances even where the log PMF is above
# -10.
pmf_cancellation_error <- function(model, data, params, upars, out) {
  free <- stan_gq(
    model, utils::modifyList(data, list(L = -Inf, D = Inf)), upars, "out"
  )
  log_norm <- out - free
  log_norm <- stats::median(log_norm[is.finite(log_norm)])
  shift <- if (data$dist_id == 18L) abs(params[1]) else 0
  loss <- function(at) {
    cdf <- 1 - delay_survival(data$dist_id, params, at)
    .Machine$double.eps * pmax(abs(at) + shift, 1) * cdf / data$pwindow
  }
  loss_L <- if (is.finite(data$L)) loss(data$L) else 0
  loss(seq_along(out)) * exp(-free) + loss_L * exp(-log_norm)
}

# Skips unless CmdStan's log_prob method can be run directly. It needs
# CmdStan 2.31 or later, and on Windows the binary needs the TBB library on
# the path, which cmdstanr only sets up for its own runs.
skip_if_no_log_prob <- function() {
  testthat::skip_on_os("windows")
  testthat::skip_if(
    cmdstanr::cmdstan_version(error_on_NA = FALSE) < "2.31"
  )
}

# Runs the program of `model` with `args`, a function of the paths of its data
# and parameter files, and returns its output. Every run has its own
# directory, and a run that fails is an error.
run_test_model <- function(model, data, pars, args) {
  run_dir <- withr::local_tempdir()
  data_file <- file.path(run_dir, "data.json")
  pars_file <- file.path(run_dir, "pars.json")
  out_file <- file.path(run_dir, "out.csv")
  # A 1d array, so one parameter is not written to JSON as a scalar
  pars$theta <- array(pars$theta, dim = length(pars$theta))
  cmdstanr::write_stan_json(data, data_file)
  cmdstanr::write_stan_json(pars, pars_file)
  run_log <- suppressWarnings(system2(
    model$exe_file(),
    c(
      args(pars_file), "data", paste0("file=", data_file),
      "output", paste0("file=", out_file), "sig_figs=18"
    ),
    stdout = TRUE, stderr = TRUE
  ))
  if (!is.null(attr(run_log, "status"))) {
    stop(paste(run_log, collapse = "\n"), call. = FALSE)
  }
  out <- utils::read.csv(out_file, comment.char = "#")
  if (nrow(out) != 1L) {
    stop("The model wrote ", nrow(out), " rows, not 1", call. = FALSE)
  }
  out
}

# Log density and its gradient at parameters `upars` (a named list with
# `theta`), from CmdStan's log_prob method at full precision. The probe
# models have only unconstrained parameters, so these are on the
# unconstrained scale.
stan_log_prob <- function(model, data, upars) {
  out <- run_test_model(model, data, upars, function(pars_file) {
    c("log_prob", paste0("constrained_params=", pars_file))
  })
  list(lp = out$lp__, grad = unlist(out[1, -1], use.names = FALSE))
}

# Generated quantities named `name` at parameters `init` (a named list with
# `theta`), at full precision. The program is run directly, as the setup of
# $sample() takes far longer than the run. On Windows that needs the TBB
# library on the path, see skip_if_no_log_prob(), so $sample() is used.
stan_gq <- function(model, data, init, name) {
  if (.Platform$OS.type == "windows") {
    init$theta <- array(init$theta, dim = length(init$theta))
    fit <- model$sample(
      data = data, init = list(init), fixed_param = TRUE, chains = 1,
      iter_sampling = 1, sig_figs = 18, refresh = 0, show_messages = FALSE,
      show_exceptions = FALSE
    )
    # Values that are all whole numbers are read as integers
    return(as.numeric(fit$draws(name, format = "draws_matrix")))
  }
  out <- run_test_model(model, data, init, function(pars_file) {
    c(
      "sample", "num_samples=1", "algorithm=fixed_param",
      paste0("init=", pars_file)
    )
  })
  columns <- startsWith(names(out), paste0(name, "."))
  if (!any(columns)) {
    stop("The model has no vector ", name, call. = FALSE)
  }
  as.numeric(unlist(out[1, columns], use.names = FALSE))
}
