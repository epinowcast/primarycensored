# Runs CmdStan's gradient test for `model` at one point and returns the
# model and finite-difference gradients (on the unconstrained scale), plus
# flags for the two ways initialisation can fail.
#
# Uses `$diagnose()` so cmdstanr handles paths and the runtime environment
# on every platform. CmdStan exits with an error when any finite-difference
# error exceeds `error`, so it is set high here and the comparison is left
# to the tests. A failed initialisation still errors, and is reported
# through the flags, read from the captured CmdStan output.
#
# `epsilon` is the finite-difference step. Where the target is large, as
# deep in a tail, rounding in the target is about its ulp over `epsilon`,
# so a larger step than CmdStan's default of 1e-6 gives a more accurate
# finite difference.
stan_gradient_at <- function(model, data, init, epsilon = 1e-6) {
  fit <- NULL
  out <- utils::capture.output(
    fit <- tryCatch( # nolint: implicit_assignment_linter.
      model$diagnose(
        data = data, init = list(init), error = 1e10, epsilon = epsilon
      ),
      error = function(e) NULL
    )
  )
  grads <- if (is.null(fit)) NULL else fit$gradients()
  list(
    rejected = any(grepl("Rejecting initial value", out, fixed = TRUE)),
    gradient_not_finite = any(grepl(
      "Gradient evaluated at the initial value", out,
      fixed = TRUE
    )),
    gradient = if (is.null(grads)) numeric(0) else grads$model,
    finite_diff = if (is.null(grads)) numeric(0) else grads$finite_diff
  )
}

# Returns the log density at `init`. Not named stan_log_prob(), which
# helper-stan-cpp.R defines for models that need the C++ header.
stan_model_log_prob <- function(model, data, init) {
  fit <- suppressMessages(suppressWarnings(model$sample(
    data = data, init = list(init), chains = 1, iter_sampling = 1,
    fixed_param = TRUE, refresh = 0, show_messages = FALSE
  )))
  fit$init_model_methods(verbose = FALSE)
  fit$log_prob(fit$unconstrain_variables(init))
}

# Checks the syntax of the Stan file at `path` without compiling it, with
# cmdstanr before and from 1.0.0.
stan_check_syntax <- function(path) {
  if (utils::packageVersion("cmdstanr") >= "1.0.0") {
    check <- utils::getFromNamespace("check_syntax_stan_file", "cmdstanr")
    return(check(path, quiet = TRUE))
  }
  cmdstanr::cmdstan_model(path, compile = FALSE)$check_syntax(quiet = TRUE)
}
