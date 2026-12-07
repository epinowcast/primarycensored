#' Fit a distribution to doubly censored data
#'
#' This function wraps the custom approach for fitting distributions to doubly
#' censored data using fitdistrplus and primarycensored. It handles primary
#' censoring (when the primary event time is not known exactly), secondary
#' censoring (when the secondary event time is interval-censored), and
#' truncation (when events are only observed within a delay range \[L, D\]).
#'
#' @details
#' ## How distribution functions are resolved
#'
#' The `distr` argument names a distribution. The function looks up the
#' density and CDF functions by prepending `d` and `p` to the name (e.g.
#' `distr = "gamma"` resolves to `dgamma()` and `pgamma()`). Custom
#' distributions can be used as long as the corresponding `d<distr>()` and
#' `p<distr>()` functions are defined.
#'
#' Parametric distributions are fitted in the parameterisation named by
#' `start`, and the returned estimates and covariance matrix use the same
#' names. For example, gamma can be fitted with either
#' `start = list(shape = , rate = )` or `start = list(shape = , scale = )`.
#' Parameters can be held fixed by passing `fix.arg` to
#' [fitdistrplus::fitdist()] through `...`, either as a named list or as a
#' function of the delays returning one.
#'
#' ## Starting values
#'
#' Without `start`, starting values come from naive delays, the interval
#' midpoints less half the primary window. Gamma, lognormal, exponential,
#' normal and logistic delays use moment matching, and Weibull delays take
#' the shape from the coefficient of variation. Other distributions use the
#' estimates of [fitdistrplus::mledist()] on the naive delays, which fails
#' for distributions fitdistrplus has no default starting values for. Give
#' `start` for those, such as distributions you define yourself.
#'
#' ## Non-parametric distributions
#'
#' Two non-parametric distributions are supported. They share a common
#' fitting machinery: the dist function carries a `vector_param` attribute
#' (`"pmf"` for [pdiscretestep()]/[ddiscretestep()], `"hazards"` for
#' [pdiscretehazard()]/[ddiscretehazard()]) that drives this function to
#' build a closure mapping flat scalar parameters into the underlying
#' vector argument.
#'
#' - `distr = "discretestep"`: free parameters `p1, ..., p_{K-1}` (in
#'   `[0, 1]`); the last bin probability is `1 - sum(p1, ..., p_{K-1})`.
#'   See [pdiscretestep()] for parameterisation details and the soft
#'   simplex penalty applied when probabilities are infeasible.
#' - `distr = "discretehazard"`: free parameters `alpha`, `log_sigma`,
#'   `eps_1, ..., eps_{K-1}`. The hazard form parameterises the same
#'   family of step distributions as `"discretestep"`, but its free
#'   parameters drive either a Gaussian random walk on the logit hazard
#'   (`hazard_model = "rw"`, the default,
#'   `logit(h_i) = alpha + sigma * cumsum(eps)`) or an IID logit
#'   random-effect transform (`hazard_model = "re"`,
#'   `logit(h_i) = alpha + sigma * eps_i` with `eps_i ~ N(0, 1)`). The
#'   smoothing of the random walk regularises the recovered PMF against
#'   over-fitting in sparse data and replaces the simplex constraint
#'   with an unconstrained optimisation; the random-effect variant
#'   models hazards as independent draws around `alpha` rather than a
#'   smoothed trajectory. See [pdiscretehazard()] for full
#'   parameterisation details and the MAP-equivalent prior penalty
#'   applied during fitting; pass `prior` to override the default prior
#'   settings.
#'
#' For non-parametric distributions `K` is implied by `length(start)`:
#' `K = length(start) + 1` for `"discretestep"` and
#' `K = length(start) - 1` for `"discretehazard"`. `start` is therefore
#' required.
#'
#' ## Exact observations
#'
#' Rows with `pwindow = 0` have an exactly known primary event time. Rows
#' with `left == right` have an exactly known secondary event time and
#' contribute a density rather than a probability to the likelihood (see
#' [dprimarycensored()]). Rows of different types can be mixed in one fit,
#' as for the exact, single interval censored and doubly interval censored
#' observations of `coarseDataTools::dic.fit()`. Data with the primary
#' event in \[`EL`, `ER`\] and the secondary event in \[`SL`, `SR`\] map
#' to `left = SL - EL`, `right = SR - EL` and `pwindow = ER - EL`.
#'
#' @param censdata A data frame with columns 'left' and 'right' representing
#'  the lower and upper bounds of the censored observations. Unlike
#'  [fitdistrplus::fitdistcens()] `NA` is not supported for either the
#'  upper or lower bounds. Use `left == right` for an exactly observed
#'  secondary event.
#'
#' @param distr A character string naming the distribution to be fitted.
#'  Special values `"discretestep"` and `"discretehazard"` select the
#'  non-parametric step-distribution fitting; see Details.
#'
#' @param left Column name for lower bound of observed values (default:
#'  "left").
#'
#' @param right Column name for upper bound of observed values (default:
#'  "right").
#'
#' @param pwindow Column name for primary window (default: "pwindow"). Use
#'  a primary window of 0 for an exactly observed primary event.
#'
#' @param L Column name for minimum delay (lower truncation point). For any
#'  finite L the distribution is left-truncated at L; use `L = -Inf` for no
#'  left truncation. This is useful for modelling generation intervals where
#'  day 0 is excluded, particularly when used in renewal models. (default:
#'  "L"). If the column is not present in censdata, L = -Inf is assumed.
#'
#' @param D Column name for maximum delay (upper truncation point). If finite,
#'  the distribution is truncated at D. If set to Inf, no upper truncation is
#'  applied. (default: "D"). Observations whose secondary censoring interval
#'  straddles `D` (`left < D <= right`) are accepted: the upper endpoint is
#'  internally clipped to `D` and the likelihood becomes
#'  `P(X in [left, min(right, D)] | L <= X <= D)`. This is a no-op for the
#'  standard parametric case where `right <= D`. Observations with
#'  `left >= D` are rejected because under truncation at `D` no event with
#'  latent value `>= D` is observable.
#'
#' @inheritParams pprimarycensored
#'
#' @param prior Optional list of prior settings used by the dist function's
#'   `fit_penalty` attribute (currently only `"discretehazard"`). Each
#'   element is itself a list with `mean` and `sd` entries. Defaults are
#'   used for any component not supplied. See [pdiscretehazard()] for
#'   the default values.
#'
#' @param hazard_model One of `"rw"` (default) or `"re"`. Only consulted
#'   when `distr = "discretehazard"`. `"rw"` selects the random-walk
#'   transform `logit(h_i) = alpha + sigma * cumsum(eps)`; `"re"`
#'   selects the IID logit random-effect transform
#'   `logit(h_i) = alpha + sigma * eps_i`. See Details.
#'
#' @param ... Additional arguments to be passed to [fitdistrplus::fitdist()].
#'
#' @param check Logical; if `TRUE` (the default) `pdist` is validated with
#'   [check_pdist()] and `dprimary` with [check_dprimary()]. Neither changes
#'   across a fit, so validation runs on the first likelihood evaluation
#'   only rather than on every one. Set to `FALSE` to skip it entirely.
#'   For non-parametric distributions, `start` is required and determines
#'   the number of bins; pass `boundaries` here to override the
#'   default `0:K` unit-width bins.
#'
#' @param truncation_check_multiplier Numeric multiplier to use for checking
#'   if the truncation time D is appropriate relative to the maximum delay.
#'   Set to NULL to skip the check. Default is 2.
#'
#' @return An object of class "fitdist" as returned by fitdistrplus::fitdist.
#'
#' @export
#' @family modelhelpers
#' @seealso [pdiscretestep()] [pdiscretehazard()]
#' @examplesIf requireNamespace("fitdistrplus", quietly = TRUE)
#' # Example with normal distribution
#' set.seed(123)
#' n <- 1000
#' true_mean <- 5
#' true_sd <- 2
#' pwindow <- 2
#' swindow <- 2
#' D <- 10
#' samples <- rprimarycensored(
#'   n, rnorm,
#'   mean = true_mean, sd = true_sd,
#'   pwindow = pwindow, swindow = swindow, D = D
#' )
#'
#' delay_data <- data.frame(
#'   left = samples,
#'   right = samples + swindow,
#'   pwindow = rep(pwindow, n),
#'   D = rep(D, n)
#' )
#'
#' fit_norm <- fitdistdoublecens(
#'   delay_data,
#'   distr = "norm",
#'   start = list(mean = 0, sd = 1)
#' )
#'
#' summary(fit_norm)
#'
#' \donttest{
#' # Example with discretestep (non-parametric PMF) distribution
#' set.seed(42)
#' true_pmf <- c(0.1, 0.3, 0.4, 0.15, 0.05)
#' step_samples <- rprimarycensored(
#'   500, rdiscretestep,
#'   boundaries = 0:5, pmf = true_pmf,
#'   pwindow = 1, swindow = 1, D = 6
#' )
#' step_data <- data.frame(
#'   left = step_samples,
#'   right = step_samples + 1,
#'   pwindow = rep(1, 500),
#'   D = rep(6, 500)
#' )
#' fit_step <- fitdistdoublecens(
#'   step_data,
#'   distr = "discretestep",
#'   boundaries = 0:5,
#'   start = as.list(setNames(rep(0.2, 4), paste0("p", 1:4)))
#' )
#'
#' # Example with discretehazard (logit-hazard random walk) distribution
#' fit_haz <- fitdistdoublecens(
#'   step_data,
#'   distr = "discretehazard",
#'   boundaries = 0:5,
#'   start = c(
#'     list(alpha = -2, log_sigma = log(0.5)),
#'     as.list(setNames(rep(0, 4), paste0("eps_", 1:4)))
#'   )
#' )
#' }
fitdistdoublecens <- function(
    censdata,
    distr,
    left = "left",
    right = "right",
    pwindow = "pwindow",
    L = "L",
    D = "D",
    dprimary = dunif,
    primary_args = NULL,
    pprimary = NULL,
    dprimary_args = NULL,
    truncation_check_multiplier = 2,
    prior = NULL,
    hazard_model = c("rw", "re"),
    check = TRUE,
    ...) {
  hazard_model <- match.arg(hazard_model)
  if (!requireNamespace("fitdistrplus", quietly = TRUE)) {
    stop(
      "Package 'fitdistrplus' is required but not installed for this function.",
      call. = FALSE
    )
  }
  if (!requireNamespace("withr", quietly = TRUE)) {
    stop(
      "Package 'withr' is required but not installed for this function.",
      call. = FALSE
    )
  }

  primary_args <- .resolve_primary_args(
    primary_args, dprimary_args, "fitdistdoublecens"
  )

  censdata <- .check_fit_data(
    censdata, left, right, pwindow, L, D, truncation_check_multiplier
  )

  pdist_name <- paste0("p", distr)
  ddist_name <- paste0("d", distr)
  pdist <- add_name_attribute(get(pdist_name), pdist_name)
  ddist <- get(ddist_name)

  params <- data.frame(
    swindow = censdata[[right]] - censdata[[left]],
    pwindow = censdata[[pwindow]],
    L = censdata[[L]],
    D = censdata[[D]]
  )
  delays <- censdata[[left]]
  N <- length(delays)

  vector_param <- attr(ddist, "vector_param")
  fit_penalty <- attr(ddist, "fit_penalty")
  param_transform <- attr(ddist, "param_transform")
  fit_bounds <- attr(ddist, "fit_bounds")

  # For the hazard family the transform is selected at fit time from
  # `hazard_model`; for other families it is whatever the dist function
  # carries as a `param_transform` attribute (currently only the simplex
  # transform on the discretestep family).
  if (identical(vector_param, "hazards")) {
    param_transform <- .make_hazard_transform(hazard_model)
  }

  dots <- list(...)

  # Separate any extra distribution-level args (e.g. `boundaries` for the
  # step distribution) from arguments destined for fitdistrplus::fitdist.
  fitdist_arg_names <- c(
    "start", "fix.arg", "lower", "upper", "method", "optim.method",
    "custom.optim", "discrete", "weights", "silent", "calcvcov",
    "checkstartfix", "keepdata", "keepdata.nb", "control"
  )
  pdist_extras <- dots[setdiff(names(dots), fitdist_arg_names)]
  dots <- dots[intersect(names(dots), fitdist_arg_names)]

  # fitdistrplus accepts `fix.arg` as a list or as a function of the data
  # returning one. Either way the fixed names must be arguments of the
  # synthetic density.
  fix_arg <- dots$fix.arg
  if (is.function(fix_arg)) {
    fix_arg <- fix_arg(delays)
  }
  fix_names <- names(fix_arg)

  if (is.null(dots$start) && is.null(vector_param)) {
    # Interval midpoints less the mean primary event time
    naive <- (censdata[[left]] + censdata[[right]]) / 2 -
      censdata[[pwindow]] / 2
    dots$start <- .default_start(naive, distr, fix_names)
  }

  # `pdist` and `dprimary` are fixed across the fit, so validate on the first
  # likelihood evaluation and skip it thereafter. Revalidating on every
  # evaluation costs four extra `pdist` calls each time and advances the RNG
  # stream, which makes seeded runs depend on the number of evaluations.
  validation <- new.env(parent = emptyenv())
  validation$pending <- isTRUE(check)
  check_once <- function() {
    if (!validation$pending) {
      return(FALSE)
    }
    validation$pending <- FALSE
    TRUE
  }

  closures <- .build_pcens_closures(
    pdist = pdist,
    ddist = ddist,
    params = params,
    dprimary = dprimary,
    primary_args = primary_args,
    pprimary = pprimary,
    vector_param = vector_param,
    param_transform = param_transform,
    fit_penalty = fit_penalty,
    prior = prior,
    N = N,
    start = dots$start,
    fix_names = fix_names,
    pdist_extras = pdist_extras,
    check_once = check_once
  )

  # If the dist function carries a `fit_bounds` attribute, use it to fill
  # in any `lower`/`upper` the caller did not supply.
  if (!is.null(fit_bounds)) {
    fb <- fit_bounds(closures$par_names)
    if (is.null(dots$lower)) dots$lower <- fb$lower
    if (is.null(dots$upper)) dots$upper <- fb$upper
  }

  fit_env <- new.env(parent = emptyenv())
  fit_env$delays <- delays
  fit_env$dpcens_dist <- closures$dpcens_dist
  fit_env$ppcens_dist <- closures$ppcens_dist

  fit_args <- c(
    list(delays, distr = "pcens_dist"),
    dots
  )

  withr::with_environment(
    fit_env,
    do.call(fitdistrplus::fitdist, fit_args)
  )
}

#' Check and prepare the data for fitdistdoublecens()
#'
#' Checks that the required columns are present, adds `L = -Inf` when the
#' `L` column is missing, and checks the truncation bounds and, unless
#' `truncation_check_multiplier` is `NULL`, how `D` compares with the
#' observed delays.
#'
#' @inheritParams fitdistdoublecens
#'
#' @return `censdata`, with an `L` column.
#'
#' @keywords internal
.check_fit_data <- function(censdata, left, right, pwindow, L, D,
                            truncation_check_multiplier) {
  required_cols <- c(left, right, pwindow, D)
  missing_cols <- setdiff(required_cols, names(censdata))
  if (length(missing_cols) > 0) {
    stop(
      "Missing required columns: ",
      toString(missing_cols),
      call. = FALSE
    )
  }
  # Handle L column: if not present, default to -Inf (no left truncation).
  if (!L %in% names(censdata)) {
    censdata[[L]] <- -Inf
  }

  .check_truncation_bounds_df(censdata, L, D)
  invalid_obs <- which(censdata[[left]] < censdata[[L]])
  if (length(invalid_obs) > 0) {
    stop(
      "Observations must be >= L. Found ", length(invalid_obs),
      " observation(s) where ", left, " < L. First invalid row: ",
      invalid_obs[1], " (", left, " = ", censdata[[left]][invalid_obs[1]],
      ", L = ", censdata[[L]][invalid_obs[1]], ")",
      call. = FALSE
    )
  }
  invalid_upper <- which(
    is.finite(censdata[[D]]) & censdata[[left]] >= censdata[[D]]
  )
  if (length(invalid_upper) > 0) {
    bad_left <- censdata[[left]][invalid_upper[1]]
    bad_D <- censdata[[D]][invalid_upper[1]]
    stop(
      "Upper truncation point is greater than D. Maximum ", left, " is ",
      max(censdata[[left]][invalid_upper]),
      " and D is ", bad_D,
      ". Under truncation at D no event with latent value >= D is ",
      "observable; resolve this by filtering ", left,
      " to values strictly less than D. Found ", length(invalid_upper),
      " observation(s) where ", left, " >= D; first invalid row: ",
      invalid_upper[1], " (", left, " = ", bad_left,
      ", D = ", bad_D, ").",
      call. = FALSE
    )
  }
  if (!is.null(truncation_check_multiplier)) {
    unique_D <- unique(censdata[[D]])
    for (d in unique_D) {
      delays_subset <- censdata[[left]][censdata[[D]] == d]
      check_truncation(
        delays = delays_subset,
        D = d,
        multiplier = truncation_check_multiplier
      )
    }
  }
  censdata
}

#' Default starting values for a parametric fit
#'
#' Moment matching on the naive delays where it has a closed form (gamma,
#' lognormal, exponential, normal and logistic), and the Weibull shape from
#' the coefficient of variation, `cv^-1.086`. Other distributions use the
#' estimates of [fitdistrplus::mledist()] on the naive delays, which uses
#' the default starting values of fitdistrplus.
#'
#' @param delays Naive delays, such as interval midpoints less the mean
#'   primary event time.
#'
#' @param distr Name of the distribution, as in [fitdistdoublecens()].
#'
#' @param fix_names Names of parameters held fixed, which are left out.
#'
#' @return A named list of starting values.
#'
#' @keywords internal
.default_start <- function(delays, distr, fix_names = NULL) {
  if (distr %in% c("gamma", "lnorm", "weibull", "exp")) {
    # Positive support: floor delays at or below 0
    positive <- delays[delays > 0]
    smallest <- if (length(positive) > 0L) min(positive) / 2 else 0.5
    delays <- pmax(delays, smallest)
  }
  m <- mean(delays)
  v <- stats::var(delays)
  if (!is.finite(v) || v <= 0) {
    v <- max(m^2, 1)
  }
  out <- switch(distr,
    gamma = list(shape = m^2 / v, rate = m / v),
    lnorm = {
      sdlog <- sqrt(log1p(v / m^2))
      list(meanlog = log(m) - sdlog^2 / 2, sdlog = sdlog)
    },
    weibull = {
      shape <- (sqrt(v) / m)^-1.086
      list(shape = shape, scale = m / gamma(1 + 1 / shape))
    },
    exp = list(rate = 1 / m),
    norm = list(mean = m, sd = sqrt(v)),
    logis = list(location = m, scale = sqrt(3 * v) / pi),
    .mledist_start(delays, distr)
  )
  out[setdiff(names(out), fix_names)]
}

#' Starting values from fitdistrplus for other distributions
#'
#' @inheritParams .default_start
#'
#' @return A named list of starting values, the estimates of
#'   [fitdistrplus::mledist()] on `delays`.
#'
#' @keywords internal
.mledist_start <- function(delays, distr) {
  fit_or_null <- function() {
    tryCatch(
      suppressWarnings(fitdistrplus::mledist(delays, distr)),
      error = function(e) NULL
    )
  }
  # mledist() prints its own errors as well as returning them
  # nolint start: implicit_assignment_linter.
  utils::capture.output(fit <- fit_or_null())
  # nolint end
  if (is.null(fit) || !all(is.finite(fit$estimate))) {
    stop(
      "No default starting values for distr = '", distr, "'. ",
      "Supply `start`.",
      call. = FALSE
    )
  }
  as.list(fit$estimate)
}

# Closure builder (`.build_pcens_closures`) lives in
# R/nonparametric_helpers.R alongside the rest of the non-parametric
# machinery. Default `lower`/`upper` bounds are now declared by the
# dist function itself via the `fit_bounds` attribute (see
# `pdiscretestep()` and `pdiscretehazard()`).

# ---- low-level wrappers ----------------------------------------------------

#' Define a fitdistrplus compatible wrapper around dprimarycensored
#' @inheritParams dprimarycensored
#'
#' @param params A data frame with columns 'swindow', 'pwindow', 'L', and 'D'
#' corresponding to the secondary window sizes, primary window sizes, upper
#' truncation times, and lower truncation times for each element in x.
#'
#' @param pcens_cache Optional environment shared across calls with the same
#'   `params`, `pdist` and `dprimary`, as made by [.build_pcens_closures()].
#'   The `pcens` object is built on the first call and kept in it, and later
#'   calls only [update()][update.pcens()] the parameters. `NULL` (the
#'   default) builds it on every call.
#' @keywords internal
.dpcens <- function(
    x,
    params,
    pdist,
    dprimary,
    primary_args,
    pprimary = NULL,
    check = TRUE,
    pcens_cache = NULL,
    ...) {
  # Wrap in `suppressMessages` so the per-call upper-clip notice from
  # pcens_pmf() is not emitted on every fitdistrplus iteration.
  suppressMessages(.pcens_eval(
    function(obj, settings) {
      pcens_pmf(
        obj, x, settings$pwindow,
        swindow = settings$swindow, L = settings$L, D = settings$D
      )
    },
    length(x), params, pdist, dprimary, primary_args, pprimary, check,
    pcens_cache, ...
  ))
}

#' Define a fitdistrplus compatible wrapper around pprimarycensored
#' @inheritParams pprimarycensored
#' @inheritParams .dpcens
#' @keywords internal
.ppcens <- function(q, params, pdist, dprimary, primary_args, pprimary = NULL,
                    check = TRUE, pcens_cache = NULL, ...) {
  .pcens_eval(
    function(obj, settings) {
      .normalise_cdf(obj, q, settings$pwindow, settings$L, settings$D)
    },
    length(q), params, pdist, dprimary, primary_args, pprimary, check,
    pcens_cache, ...
  )
}

#' Evaluate a likelihood term for .dpcens() and .ppcens()
#'
#' Validates `pdist` and `dprimary` if asked, gets the `pcens` object with
#' [.fit_pcens_state()], matches the settings to `n` points and calls `fn`.
#' Any error gives `NaN` at every point, which fitdistrplus treats as an
#' infeasible parameter set.
#'
#' @inheritParams .dpcens
#'
#' @param fn Function of the `pcens` object and a list of settings
#'   (`swindow`, `pwindow`, `L` and `D`) returning the values.
#'
#' @param n Number of points.
#'
#' @return The values of `fn`, or `NaN` at every point on error.
#'
#' @keywords internal
.pcens_eval <- function(fn, n, params, pdist, dprimary, primary_args,
                        pprimary, check, pcens_cache, ...) {
  tryCatch(
    {
      # Validate once for the whole vector. `pdist` and `dprimary` are the
      # same for every observation.
      if (isTRUE(check)) {
        check_pdist(pdist, D = max(params$D), ...)
        for (pw in unique(params$pwindow)) {
          check_dprimary(dprimary, pw, primary_args)
        }
      }
      state <- .fit_pcens_state(
        pcens_cache, pdist, dprimary, primary_args, pprimary, list(...)
      )
      if (n != nrow(params)) {
        # fitdistrplus checks the functions on short test vectors
        params <- .recycle_params(params, n)
      }
      # Constant columns take the faster path for a single value
      fn(state$obj, lapply(params, .shared_value))
    },
    error = function(e) {
      rep(NaN, n)
    }
  )
}

#' Get the pcens object for a likelihood evaluation
#'
#' Builds a `pcens` object with [.build_pcens()], or, when `cache` already
#' holds one, updates its delay parameters with [update()][update.pcens()]
#' and `check = FALSE`.
#'
#' @inheritParams .dpcens
#'
#' @param cache Environment to keep the object in, or `NULL`.
#'
#' @param args Named list of delay distribution parameters.
#'
#' @return An environment with the `pcens` object in `obj`. This is `cache`
#'   when it is not `NULL`.
#'
#' @keywords internal
.fit_pcens_state <- function(cache, pdist, dprimary, primary_args, pprimary,
                             args) {
  if (!is.null(cache) && !is.null(cache$obj)) {
    # Parameter names are fixed across a fit.
    cache$obj <- do.call(
      update, c(list(cache$obj), args, list(check = FALSE))
    )
    return(cache)
  }
  state <- cache
  if (is.null(state)) {
    state <- new.env(parent = emptyenv())
  }
  if (is.null(primary_args)) {
    primary_args <- list()
  }
  state$obj <- .build_pcens(
    pdist, dprimary, primary_args, pprimary, args,
    pwindow = NULL, D = NULL, check = FALSE, n = 1L
  )
  state
}

#' Recycle observation settings to a given length
#'
#' @param params A data frame of per-observation settings.
#'
#' @param n Number of rows to return.
#'
#' @return `params` with its rows recycled or cut to `n` rows.
#'
#' @keywords internal
.recycle_params <- function(params, n) {
  params[rep_len(seq_len(nrow(params)), n), , drop = FALSE]
}

#' Reduce a setting shared by all rows to a single value
#'
#' Lets constant columns take the faster path for a single value in
#' [pcens_pmf()] and [pprimarycensored()].
#'
#' @param setting A setting, of length 1 or one per row.
#'
#' @return `setting`, or its first value when all values are equal.
#'
#' @keywords internal
.shared_value <- function(setting) {
  if (length(setting) > 1L && all(setting == setting[[1L]])) {
    return(setting[[1L]])
  }
  setting
}
