#' Create a CmdStanModel with primarycensored Stan functions
#'
#' This function creates a CmdStanModel object using the Stan model and
#' functions from primarycensored and optionally includes additional
#' user-specified Stan files.
#'
#' @param include_paths Character vector of paths to include for Stan
#'  compilation. Defaults to the result of `pcd_stan_path()`.
#'
#' @param ... Additional arguments passed to cmdstanr::cmdstan_model().
#'
#' @param cpp Logical, whether to use the faster C++ versions of the Stan
#'  functions that have one (see [pcd_stan_header()]). When TRUE, and
#'  `include_paths` contains [pcd_stan_path()], the Stan files are written
#'  to a directory in the session's temporary directory with those functions
#'  declared without a body. That directory replaces [pcd_stan_path()] in
#'  `include_paths`, the header is passed as `user_header` unless one is
#'  given in `...`, and the model is compiled there unless `dir` is given in
#'  `...`. Later calls in the same session reuse the compiled model. Default
#'  is TRUE.
#'
#' @return A CmdStanModel object.
#'
#' @details
#' The underlying Stan model (`pcens_model.stan`) supports various features:
#' - Multiple probability distributions for modeling delays
#' - Primary and secondary censoring
#' - Truncation
#' - Optional use of reduce_sum for improved performance (via
#'   within chain parallelism).
#' - Flexible prior specifications
#' - Optional computation of log-likelihood for model comparison
#'
#' @export
#' @family modelhelpers
#'
#' @examplesIf requireNamespace("cmdstanr", quietly = TRUE)
#' \donttest{
#' if (!is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE))) {
#'   model <- pcd_cmdstan_model()
#'   model
#' }
#' }
pcd_cmdstan_model <- function(
    include_paths = primarycensored::pcd_stan_path(),
    ...,
    cpp = TRUE) {
  if (!requireNamespace("cmdstanr", quietly = TRUE)) {
    stop(
      "Package 'cmdstanr' is required but not installed for this function.",
      call. = FALSE
    )
  }

  pcd_stan_model <- system.file(
    "stan",
    "pcens_model.stan",
    package = "primarycensored"
  )

  model_args <- list(pcd_stan_model, include_paths = include_paths, ...)
  stan_path <- primarycensored::pcd_stan_path()
  is_stan_path <- normalizePath(include_paths, mustWork = FALSE) ==
    normalizePath(stan_path, mustWork = FALSE)
  if (cpp && any(is_stan_path)) {
    cpp_path <- .pcd_write_cpp_stan_files(stan_path)
    model_args$include_paths[is_stan_path] <- cpp_path
    if (!"user_header" %in% names(model_args)) {
      model_args$user_header <- pcd_stan_header()
    }
    if (!"dir" %in% names(model_args)) {
      model_args$dir <- cpp_path
    }
  }
  do.call(cmdstanr::cmdstan_model, model_args)
}

#' Write the Stan files with the C++ functions declared without a body
#'
#' Files are only rewritten when their content changes, so cmdstanr reuses
#' a model compiled earlier in the session.
#'
#' @param stan_path Path to the Stan functions.
#'
#' @return Path to the directory in the session's temporary directory that
#'   holds the rewritten files.
#' @noRd
.pcd_write_cpp_stan_files <- function(stan_path) {
  cpp_path <- file.path(tempdir(), "primarycensored_cpp_stan")
  dir.create(cpp_path, showWarnings = FALSE)
  for (file in list.files(stan_path, pattern = "\\.stan$")) {
    content <- paste(readLines(file.path(stan_path, file)), collapse = "\n")
    out_lines <- strsplit(
      .pcd_declare_cpp_functions(content), "\n",
      fixed = TRUE
    )[[1]]
    out_file <- file.path(cpp_path, file)
    if (!file.exists(out_file) || !identical(readLines(out_file), out_lines)) {
      writeLines(out_lines, out_file)
    }
  }
  cpp_path
}

#' Prepare data for primarycensored Stan model
#'
#' This function takes in delay data and prepares it for use with the
#' primarycensored Stan model.
#'
#' @param data A data frame containing the delay data.
#'
#' @param delay Column name for observed delays (default: "delay")
#'
#' @param delay_upper Column name for upper bound of delays
#' (default: "delay_upper")
#'
#' @param n Column name for count of observations (default: "n")
#'
#' @param pwindow Column name for primary window (default: "pwindow")
#'
#' @param start_relative_obs_time Column name for start of relative observation
#'  time, used as the lower truncation point L. Values may be any finite real
#'  number (including negatives) or `-Inf` to indicate no lower truncation. If
#'  the column is not present in data, L = `-Inf` is assumed for all
#'  observations. (default: "start_relative_obs_time")
#'
#' @param relative_obs_time Column name for relative observation time, used as
#'  the upper truncation point D. Values may be any finite real number
#'  (including negatives, paired with a smaller `start_relative_obs_time`) or
#'  `+Inf` to indicate no upper truncation. (default: "relative_obs_time")
#'
#' @param dist_id Integer identifying the delay distribution:
#'   You can use [pcd_stan_dist_id()] to get the dist ID for a
#'   distribution or look at the [pcd_distributions] data set.
#'
#' @param primary_id Integer identifying the primary distribution:
#'   You can use [pcd_stan_dist_id()] to get the primary dist ID for a
#'   distribution (make sure to select the "primary" type) or look at the
#'   [pcd_primary_distributions] data set.
#'
#' @param param_bounds A list with elements `lower` and `upper`, each a numeric
#'   vector specifying bounds for the delay distribution parameters.
#'
#' @param primary_param_bounds A list with elements `lower` and `upper`, each a
#'   numeric vector specifying bounds for the primary distribution parameters.
#'
#' @param priors A list with elements `location` and `scale`, each a numeric
#'   vector specifying priors for the delay distribution parameters.
#'
#' @param primary_priors A list with elements `location` and `scale`, each a
#'   numeric vector specifying priors for the primary distribution parameters.
#'
#' @param compute_log_lik Logical; compute log likelihood? (default: FALSE)
#'
#' @param use_reduce_sum Logical; use reduce_sum for performance?
#'   (default: FALSE)
#'
#' @param truncation_check_multiplier Numeric multiplier to use for checking
#'   if the truncation time D is appropriate relative to the maximum delay
#'   for each unique D value. Set to NULL to skip the check. Default is 2.
#'
#' @param dist_options Optional list carrying the shape of a
#'   non-parametric delay. When `dist_id` is one of `26` (step CDF,
#'   Dirichlet prior on the PMF), `27` (step CDF, random walk on the
#'   logit hazards) or `28` (step CDF, IID logit random effects on the
#'   hazards), this list **must** be supplied and must contain:
#'   * `K`: integer, the number of bins.
#'   * `boundaries`: numeric vector of length `K + 1`.
#'
#'   Priors and `param_bounds` follow the same channel as the parametric
#'   path: pass them through `priors` and `param_bounds`. The semantics
#'   of `priors` depend on `dist_id`:
#'   * `dist_id = 26`: `priors$scale` is the length-`K` Dirichlet
#'     concentration vector; `priors$location` is unused.
#'   * `dist_id = 27` or `28`: `priors$location = c(alpha_mean,
#'     log_sigma_mean)` and `priors$scale = c(alpha_sd, log_sigma_sd)`.
#'
#'   `param_bounds` is unused for the non-parametric paths; pass
#'   `list(lower = numeric(0), upper = numeric(0))`. If `priors` is
#'   empty when a non-parametric `dist_id` is given, sensible defaults
#'   are applied (`Dirichlet(1, ..., 1)` for `dist_id = 26`;
#'   `N(0, 5)` on `alpha` and `N(0, 1)` on `log_sigma` for 27 and 28).
#'
#' @return A list containing the data formatted for use with
#'   [pcd_cmdstan_model()]
#'
#' @export
#' @family modelhelpers
#'
#' @examples
#' data <- data.frame(
#'   delay = c(1, 2, 3),
#'   delay_upper = c(2, 3, 4),
#'   n = c(10, 20, 15),
#'   pwindow = c(1, 1, 2),
#'   relative_obs_time = c(10, 10, 10)
#' )
#' stan_data <- pcd_as_stan_data(
#'   data,
#'   dist_id = 1,
#'   primary_id = 1,
#'   param_bounds = list(lower = c(0, 0), upper = c(10, 10)),
#'   primary_param_bounds = list(lower = numeric(0), upper = numeric(0)),
#'   priors = list(location = c(1, 1), scale = c(1, 1)),
#'   primary_priors = list(location = numeric(0), scale = numeric(0))
#' )
pcd_as_stan_data <- function(
    data,
    delay = "delay",
    delay_upper = "delay_upper",
    n = "n",
    pwindow = "pwindow",
    start_relative_obs_time = "start_relative_obs_time",
    relative_obs_time = "relative_obs_time",
    dist_id,
    primary_id,
    param_bounds,
    primary_param_bounds,
    priors,
    primary_priors,
    compute_log_lik = FALSE,
    use_reduce_sum = FALSE,
    truncation_check_multiplier = 2,
    dist_options = NULL) {
  np <- .build_np_stan_fields(dist_id, dist_options, priors)
  if (np$nonparametric == 1L) {
    param_bounds <- list(lower = numeric(0), upper = numeric(0))
    priors <- list(location = numeric(0), scale = numeric(0))
  }
  required_cols <- c(delay, delay_upper, n, pwindow, relative_obs_time)
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop(
      "Missing required columns: ",
      toString(missing_cols),
      "\n",
      "Please ensure your data frame contains these columns or set the",
      " corresponding arguments:\n",
      "delay = '",
      delay,
      "'\n",
      "delay_upper = '",
      delay_upper,
      "'\n",
      "n = '",
      n,
      "'\n",
      "pwindow = '",
      pwindow,
      "'\n",
      "relative_obs_time = '",
      relative_obs_time,
      "'",
      call. = FALSE
    )
  }

  # Handle start_relative_obs_time column: if not present, default to -Inf
  # which is the "no lower truncation" sentinel mirroring `D = Inf`.
  if (!start_relative_obs_time %in% names(data)) {
    data[[start_relative_obs_time]] <- -Inf
  }

  # Validate truncation bounds: L must be less than D
  .check_truncation_bounds_df(data, start_relative_obs_time, relative_obs_time)

  if (!is.null(truncation_check_multiplier)) {
    unique_D <- unique(data[[relative_obs_time]])
    for (D in unique_D) {
      delays_subset <- data[[delay]][data[[relative_obs_time]] == D]
      check_truncation(
        delays = delays_subset,
        D = D,
        multiplier = truncation_check_multiplier
      )
    }
  }

  stan_data <- list(
    N = nrow(data),
    d = data[[delay]],
    d_upper = data[[delay_upper]],
    n = data[[n]],
    pwindow = data[[pwindow]],
    L = data[[start_relative_obs_time]],
    D = data[[relative_obs_time]],
    dist_id = dist_id,
    primary_id = primary_id,
    n_params = length(param_bounds$lower),
    n_primary_params = length(primary_param_bounds$lower),
    compute_log_lik = as.integer(compute_log_lik),
    use_reduce_sum = as.integer(use_reduce_sum),
    param_lower_bounds = param_bounds$lower,
    param_upper_bounds = param_bounds$upper,
    primary_param_lower_bounds = primary_param_bounds$lower,
    primary_param_upper_bounds = primary_param_bounds$upper,
    prior_location = priors$location,
    prior_scale = priors$scale,
    primary_prior_location = primary_priors$location,
    primary_prior_scale = primary_priors$scale,
    nonparametric = np$nonparametric,
    K_np = np$K_np,
    np_boundaries = np$np_boundaries,
    np_dirichlet_alpha = np$np_dirichlet_alpha,
    np_alpha_mean = np$np_alpha_mean,
    np_alpha_sd = np$np_alpha_sd,
    np_log_sigma_mean = np$np_log_sigma_mean,
    np_log_sigma_sd = np$np_log_sigma_sd
  )
  stan_data <- c(stan_data, .pcd_stan_groups(
    stan_data$d, stan_data$d_upper, stan_data$n, stan_data$pwindow,
    stan_data$L, stan_data$D
  ))

  return(stan_data)
}

# Build the np_* Stan data fields. The non-parametric path is selected
# by `dist_id`: 26 (step + Dirichlet on PMF), 27 (step + RW on logit
# hazards), 28 (step + RE on logit hazards). For these `dist_id`s,
# `dist_options` must carry `K` and `boundaries`, and `priors` is
# interpreted as the prior on the implicit non-parametric parameters
# (Dirichlet concentration for 26; (mean, sd) for `alpha` and
# `log_sigma` for 27/28). For parametric `dist_id`s `dist_options` is
# ignored; all np_* fields collapse to their smallest valid sizes.
.build_np_stan_fields <- function(dist_id, dist_options, priors) {
  nonparametric <- isTRUE(dist_id %in% c(26L, 27L, 28L))
  if (!nonparametric) {
    if (!is.null(dist_options)) {
      stop(
        "`dist_options` is only used with non-parametric `dist_id` ",
        "(26, 27, or 28).",
        call. = FALSE
      )
    }
    # All np_* fields collapse to their smallest valid declared sizes.
    return(list(
      nonparametric = 0L,
      K_np = 0L,
      np_boundaries = 0,
      np_dirichlet_alpha = numeric(0),
      np_alpha_mean = 0,
      np_alpha_sd = 1,
      np_log_sigma_mean = 0,
      np_log_sigma_sd = 1
    ))
  }
  if (is.null(dist_options)) {
    stop(
      "Non-parametric `dist_id` ", dist_id, " requires ",
      "`dist_options = list(K = ..., boundaries = ...)`.",
      call. = FALSE
    )
  }
  required <- c("K", "boundaries")
  missing_fields <- setdiff(required, names(dist_options))
  if (length(missing_fields) > 0) {
    stop(
      "`dist_options` is missing required elements: ",
      toString(missing_fields),
      call. = FALSE
    )
  }
  K <- as.integer(dist_options$K)
  if (!is.finite(K) || K < 1) {
    stop("`dist_options$K` must be a positive integer.", call. = FALSE)
  }
  boundaries <- as.numeric(dist_options$boundaries)
  if (length(boundaries) != K + 1L) {
    stop(
      "`dist_options$boundaries` must have length K + 1 (got ",
      length(boundaries), ", expected ", K + 1L, ").",
      call. = FALSE
    )
  }
  # The hazard priors default to those of fitdistdoublecens()
  hazard_prior <- .resolve_hazard_prior(NULL)
  np_fields <- list(
    nonparametric = 1L, K_np = K, np_boundaries = boundaries,
    np_dirichlet_alpha = rep(1, K),
    np_alpha_mean = hazard_prior$alpha[["mean"]],
    np_alpha_sd = hazard_prior$alpha[["sd"]],
    np_log_sigma_mean = hazard_prior$log_sigma[["mean"]],
    np_log_sigma_sd = hazard_prior$log_sigma[["sd"]]
  )
  if (dist_id == 26L) {
    # priors$scale is the Dirichlet concentration on the simplex.
    if (!is.null(priors) && length(priors$scale) > 0L) {
      if (length(priors$scale) != K) {
        stop(
          "For dist_id = 26, `priors$scale` must have length K (got ",
          length(priors$scale), ", expected ", K, ").",
          call. = FALSE
        )
      }
      np_fields$np_dirichlet_alpha <- as.numeric(priors$scale)
    }
  } else if (!is.null(priors) && (length(priors$location) > 0L ||
                                   length(priors$scale) > 0L)) {
    # dist_id 27 or 28: priors$location / priors$scale are length-2
    # (mean, sd) for alpha and log_sigma respectively.
    if (length(priors$location) != 2L || length(priors$scale) != 2L) {
      stop(
        "For dist_id ", dist_id, ", `priors$location` and ",
        "`priors$scale` must each have length 2 (one entry for ",
        "`alpha`, one for `log_sigma`).",
        call. = FALSE
      )
    }
    np_fields$np_alpha_mean <- as.numeric(priors$location[1])
    np_fields$np_log_sigma_mean <- as.numeric(priors$location[2])
    np_fields$np_alpha_sd <- as.numeric(priors$scale[1])
    np_fields$np_log_sigma_sd <- as.numeric(priors$scale[2])
  }
  np_fields
}

#' Group the rows of the primarycensored Stan model data
#'
#' Rows that share `pwindow`, `L` and `D` form a group, and rows of a group
#' with the same delay interval are combined by summing `n`.
#' Each group has its sorted unique interval end points, and each interval
#' has the positions of its ends among them.
#'
#' @param d,d_upper,n,pwindow,L,D Delays, delay upper bounds, counts,
#'   primary windows and truncation points, one per row.
#'
#' @return A list of the grouped likelihood fields of the Stan data, see the
#'   data block of `pcens_model.stan`.
#'
#' @keywords internal
.pcd_stan_groups <- function(d, d_upper, n, pwindow, L, D) {
  groups <- .row_groups(pwindow, L, D)
  first <- vapply(groups, `[`, integer(1), 1L)
  parts <- lapply(groups, function(rows) {
    intervals <- lapply(
      .row_groups(d[rows], d_upper[rows]), function(i) rows[i]
    )
    ends <- vapply(intervals, `[`, integer(1), 1L)
    pts <- sort(unique(c(d[rows], d_upper[rows])))
    list(
      points = pts,
      n = vapply(intervals, function(i) sum(n[i]), numeric(1)),
      lower = match(d[ends], pts),
      upper = match(d_upper[ends], pts)
    )
  })
  field <- function(name) unlist(lapply(parts, `[[`, name))
  offsets <- function(name) {
    as.integer(cumsum(c(1, lengths(lapply(parts, `[[`, name)))))
  }
  list(
    n_groups = length(groups),
    group_pwindow = pwindow[first],
    group_L = L[first],
    group_D = D[first],
    n_points = length(field("points")),
    point_start = offsets("points"),
    points = as.numeric(field("points")),
    n_intervals = length(field("n")),
    interval_start = offsets("n"),
    interval_n = as.integer(field("n")),
    interval_lower = as.integer(field("lower")),
    interval_upper = as.integer(field("upper"))
  )
}
