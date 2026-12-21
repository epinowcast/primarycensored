#' Check if a function is a valid cumulative distribution function (CDF)
#'
#' This function tests whether a given function behaves like a valid CDF by
#' checking if it's monotonically increasing and bounded between 0 and 1.
#'
#' @inheritParams pprimarycensored
#' @return NULL. The function will stop execution with an error message if
#'         pdist is not a valid CDF.
#' @export
#'
#' @family check
#'
#' @examples
#' check_pdist(pnorm, D = 10)
check_pdist <- function(pdist, D = Inf, ...) {
  if (is.infinite(D)) {
    D <- 1000
  }
  # Fixed points, so the check does not move the user's random number stream
  test_values <- D * 10^(-3:0)
  test_results <- pdist(test_values, ...)

  if (
    !all(diff(test_results) >= 0) ||
      !all(test_results >= 0 & test_results <= 1)
  ) {
    stop(
      "pdist is not a valid cumulative distribution function (CDF). ",
      "Please ensure you're using a p-function (e.g., pnorm, punif) and not ",
      "a d-function (e.g., dnorm, dbinom).",
      "For values ",
      toString(test_values),
      " the results were ",
      toString(round(test_results, 3)),
      ". ",
      "You can use the `check_pdist` function to check if your p-function ",
      "is correct.",
      call. = FALSE
    )
  }
  return(invisible(NULL))
}

#' Check if a function is a valid bounded probability density function (PDF)
#'
#' This function tests whether a given function behaves like a valid PDF by
#' checking if it integrates to approximately 1 over the specified range
#' and if it takes the arguments min and max.
#'
#' @inheritParams pprimarycensored
#' @param tolerance The tolerance for the integral to be considered close to 1
#'
#' @return NULL. The function will stop execution with an error message if
#'         dprimary is not a valid PDF. With `pwindow = 0` the primary event
#'         time is exact and only the arguments of `dprimary` are checked.
#' @export
#'
#' @family check
#'
#' @examples
#' check_dprimary(dunif, pwindow = 1)
check_dprimary <- function(
    dprimary,
    pwindow,
    dprimary_args = list(),
    tolerance = 1e-3) {
  # check if dprimary takes min and max as arguments
  if (!all(c("min", "max") %in% names(formals(dprimary)))) {
    stop("dprimary must take min and max as arguments", call. = FALSE)
  }
  # A zero-width window is an exact primary event, so there is no density
  # to check.
  if (.is_exact_window(pwindow)) {
    return(invisible(NULL))
  }

  # The truncated Gumbel density is normalised by construction, so the check
  # is safe to skip. For a large mu / beta it is a narrow spike that the
  # integration below misses, so only its parameters are checked.
  if (.is_primary(dprimary, dtgumbel)) {
    .check_tgumbel(
      0, pwindow, dprimary_args$mu, dprimary_args$beta
    )
    return(invisible(NULL))
  }
  integrand <- function(x) {
    do.call(dprimary, c(list(x = x, min = 0, max = pwindow), dprimary_args))
  }
  integral <- stats::integrate(integrand, lower = 0, upper = pwindow)$value

  if (abs(integral - 1) > tolerance) {
    stop(
      "dprimary is not a valid probability density function (PDF). ",
      "It should integrate to approximately 1 over the range [0, pwindow]. ",
      "Calculated integral: ",
      round(integral, 4),
      "You can use the `check_dprimary` function to check if your d-function ",
      "is correct.",
      call. = FALSE
    )
  }
  return(invisible(NULL))
}

#' Validate truncation bounds L and D
#'
#' Internal function to validate that L (lower truncation) and D (upper
#' truncation) parameters are valid. L must be less than D. L may be negative
#' or `-Inf` for delay distributions with support below zero.
#'
#' @param L Lower truncation bound (may be negative or `-Inf`)
#' @param D Upper truncation bound
#' @param vector Logical; if `TRUE`, `L` and `D` may be vectors, and the
#'   first row with `L >= D` is reported.
#'
#' @return Invisible NULL if valid, otherwise stops with an error message.
#'
#' @keywords internal
.check_truncation_bounds <- function(L, D, vector = FALSE) {
  if (anyNA(L) || anyNA(D) ||
        (!vector && (length(L) != 1L || length(D) != 1L))) {
    stop(
      "L and D must each be a single non-NA numeric value",
      if (vector) " or a vector of them", ".",
      call. = FALSE
    )
  }
  # `D = Inf` is a valid "no upper truncation" sentinel but `L = +Inf` is
  # always pathological (a lower bound above every upper bound) so we reject
  # it explicitly rather than letting the `L >= D` check below catch it with
  # a less informative message.
  if (any(is.infinite(L) & L > 0)) {
    stop("L must be finite or -Inf.", call. = FALSE)
  }
  if (any(L >= D)) {
    if (length(L) > 1L || length(D) > 1L) {
      .check_truncation_bounds_df(data.frame(L = L, D = D), "L", "D")
    }
    stop("L must be less than D.", call. = FALSE)
  }
  invisible(NULL)
}

#' Validate truncation bounds in a data frame
#'
#' Internal function to validate that L (lower truncation) is less than D
#' (upper truncation) for all rows in a data frame.
#'
#' @param data Data frame containing the L and D columns
#' @param L_col Name of the column containing L values
#' @param D_col Name of the column containing D values
#'
#' @return Invisible NULL if valid, otherwise stops with an error message.
#'
#' @keywords internal
.check_truncation_bounds_df <- function(data, L_col, D_col) {
  invalid_rows <- which(data[[L_col]] >= data[[D_col]])
  if (length(invalid_rows) > 0) {
    stop(
      "L must be less than D. Found ", length(invalid_rows),
      " observation(s) where L >= D. First invalid row: ",
      invalid_rows[1], " (L = ", data[[L_col]][invalid_rows[1]],
      ", D = ", data[[D_col]][invalid_rows[1]], ")",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Check settings have length one or the length of the input
#'
#' Settings are not partially recycled, so each must have length 1 or the
#' length of the input.
#'
#' @param n Length of the input.
#'
#' @param settings Named list of settings to check.
#'
#' @param input Name of the input, used in the error message.
#'
#' @return Invisible NULL if valid, otherwise stops with an error message.
#'
#' @keywords internal
.check_setting_lengths <- function(n, settings, input) {
  bad <- !lengths(settings) %in% c(1L, n)
  if (any(bad)) {
    stop(
      toString(names(settings)[bad]), " must have length 1 or length(",
      input, ") (", n, ").",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Check if truncation time is appropriate relative to the maximum delay
#'
#' This function checks if the truncation time D is appropriate relative to the
#' maximum delay. If D is much larger than necessary, it suggests
#' considering setting it to `Inf` for better efficiency with minimal accuracy
#' cost.
#'
#' @param delays A numeric vector of delay times
#'
#' @param D The truncation time
#'
#' @param multiplier The multiplier for the maximum delay to compare with D.
#'   Default is 2.
#'
#' @return Invisible NULL. Prints a message if the condition is met.
#'
#' @export
#' @family check
#'
#' @examples
#' check_truncation(delays = c(1, 2, 3, 4), D = 10, multiplier = 2)
check_truncation <- function(delays, D, multiplier = 2) {
  if (!is.numeric(delays) || !is.numeric(D) || !is.numeric(multiplier)) {
    stop("All arguments must be numeric.", call. = FALSE)
  }

  if (length(D) > 1) {
    stop("D must be a single value for check_truncation", call. = FALSE)
  }

  if (multiplier <= 1) {
    stop("multiplier must be greater than 1.", call. = FALSE)
  }

  # The "D much larger than max delay" heuristic only applies to positive
  # finite D. For Inf or non-positive D (e.g. fully-negative truncation
  # windows), return silently.
  if (D <= 0 || is.infinite(D)) {
    return(invisible(NULL))
  }

  # Remove NA
  delays <- delays[!is.na(delays)]

  if (length(delays) == 0) {
    warning("No finite observed delays to check.", call. = FALSE)
    return(invisible(NULL))
  }

  max_delay <- max(delays)
  expected_D <- max_delay * multiplier

  # Check if D is much larger than expected
  if (D > expected_D) {
    message(
      sprintf(
        paste0(
          "The truncation time D (%g) is larger than %g times the maximum ",
          "observed delay (%g). Consider setting D to Inf for better ",
          "efficiency with minimal accuracy cost for this case."
        ),
        D,
        multiplier,
        max_delay
      )
    )
  }
  invisible(NULL)
}
