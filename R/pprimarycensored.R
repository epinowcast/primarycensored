#' Compute the primary event censored CDF for delays
#'
#' This function computes the primary event censored cumulative distribution
#' function (CDF) for a given set of quantiles. It adjusts the CDF of the
#' primary event distribution by accounting for the delay distribution and
#' potential truncation at a maximum delay (D) and minimum delay (L). The
#' function allows for custom primary event distributions and delay
#' distributions.
#'
#' @param q Vector of quantiles
#'
#' @param pdist Distribution function (CDF). The package can identify base R
#'  distributions for potential analytical solutions. For non-base R functions,
#'  users can apply [add_name_attribute()] to yield properly tagged
#'  functions if they wish to leverage the analytical solutions.
#'
#' @param pwindow Primary event window. Use `pwindow = 0` for an exactly
#'  observed primary event, in which case the delay CDF is used directly.
#'
#' @param L Minimum delay (lower truncation point). Defaults to `-Inf`,
#'  meaning no left truncation. For any finite value of L the distribution
#'  is left-truncated at L.
#'
#' @param D Upper truncation point, on the delay from the start of the primary
#'  event window to the exact secondary event time. Only delays below D can be
#'  observed. This is before secondary censoring, so a recorded delay is at most
#'  `D - swindow` when D is a multiple of `swindow`. With daily data and
#'  `D = 10` the largest is 9. Defaults to Inf, meaning no upper truncation.
#'
#' @param dprimary Function to generate the probability density function
#'  (PDF) of primary event times. This function should take a value `x` and a
#'  `pwindow` parameter, and return a probability density. It should be
#'  normalized to integrate to 1 over \[0, pwindow\]. Defaults to a uniform
#'  distribution over \[0, pwindow\]. Users can provide custom functions or use
#'  helper functions like `dexpgrowth` for an exponential growth distribution.
#'  See [pcd_primary_distributions()] for examples. The package can identify
#'  base R distributions for potential analytical solutions. For non-base R
#'  functions, users can apply [add_name_attribute()] to yield properly tagged
#'  functions if they wish to leverage analytical solutions.
#'
#' @param primary_args List of additional arguments to be passed to
#'  dprimary (and the matching primary CDF). For example, when using
#'  `dexpgrowth`, you would pass `list(min = 0, max = pwindow, r = 0.2)` to
#'  set the minimum, maximum, and rate parameters. Replaces the deprecated
#'  `dprimary_args`; defaults to `NULL`.
#'
#' @param dprimary_args \[Deprecated\] Use `primary_args` instead.
#'
#' @param pprimary Optional CDF for the primary event distribution. May be
#'  a function or a character string naming a primary distribution in
#'  `pcd_primary_distributions`. Defaults to `NULL`, in which case the
#'  primary CDF is looked up automatically from the registry using the
#'  `"name"` attribute of `dprimary`. When both `dprimary` and `pprimary`
#'  carry a `"name"` attribute (or are base R functions whose name can be
#'  inferred), the two names must agree on everything other than the
#'  leading `d`/`p` prefix; mismatches such as `dunif` + `pexpgrowth` raise
#'  an error. Supplying `pprimary` explicitly is mainly useful when using a
#'  custom primary distribution whose CDF is not in the registry.
#'
#' @param ... Additional arguments to be passed to pdist
#'
#' @param check Logical; if `TRUE` (the default) `pdist` is validated with
#'   [check_pdist()] and `dprimary` with [check_dprimary()]. Set to `FALSE` to
#'   skip both when they have already been validated. [check_pdist()] evaluates
#'   `pdist` at four points drawn with [stats::runif()], so skipping it avoids
#'   that cost and leaves the random number stream untouched. Must be given by
#'   its full name, as it follows `...`.
#'
#' @return Vector of primary event censored CDFs, normalized over \[L, D\] if
#'  truncation is applied
#'
#' @aliases ppcens
#'
#' @importFrom stats dunif
#'
#' @export
#'
#' @details
#' The primary event censored CDF is computed by integrating the product of
#' the delay distribution function (CDF) and the primary event distribution
#' function (PDF) over the primary event window. The integration is adjusted
#' for truncation if specified.
#'
#' The primary event censored CDF, \eqn{F_{\text{cens}}(q)}, is given by:
#' \deqn{
#' F_{\text{cens}}(q) = \int_{0}^{pwindow} F(q - p) \cdot f_{\text{primary}}(p)
#' \, dp
#' }
#' where \eqn{F} is the CDF of the delay distribution,
#' \eqn{f_{\text{primary}}} is the PDF of the primary event times, and
#' \eqn{pwindow} is the primary event window.
#'
#' If truncation is applied (finite `D` or finite `L`), the CDF is
#' normalized:
#' \deqn{
#' F_{\text{cens,norm}}(q) = \frac{F_{\text{cens}}(q) - F_{\text{cens}}(L)}{
#' F_{\text{cens}}(D) - F_{\text{cens}}(L)}
#' }
#' where \eqn{F_{\text{cens,norm}}(q)} is the normalized CDF. For values
#' \eqn{q \leq L}, the function returns 0; for values \eqn{q \geq D}, it
#' returns 1.
#'
#' This function creates a `primarycensored` object using
#' [new_pcens()] and then computes the primary event
#' censored CDF using [pcens_cdf()]. This abstraction allows
#' for automatic use of analytical solutions when available, while
#' seamlessly falling back to numerical integration when necessary.
#'
#' See `methods(pcens_cdf)` for which combinations have analytical
#' solutions implemented.
#'
#' ## Vector settings
#'
#' `pwindow`, `L` and `D` must each have length 1 or the length of `q`.
#' The CDF depends only on `pwindow`, so it is evaluated once per unique
#' point for each value of `pwindow`.
#' The delay and primary event distribution parameters must be single
#' values.
#'
#' @family primarycensored
#' @seealso [new_pcens()] and [pcens_cdf()]
#'
#' @examples
#' # Example: Lognormal distribution with uniform primary events
#' pprimarycensored(c(0.1, 0.5, 1), plnorm, meanlog = 0, sdlog = 1)
#'
#' # Example: Lognormal distribution with exponential growth primary events
#' pprimarycensored(
#'   c(0.1, 0.5, 1), plnorm,
#'   dprimary = dexpgrowth,
#'   primary_args = list(r = 0.2), meanlog = 0, sdlog = 1
#' )
#'
#' # Example: Left-truncated distribution (e.g., for generation intervals)
#' pprimarycensored(
#'   c(1, 2, 3), plnorm,
#'   L = 1, D = 10,
#'   meanlog = 0, sdlog = 1
#' )
pprimarycensored <- function(
  q,
  pdist,
  pwindow = 1,
  L = -Inf,
  D = Inf,
  dprimary = dunif,
  primary_args = NULL,
  pprimary = NULL,
  dprimary_args = NULL,
  ...,
  check = TRUE
) {
  .check_truncation_bounds(L, D, vector = TRUE)

  primary_args <- .resolve_primary_args(
    primary_args, dprimary_args, "pprimarycensored"
  )
  pcens_obj <- .build_pcens(
    pdist, dprimary, primary_args, pprimary, list(...),
    pwindow = pwindow, D = D, check = check,
    n = length(q)
  )

  .normalise_cdf(pcens_obj, q, pwindow, L, D)
}

#' Primary event censored CDF normalised over the truncation limits
#'
#' Computes (F(q) - F(L)) / (F(D) - F(L)), pooling the CDF points with
#' [.pcens_cdf_pooled()] when settings vary or a long `q` repeats, and clamps
#' values outside \[L, D\] to 0 or 1.
#'
#' @inheritParams pprimarycensored
#'
#' @param object A `pcens` object as created by [new_pcens()].
#'
#' @inheritParams pcens_cdf
#'
#' @return Normalised CDF values as a numeric vector
#'
#' @keywords internal
.normalise_cdf <- function(object, q, pwindow, L, D,
                           use_numeric = FALSE) {
  .check_setting_lengths(
    length(q), list(pwindow = pwindow, L = L, D = D), "q"
  )
  if (length(q) == 0) {
    return(numeric(0))
  }
  if (all(lengths(list(pwindow, L, D)) == 1L) &&
    length(unlist(.row_args(object, length(q)))) == 0L &&
    (length(q) < 64L || !anyDuplicated(q))) {
    # Pooling only pays for long inputs with repeated points
    bounds <- c(L, D)
    cdf_bounds <- c(0, 1)
    finite <- is.finite(bounds)
    if (any(finite)) {
      cdf_bounds[finite] <- pcens_cdf(
        object, bounds[finite], pwindow, use_numeric
      )
    }
    cdf <- list(
      pcens_cdf(object, q, pwindow, use_numeric), cdf_bounds[1], cdf_bounds[2]
    )
  } else {
    cdf <- .pcens_cdf_pooled(object, list(q, L, D), pwindow, use_numeric)
  }
  result <- cdf[[1]]
  # Skip the division when not truncated
  if (!all(cdf[[2]] == 0 & cdf[[3]] == 1)) {
    result <- (result - cdf[[2]]) / (cdf[[3]] - cdf[[2]])
  }

  # Clamp values outside truncation range
  result <- ifelse(q <= L, 0, result)
  ifelse(q >= D, 1, result)
}

#' @rdname pprimarycensored
#' @export
ppcens <- pprimarycensored
