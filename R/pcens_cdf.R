#' Compute primary event censored CDF
#'
#' This function dispatches to either analytical solutions (if available) or
#' numerical integration via the default method. To see which combinations have
#' analytical solutions implemented, use `methods(pcens_cdf)`. For example,
#' `pcens_cdf.gamma_unif` indicates an analytical solution exists for gamma
#' delay with uniform primary event distributions.
#'
#' @inheritParams pprimarycensored
#'
#' @param object A `primarycensored` object as created by
#' [new_pcens()].
#'
#' @param use_numeric Logical, if TRUE forces use of numeric integration
#' even for distributions with analytical solutions. This is primarily
#' useful for testing purposes or for settings where the analytical solution
#' breaks down.
#'
#' @details
#' When `pwindow = 0` the primary event time is known exactly and the
#' primary event censored CDF is the delay CDF. This case is handled before
#' dispatch, so every method returns `pdist(q)` without integrating over the
#' primary event window.
#'
#' The analytical methods for the exponential, normal, chi-square, beta,
#' Pareto, inverse gamma and inverse chi-square delays use the numerical
#' method when `pdist` has arguments they do not use, such as `lower.tail`,
#' or a non-zero `ncp`.
#'
#' @return Vector of computed primary event censored CDFs
#'
#' @family pcens
#'
#' @export
pcens_cdf <- function(
  object,
  q,
  pwindow,
  use_numeric = FALSE
) {
  if (.is_exact_window(pwindow)) {
    return(.delay_cdf(object, q))
  }
  # Checked once here, as the analytical Gamma methods read the parameters
  # several times
  if (inherits(object, "pcens_pgamma")) {
    .check_gamma_rate_scale(object$args$rate, object$args$scale)
  }
  # Fixed quadrature is distribution-independent and therefore
  # does not require pair-specific S3 methods.
  if (!isTRUE(use_numeric) &&
      !is.null(object$fixed_quadrature)) {
    return(.pcens_cdf_fixed(object, q, pwindow))
  }

  UseMethod("pcens_cdf")
}

#' Test for a zero-width censoring window
#'
#' @param window A censoring window width.
#'
#' @return `TRUE` if `window` is a single value equal to zero.
#'
#' @keywords internal
.is_exact_window <- function(window) {
  length(window) == 1L && !is.na(window) && window == 0
}

#' Delay CDF of a pcens object
#'
#' Evaluates the delay distribution CDF of a `pcens` object with its stored
#' parameters. This is the primary event censored CDF when `pwindow = 0`.
#'
#' @param object A `pcens` object as created by [new_pcens()].
#'
#' @param q Vector of quantiles.
#'
#' @return Vector of delay CDF values.
#'
#' @keywords internal
.delay_cdf <- function(object, q) {
  do.call(object$pdist, c(list(q), object$args))
}

#' Default method for computing primary event censored CDF
#'
#' This method serves as a fallback for combinations of delay and primary
#' event distributions that don't have specific implementations. It uses
#' a numeric integration method.
#'
#' @inheritParams pcens_cdf
#' @inheritParams pprimarycensored
#'
#' @details
#' This method implements the numerical integration approach for computing
#' the primary event censored CDF. It uses the same mathematical formulation
#' as described in the details section of [pprimarycensored()], but
#' applies numerical integration instead of analytical solutions.
#'
#' @seealso [pprimarycensored()] for the mathematical details of the
#'  primary event censored CDF computation.
#'
#' @family pcens
#'
#' @inherit pcens_cdf return
#'
#' @export
#' @examples
#' # Create a primarycensored object with gamma delay and uniform primary
#' pcens_obj <- new_pcens(
#'   pdist = pgamma,
#'   dprimary = dunif,
#'   primary_args = list(min = 0, max = 1),
#'   shape = 3,
#'   scale = 2
#' )
#'
#' # Compute CDF for a single value
#' pcens_cdf(pcens_obj, q = 9, pwindow = 1)
#'
#' # Compute CDF for multiple values
#' pcens_cdf(pcens_obj, q = c(4, 6, 8), pwindow = 1)
pcens_cdf.default <- function(
  object,
  q,
  pwindow,
  use_numeric = FALSE
) {
  # The truncated Gumbel window can be a narrow spike that the integration
  # below misses
  if (.uses_primary(object, dtgumbel) && length(pwindow) == 1L &&
    is.finite(pwindow) && pwindow > 0) {
    primary <- .gumbel_primary_args(object)
    return(.gumbel_cdf(object, q, pwindow, primary$mu, primary$beta))
  }
  spike <- .primary_spike_breaks(object, pwindow)
  result <- vapply(
    q,
    function(d) {
      integrand <- function(p) {
        d_adj <- d - p
        do.call(object$pdist, c(list(q = d_adj), object$args)) *
          do.call(
            object$dprimary,
            c(list(x = p, min = 0, max = pwindow), object$dprimary_args)
          )
      }
      # The integrand leaves zero at p = d for non-negative delays, so the
      # integral is split there, and around a narrow primary density
      breaks <- .merge_close_breaks(c(
        0, if (!is.na(d) && d > 0 && d < pwindow) d, spike, pwindow
      ))
      return(sum(vapply(
        seq_len(length(breaks) - 1L),
        function(i) {
          stats::integrate(
            integrand,
            lower = breaks[i], upper = breaks[i + 1L]
          )$value
        },
        numeric(1)
      )))
    },
    numeric(1)
  )

  # Ensure the result is in [0, 1] (accounts for numerical errors)
  result <- pmin(1, pmax(0, result))

  return(result)
}

#' Sort break points and merge those that differ only by rounding
#'
#' A break point closer to the one before it than 1e-10 times the span of
#' the break points, or than 1e-10 where the span is below 1, is dropped, so
#' no piece is so narrow that `integrate()` fails on it. The first and last
#' break points are kept.
#'
#' @param breaks Numeric vector of break points.
#'
#' @return Sorted numeric vector of break points.
#'
#' @noRd
.merge_close_breaks <- function(breaks) {
  breaks <- sort(unique(breaks))
  n <- length(breaks)
  if (n < 3L) {
    return(breaks)
  }
  tol <- 1e-10 * max(1, abs(breaks[n] - breaks[1L]))
  keep <- c(TRUE, diff(breaks) > tol)
  if (!keep[n]) {
    # Keep the end point in place of the inner point next to it
    last <- max(which(keep))
    keep[last] <- last == 1L
    keep[n] <- TRUE
  }
  breaks[keep]
}

#' Break points of the numerical method for a narrow primary event density
#'
#' Only the truncated logistic primary ([dtlogis()]), or a wrapper named
#' `"dtlogis"`, has break points. The truncated Gumbel primary has its own
#' numerical path.
#'
#' @inheritParams pcens_cdf
#'
#' @return Numeric vector of break points inside `(0, pwindow)`.
#'
#' @noRd
.primary_spike_breaks <- function(object, pwindow) {
  if (.uses_primary(object, dtlogis)) {
    return(.tlogis_spike_breaks(object, pwindow))
  }
  numeric(0)
}

#' Whether a primary density is a given package primary
#'
#' True for the function itself or for a wrapper with its name attribute,
#' see [add_name_attribute()].
#'
#' @param dprimary A primary density function.
#'
#' @param primary A package primary density, such as [dtlogis()].
#'
#' @return Logical.
#'
#' @noRd
.is_primary <- function(dprimary, primary) {
  identical(dprimary, primary) ||
    identical(attr(dprimary, "name"), attr(primary, "name"))
}

#' Whether a pcens object has a given package primary
#'
#' As `.is_primary()` for its primary density, or by the primary part of its
#' class.
#'
#' @param object A `pcens` object.
#'
#' @inheritParams .is_primary
#'
#' @return Logical.
#'
#' @noRd
.uses_primary <- function(object, primary) {
  .is_primary(object$dprimary, primary) ||
    endsWith(class(object)[1L], paste0("_", attr(primary, "name")))
}

#' Method for step CDF delay with general primary event distribution
#'
#' Computes the analytic primary event censored CDF for a piecewise-constant
#' (step) delay distribution and an arbitrary primary event distribution
#' whose CDF \eqn{F_{primary}} is available via \code{object$pprimary}.
#'
#' The observation CDF is
#' \deqn{F_{obs}(q) = \int_0^{pwindow} F_{step}(q-p)\,dF_{primary}(p)}
#' Because \eqn{F_{step}} is piecewise constant, the integral reduces to
#' \deqn{F_{obs}(q) = \sum_k c_k \,[F_{primary}(p^{end}_k) -
#'   F_{primary}(p^{start}_k)]}
#' where \eqn{c_k} is the constant value of \eqn{F_{step}} on the
#' \eqn{k}-th sub-interval of the primary event window induced by the
#' step-function knots.
#' The partition is exact for any bin widths, so bins may be wider or
#' narrower than \code{pwindow}, and for boundaries that start below zero.
#'
#' Falls back to \code{pcens_cdf.default} when \code{use_numeric = TRUE}
#' or when no primary CDF is available on the object.
#'
#' @inheritParams pcens_cdf
#'
#' @family pcens
#'
#' @inherit pcens_cdf return
#'
#' @export
pcens_cdf.pcens_pdiscretestep <- function(
    object,
    q,
    pwindow,
    use_numeric = FALSE) {
  if (isTRUE(use_numeric)) {
    return(pcens_cdf.default(object, q, pwindow, use_numeric))
  }

  pprimary <- object$pprimary
  if (is.null(pprimary)) {
    return(pcens_cdf.default(object, q, pwindow, use_numeric))
  }

  boundaries <- object$args$boundaries
  pmf <- object$args$pmf

  if (is.null(boundaries) || is.null(pmf)) {
    stop(
      "boundaries and pmf are required for the step distribution.",
      call. = FALSE
    )
  }

  K <- length(pmf)
  cum_pmf <- cumsum(pmf)
  right_edges <- boundaries[-1L]
  primary_args <- object$primary_args

  # Evaluate F_primary(p) on [0, pwindow] via the stored pprimary function.
  # primary_args may contain r, shape, etc.; translate min/max to the
  # primary window.
  .F_primary <- function(p) {
    do.call(
      pprimary,
      c(list(q = p, min = 0, max = pwindow), primary_args)
    )
  }

  # Helper: evaluate F_step at a single point (right-continuous).
  .fstep <- function(x) {
    idx <- findInterval(x, right_edges, left.open = FALSE)
    if (idx == 0L) 0 else if (idx >= K) 1 else cum_pmf[idx]
  }

  result <- vapply(
    q,
    function(qi) {
      # Breakpoints in primary-time p where F_step(qi - p) changes value:
      # these are p = qi - right_edge[k], restricted to (0, pwindow).
      # Knots outside the window do not matter because F_step(qi - p) is
      # then constant on the whole sub-interval, whatever the bin width.
      p_knots <- qi - right_edges
      inside <- p_knots[p_knots > 0 & p_knots < pwindow]
      breaks <- sort(unique(c(0, inside, pwindow)))
      total <- 0
      for (j in seq_len(length(breaks) - 1L)) {
        a <- breaks[j]
        b <- breaks[j + 1L]
        mid <- 0.5 * (a + b)
        c_k <- .fstep(qi - mid)
        total <- total + c_k * (.F_primary(b) - .F_primary(a))
      }
      total
    },
    numeric(1)
  )

  pmin(1, pmax(0, result))
}

#' Method for hazard CDF delay with general primary event distribution
#'
#' Computes the analytic primary event censored CDF for a hazard-parameterised
#' piecewise-constant delay distribution. Converts hazards to a PMF via
#' [hazards_to_pmf()] then dispatches back through [pcens_cdf()] using a
#' freshly constructed step-distribution object. The same primary event
#' distribution and arguments are preserved.
#'
#' @inheritParams pcens_cdf
#'
#' @family pcens
#'
#' @inherit pcens_cdf return
#'
#' @export
pcens_cdf.pcens_pdiscretehazard <- function(
    object,
    q,
    pwindow,
    use_numeric = FALSE) {
  if (isTRUE(use_numeric)) {
    return(pcens_cdf.default(object, q, pwindow, use_numeric))
  }
  hazards <- object$args$hazards
  if (is.null(hazards)) {
    stop(
      "hazards are required for the hazard distribution.",
      call. = FALSE
    )
  }
  # `hazards_to_pmf()` is called exactly once per dispatch (cached into
  # `new_args$pmf`); the recursive `pcens_cdf()` call below then sweeps the
  # full q vector through the step method without re-running the
  # hazards->pmf conversion per element.
  new_args <- object$args
  new_args$hazards <- NULL
  new_args$pmf <- hazards_to_pmf(hazards)
  step_obj <- do.call(
    new_pcens,
    c(
      list(
        pdist = pdiscretestep,
        dprimary = object$dprimary,
        primary_args = object$dprimary_args,
        pprimary = object$pprimary
      ),
      new_args
    )
  )
  pcens_cdf(step_obj, q, pwindow, use_numeric)
}

#' Uniform primary event censored CDF from terms at the window ends
#'
#' For a delay with mean \eqn{E} and a uniform primary event window of width
#' \eqn{w}, the CDF at \eqn{d} is \eqn{(G(d) - G(q)) / w} with
#' \eqn{q = \max(d - w, L)} and \eqn{G(t) = t F(t) - E \tilde F(t)}.
#' \eqn{L} is the lower end of the delay support, \eqn{F} is the delay CDF
#' and \eqn{E \tilde F(t)} is the partial expectation
#' \eqn{\int_L^t x f(x) dx}.
#'
#' Delays at or below \eqn{L} give 0, delays of `Inf` give 1 and missing
#' delays are an error.
#' Zero-width windows give the delay CDF.
#' `q`, `pwindow` and the elements of `params` are recycled against each
#' other.
#'
#' @inheritParams pcens_cdf
#'
#' @param terms_fn Function of delays greater than or equal to `lower` and
#'  `params` returning \eqn{G}.
#'
#' @param upper_fn Function of delays greater than or equal to `lower` and
#'  `params` returning \eqn{H(t) = t S(t) - E \tilde S(t)}, where \eqn{S} and
#'  \eqn{\tilde S} are the upper tails of \eqn{F} and \eqn{\tilde F}.
#'
#' @param delay_cdf Function of delays and `params` returning the delay CDF.
#'
#' @param params Named list of delay parameters, including the delay mean
#'  \eqn{E} as `mean`.
#'
#' @param lower Lower end of the delay support, \eqn{L}: 0, or `-Inf` for
#'  a delay on the reals.
#'
#' @param survival Whether to also return the survival function, see
#'  [.uniform_window_ccdf()].
#'
#' @return Numeric vector of CDF values in \[0, 1\]. With
#'  `survival = TRUE` the survival function is in its `"ccdf"` attribute.
#'
#' @keywords internal
.pcens_cdf_uniform <- function(q, pwindow, terms_fn, upper_fn, delay_cdf,
                               params, lower = 0, survival = FALSE) {
  .check_pwindow(q, pwindow)
  if (length(q) == 0L) {
    return(numeric(0))
  }
  param_lengths <- lengths(params)
  n <- max(length(q), length(pwindow), param_lengths)
  if (any(n %% c(length(q), length(pwindow), param_lengths) != 0L)) {
    warning(
      "longer object length is not a multiple of shorter object length",
      call. = FALSE
    )
  }
  scalar_params <- all(param_lengths == 1L)
  share <- scalar_params && length(pwindow) == 1L
  q <- rep_len(q, n)
  pwindow <- rep_len(pwindow, n)
  if (!scalar_params) {
    params <- lapply(params, rep_len, n)
  }
  active <- q > lower & q < Inf
  exact <- active & pwindow == 0
  if (!any(exact) && all(active)) {
    result <- .uniform_window_cdf(
      q, pwindow, terms_fn, upper_fn, delay_cdf, params, share, lower
    )
  } else {
    result <- numeric(n)
    result[q == Inf] <- 1
    if (any(exact)) {
      result[exact] <- delay_cdf(q[exact], .index_params(params, exact))
      active <- active & !exact
    }
    if (any(active)) {
      result[active] <- .uniform_window_cdf(
        q[active], pwindow[active], terms_fn, upper_fn, delay_cdf,
        .index_params(params, active), share, lower
      )
    }
  }
  result <- pmin.int(1, pmax.int(0, result))
  if (survival) {
    attr(result, "ccdf") <- .uniform_window_ccdf(
      q, pwindow, upper_fn, params, share, lower, result
    )
  }
  result
}

#' Uniform primary survival function in the upper tail
#'
#' Where the survival function is below 1e-4 and the window starts above
#' the delay mean, the survival function is \eqn{(H(d) - H(d - w)) / w},
#' which keeps its relative precision in the upper tail. Elsewhere it is one
#' minus the CDF.
#'
#' @inheritParams .uniform_window_cdf
#'
#' @param d Delays.
#'
#' @param w Primary event windows, one per delay.
#'
#' @param cdf CDF values at `d`, one per delay.
#'
#' @return Numeric vector of survival function values, one per delay.
#'
#' @keywords internal
.uniform_window_ccdf <- function(d, w, upper_fn, params, share, lower, cdf) {
  ccdf <- 1 - cdf
  lo <- d - w
  upper <- cdf > 1 - .survival_tail & lo > lower & lo > params$mean & w > 0 &
    d <= .narrow_window_ratio * w
  if (any(upper)) {
    ccdf[upper] <- pmax.int(0, .uniform_endpoint_diff(
      upper_fn, d[upper], lo[upper], .index_params(params, upper), share
    ) / w[upper])
  }
  ccdf
}

#' Check the delays and windows of a uniform primary CDF
#'
#' @inheritParams pcens_cdf
#'
#' @return Invisible NULL if valid, otherwise stops with an error message.
#'
#' @keywords internal
.check_pwindow <- function(q, pwindow) {
  if (anyNA(q)) {
    stop("q must not contain missing values.", call. = FALSE)
  }
  if (length(pwindow) == 0L || anyNA(pwindow) || min(pwindow) < 0) {
    stop(
      "pwindow must be non-negative with no missing values.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Index vector delay parameters
#'
#' @inheritParams .pcens_cdf_uniform
#'
#' @param i Logical or integer index.
#'
#' @return `params` with each element longer than one indexed by `i`.
#'
#' @keywords internal
.index_params <- function(params, i) {
  lapply(params, function(x) if (length(x) == 1L) x else x[i])
}

# Delays more than this many windows wide may use the survival form
.upper_tail_ratio <- 1e3
# Delays more than this many windows wide use the mean of the delay CDF
.narrow_window_ratio <- 1e6
# Below this survival function masses are taken from the survival form, as
# a difference of CDFs loses more than 1e-12 of its relative precision per
# unit of delay
.survival_tail <- 1e-4

#' Uniform primary CDF for finite delays and positive windows
#'
#' @inheritParams .pcens_cdf_uniform
#'
#' @param d Finite delays above `lower`.
#'
#' @param w Primary event windows greater than zero, one per delay.
#'
#' @param share Whether terms may be shared between window ends, as in
#'  [.uniform_endpoint_diff()]. Only valid for a scalar window and scalar
#'  `params`.
#'
#' @return Numeric vector of CDF values, not clamped to \[0, 1\].
#'
#' @keywords internal
.uniform_window_cdf <- function(d, w, terms_fn, upper_fn, delay_cdf, params,
                                share, lower) {
  # Both forms lose about 1e-16 * d / w for narrow windows (1e-10 at the
  # cutoff), so the mean of the delay CDF over the window is used instead
  narrow <- d > .narrow_window_ratio * w
  if (any(narrow)) {
    if (all(narrow)) {
      return(.narrow_window_cdf(d, w, delay_cdf, params))
    }
    result <- numeric(length(d))
    result[narrow] <- .narrow_window_cdf(
      d[narrow], w[narrow], delay_cdf, .index_params(params, narrow)
    )
    result[!narrow] <- .uniform_window_cdf(
      d[!narrow], w[!narrow], terms_fn, upper_fn, delay_cdf,
      .index_params(params, !narrow), share, lower
    )
    return(result)
  }
  lo <- pmax.int(d - w, lower)
  # In the far upper tail G(d) - G(lo) cancels, unlike 1 - (H(d) - H(lo)) / w
  # with G(t) = t - mean - H(t). This only pays off past the delay mean.
  up <- lo > params$mean & d > .upper_tail_ratio * w
  if (!any(up)) {
    return(.uniform_endpoint_diff(terms_fn, d, lo, params, share) / w)
  }
  if (all(up)) {
    return(1 - .uniform_endpoint_diff(upper_fn, d, lo, params, share) / w)
  }
  result <- numeric(length(d))
  result[up] <- 1 - .uniform_endpoint_diff(
    upper_fn, d[up], lo[up], .index_params(params, up), share
  ) / w[up]
  result[!up] <- .uniform_endpoint_diff(
    terms_fn, d[!up], lo[!up], .index_params(params, !up), share
  ) / w[!up]
  result
}

#' Difference of terms between the ends of uniform primary windows
#'
#' Returns `fn(d, params) - fn(lo, params)`.
#' With `share = TRUE` and at least 64 delays, lower ends that equal a delay
#' reuse the terms at that delay, so `fn` is evaluated once per distinct
#' window end.
#' This is tried only when at least 3 of 6 sampled lower ends match a delay,
#' which skips the full match when few ends coincide, and used only when at
#' most half as many unmatched distinct lower ends as delays remain.
#'
#' @inheritParams .uniform_window_cdf
#'
#' @param fn Function of delays and `params`, such as `terms_fn` or
#'  `upper_fn`.
#'
#' @param lo Lower window ends, one per delay.
#'
#' @return Numeric vector of differences, one per delay.
#'
#' @keywords internal
.uniform_endpoint_diff <- function(fn, d, lo, params, share) {
  n <- length(d)
  # Matching costs more than it saves for short inputs
  if (share && n >= 64L) {
    probe <- round(seq.int(1, n, length.out = 6L))
    if (sum(lo[probe] %in% d) >= 3L) {
      idx <- match(lo, d)
      unmatched <- is.na(idx)
      extra <- unique(lo[unmatched])
      if (2L * length(extra) <= n) {
        idx[unmatched] <- n + match(lo[unmatched], extra)
        at_d <- fn(d, params)
        return(at_d - c(at_d, fn(extra, params))[idx])
      }
    }
  }
  fn(d, params) - fn(lo, params)
}

#' Mean of the delay CDF over narrow uniform primary windows
#'
#' Uses a 5 point Gauss-Legendre rule over \[d - w, d\].
#'
#' @inheritParams .uniform_window_cdf
#'
#' @return Numeric vector of CDF values, one per delay.
#'
#' @keywords internal
.narrow_window_cdf <- function(d, w, delay_cdf, params) {
  # Weights are halved so they sum to 1
  nodes <- c(-0.906179845938664, -0.5384693101056831, 0,
             0.5384693101056831, 0.906179845938664)
  gl_weights <- c(0.2369268850561891, 0.4786286704993665, 0.5688888888888889,
                  0.4786286704993665, 0.2369268850561891) / 2
  n <- length(d)
  half <- w / 2
  x <- rep(d - half, 5) + rep(nodes, each = n) * rep(half, 5)
  cdf <- delay_cdf(x, .index_params(params, rep(seq_len(n), 5)))
  drop(matrix(cdf, nrow = n) %*% gl_weights)
}

#' Method for Gamma delay with uniform primary
#'
#' @inheritParams pcens_cdf
#'
#' @family pcens
#'
#' @inherit pcens_cdf return
#'
#' @export
pcens_cdf.pcens_pgamma_dunif <- function(
  object,
  q,
  pwindow,
  use_numeric = FALSE
) {
  delay_args <- .delay_args(object, c("shape", "rate", "scale"), use_numeric)
  if (is.null(delay_args)) {
    return(pcens_cdf.default(object, q, pwindow, use_numeric))
  }
  shape <- delay_args$shape
  scale <- delay_args$scale
  rate <- delay_args$rate
  # if we don't have scale get from rate
  if (is.null(scale) && !is.null(rate)) {
    scale <- 1 / rate
  }
  if (is.null(shape)) {
    stop("shape parameter is required for Gamma distribution", call. = FALSE)
  }
  if (is.null(scale)) {
    stop(
      "scale or rate parameter is required for Gamma distribution",
      call. = FALSE
    )
  }

  # The partial expectation distribution is a gamma with shape + 1
  terms_fn <- function(t, p) {
    t * pgamma(t, p$shape, scale = p$scale) -
      p$mean * pgamma(t, p$shape + 1, scale = p$scale)
  }
  upper_fn <- function(t, p) {
    t * pgamma(t, p$shape, scale = p$scale, lower.tail = FALSE) -
      p$mean * pgamma(t, p$shape + 1, scale = p$scale, lower.tail = FALSE)
  }
  delay_cdf <- function(t, p) pgamma(t, p$shape, scale = p$scale)

  .pcens_cdf_uniform(
    q, pwindow, terms_fn, upper_fn, delay_cdf,
    list(shape = shape, scale = scale, mean = shape * scale),
    survival = isTRUE(object$survival)
  )
}

#' Method for Log-Normal delay with uniform primary
#'
#' @inheritParams pcens_cdf
#'
#' @family pcens
#'
#' @inherit pcens_cdf return
#'
#' @export
pcens_cdf.pcens_plnorm_dunif <- function(
  object,
  q,
  pwindow,
  use_numeric = FALSE
) {
  delay_args <- .delay_args(object, c("meanlog", "sdlog"), use_numeric)
  if (is.null(delay_args)) {
    return(pcens_cdf.default(object, q, pwindow, use_numeric))
  }
  mu <- delay_args$meanlog
  sigma <- delay_args$sdlog
  if (is.null(mu)) {
    stop(
      "meanlog parameter is required for Log-Normal distribution",
      call. = FALSE
    )
  }
  if (is.null(sigma)) {
    stop(
      "sdlog parameter is required for Log-Normal distribution",
      call. = FALSE
    )
  }

  # The partial expectation distribution has meanlog + sdlog^2, which gives
  # z - sdlog for the standardised log delay z. The mean can overflow where
  # its product with the CDF is finite, so the product is on the log scale.
  terms_fn <- function(t, p) {
    z <- (log(t) - p$mu) / p$sigma
    t * stats::pnorm(z) -
      exp(p$log_mean + stats::pnorm(z - p$sigma, log.p = TRUE))
  }
  upper_fn <- function(t, p) {
    z <- (log(t) - p$mu) / p$sigma
    t * stats::pnorm(z, lower.tail = FALSE) -
      p$mean * stats::pnorm(z - p$sigma, lower.tail = FALSE)
  }
  delay_cdf <- function(t, p) stats::plnorm(t, p$mu, p$sigma)

  log_mean <- mu + 0.5 * sigma^2
  .pcens_cdf_uniform(
    q, pwindow, terms_fn, upper_fn, delay_cdf,
    list(mu = mu, sigma = sigma, mean = exp(log_mean), log_mean = log_mean),
    survival = isTRUE(object$survival)
  )
}

#' Method for Weibull delay with uniform primary
#'
#' @inheritParams pcens_cdf
#'
#' @family pcens
#'
#' @inherit pcens_cdf return
#'
#' @importFrom stats pgamma
#'
#' @export
pcens_cdf.pcens_pweibull_dunif <- function(
  object,
  q,
  pwindow,
  use_numeric = FALSE
) {
  delay_args <- .delay_args(object, c("shape", "scale"), use_numeric)
  if (is.null(delay_args)) {
    return(pcens_cdf.default(object, q, pwindow, use_numeric))
  }
  shape <- delay_args$shape
  scale <- delay_args$scale
  if (is.null(shape)) {
    stop("shape parameter is required for Weibull distribution", call. = FALSE)
  }
  if (is.null(scale)) {
    stop("scale parameter is required for Weibull distribution", call. = FALSE)
  }

  # E[T] F~_T(t) = scale * gamma(a, x) with a = 1 + 1 / shape and
  # x = (t / scale)^shape, formed on the log scale from the regularised
  # pgamma to avoid overflow
  terms_fn <- function(t, p) {
    x <- (t / p$scale)^p$shape
    t * -expm1(-x) -
      p$scale * exp(pgamma(x, p$a, log.p = TRUE) + p$lgamma_a)
  }
  upper_fn <- function(t, p) {
    x <- (t / p$scale)^p$shape
    t * exp(-x) -
      p$scale * exp(
        pgamma(x, p$a, lower.tail = FALSE, log.p = TRUE) + p$lgamma_a
      )
  }
  delay_cdf <- function(t, p) -expm1(-(t / p$scale)^p$shape)

  a <- 1 + 1 / shape
  lgamma_a <- lgamma(a)
  .pcens_cdf_uniform(
    q, pwindow, terms_fn, upper_fn, delay_cdf,
    list(
      shape = shape, scale = scale, a = a, lgamma_a = lgamma_a,
      mean = scale * exp(lgamma_a)
    ),
    survival = isTRUE(object$survival)
  )
}

#' Method for generalised gamma delay with uniform primary
#'
#' Analytical solution for the generalised gamma distribution in the Stacy
#' parameterisation used by `flexsurv::pgengamma.orig()`, with parameters
#' `shape`, `scale` and `k`.
#' The delay CDF is \eqn{F_T(t) = P(k, (t / \theta)^a)} with \eqn{P} the
#' regularised lower incomplete gamma function, \eqn{a} the `shape` and
#' \eqn{\theta} the `scale`.
#' The mean is \eqn{E[T] = \theta \Gamma(k + 1/a) / \Gamma(k)} and the partial
#' expectation distribution is \eqn{\tilde F_T(t) = P(k + 1/a, (t / \theta)^a)},
#' so the solution generalises the gamma (`shape = 1`) and Weibull (`k = 1`)
#' cases.
#' See `vignette("analytic-solutions")` for the partial moment and
#' `vignette("why-it-works")` for the uniform primary solution.
#'
#' @inheritParams pcens_cdf
#'
#' @family pcens
#'
#' @inherit pcens_cdf return
#'
#' @export
#' @examplesIf requireNamespace("flexsurv", quietly = TRUE)
#' pcens_obj <- new_pcens(
#'   pdist = flexsurv::pgengamma.orig,
#'   dprimary = dunif,
#'   dprimary_args = list(min = 0, max = 1),
#'   shape = 1.5,
#'   scale = 2,
#'   k = 0.8
#' )
#' pcens_cdf(pcens_obj, q = c(1, 4, 8), pwindow = 1)
pcens_cdf.pcens_pgengamma.orig_dunif <- function(
  object,
  q,
  pwindow,
  use_numeric = FALSE
) {
  delay_args <- .delay_args(object, c("shape", "scale", "k"), use_numeric)
  if (is.null(delay_args)) {
    return(pcens_cdf.default(object, q, pwindow, use_numeric))
  }
  shape <- delay_args$shape
  scale <- delay_args$scale
  k <- delay_args$k
  if (is.null(shape)) {
    stop(
      "shape parameter is required for generalised gamma distribution",
      call. = FALSE
    )
  }
  if (is.null(scale)) {
    stop(
      "scale parameter is required for generalised gamma distribution",
      call. = FALSE
    )
  }
  if (is.null(k)) {
    stop(
      "k parameter is required for generalised gamma distribution",
      call. = FALSE
    )
  }

  return(.pcens_cdf_gengamma_unif(
    q, pwindow, shape, scale, k,
    survival = isTRUE(object$survival)
  ))
}

#' Method for generalised gamma (Prentice parameterisation) delay with
#' uniform primary
#'
#' Analytical solution for the generalised gamma distribution in the Prentice
#' parameterisation used by `flexsurv::pgengamma()`, with parameters `mu`,
#' `sigma` and `Q`.
#' For `Q > 0` this is mapped to the Stacy parameterisation of
#' [pcens_cdf.pcens_pgengamma.orig_dunif()] via `shape = Q / sigma`,
#' `scale = exp(mu) * Q^(2 * sigma / Q)` and `k = 1 / Q^2`.
#' For `Q <= 0` (the lognormal and reflected cases) the numerical
#' [pcens_cdf.default()] method is used.
#'
#' @inheritParams pcens_cdf
#'
#' @family pcens
#'
#' @inherit pcens_cdf return
#'
#' @export
pcens_cdf.pcens_pgengamma_dunif <- function(
  object,
  q,
  pwindow,
  use_numeric = FALSE
) {
  delay_args <- .delay_args(object, c("mu", "sigma", "Q"), use_numeric)
  p <- if (!is.null(delay_args)) .gengamma_stacy_params(delay_args)
  if (is.null(p)) {
    return(pcens_cdf.default(object, q, pwindow, use_numeric))
  }

  return(.pcens_cdf_gengamma_unif(
    q, pwindow,
    shape = p$shape, scale = p$scale, k = p$k, log_scale = p$log_scale,
    survival = isTRUE(object$survival)
  ))
}

#' Analytical primary event censored CDF for the generalised gamma
#'
#' Shared implementation for the Stacy parameterisation used by both
#' generalised gamma [pcens_cdf()] methods.
#'
#' @inheritParams pcens_cdf
#'
#' @param shape,scale,k Generalised gamma parameters in the Stacy
#'  parameterisation of `flexsurv::pgengamma.orig()`.
#'
#' @param log_scale Log of `scale`, for scales that underflow.
#'
#' @inheritParams .pcens_cdf_uniform
#'
#' @inherit pcens_cdf return
#'
#' @keywords internal
.pcens_cdf_gengamma_unif <- function(q, pwindow, shape, scale, k,
                                     log_scale = log(scale),
                                     survival = FALSE) {
  # On the log scale as the scale can underflow when k is large
  stacy_x <- function(t, p) exp(p$shape * (log(t) - p$log_scale))
  # The partial expectation distribution has shape k + 1 / shape
  terms_fn <- function(t, p) {
    x <- stacy_x(t, p)
    t * pgamma(x, p$k) - p$mean * pgamma(x, p$k_shift)
  }
  upper_fn <- function(t, p) {
    x <- stacy_x(t, p)
    t * pgamma(x, p$k, lower.tail = FALSE) -
      p$mean * pgamma(x, p$k_shift, lower.tail = FALSE)
  }
  delay_cdf <- function(t, p) pgamma(stacy_x(t, p), p$k)

  k_shift <- k + 1 / shape
  .pcens_cdf_uniform(
    q, pwindow, terms_fn, upper_fn, delay_cdf,
    list(
      shape = shape, log_scale = log_scale, k = k, k_shift = k_shift,
      mean = exp(log_scale + lgamma(1 / shape) - lbeta(k, 1 / shape))
    ),
    survival = survival
  )
}

#' Method for Exponential delay with uniform primary
#'
#' Analytical solution for the exponential distribution, which is the gamma
#' solution with `shape = 1` without the incomplete gamma function.
#' See `vignette("analytic-solutions")` for the derivation.
#'
#' @inheritParams pcens_cdf
#'
#' @family pcens
#'
#' @inherit pcens_cdf return
#'
#' @export
#' @examples
#' pcens_obj <- new_pcens(
#'   pdist = pexp,
#'   dprimary = dunif,
#'   primary_args = list(min = 0, max = 1),
#'   rate = 0.5
#' )
#' pcens_cdf(pcens_obj, q = c(1, 4, 8), pwindow = 1)
pcens_cdf.pcens_pexp_dunif <- function(
  object,
  q,
  pwindow,
  use_numeric = FALSE
) {
  delay_args <- .delay_args(object, "rate", use_numeric)
  if (is.null(delay_args)) {
    return(pcens_cdf.default(object, q, pwindow, use_numeric))
  }
  rate <- if (is.null(delay_args$rate)) 1 else delay_args$rate

  terms_fn <- function(t, p) .expon_shortfall(p$rate * t) * p$mean
  upper_fn <- function(t, p) -exp(-p$rate * t) * p$mean
  delay_cdf <- function(t, p) stats::pexp(t, p$rate)

  .pcens_cdf_uniform(
    q, pwindow, terms_fn, upper_fn, delay_cdf,
    list(rate = rate, mean = 1 / rate),
    survival = isTRUE(object$survival)
  )
}

#' Method for Normal delay with uniform primary
#'
#' Analytical solution for the normal distribution, which has support on
#' the reals.
#' The primary event window \eqn{[d - w_P, d]} is not clipped at zero.
#' See `vignette("analytic-solutions")` for the derivation.
#'
#' @inheritParams pcens_cdf
#'
#' @family pcens
#'
#' @inherit pcens_cdf return
#'
#' @export
#' @examples
#' pcens_obj <- new_pcens(
#'   pdist = pnorm,
#'   dprimary = dunif,
#'   primary_args = list(min = 0, max = 1),
#'   mean = 5,
#'   sd = 2
#' )
#' pcens_cdf(pcens_obj, q = c(-1, 2, 5, 8), pwindow = 1)
pcens_cdf.pcens_pnorm_dunif <- function(
  object,
  q,
  pwindow,
  use_numeric = FALSE
) {
  delay_args <- .delay_args(object, c("mean", "sd"), use_numeric)
  if (is.null(delay_args)) {
    return(pcens_cdf.default(object, q, pwindow, use_numeric))
  }
  mu <- if (is.null(delay_args$mean)) 0 else delay_args$mean
  sigma <- if (is.null(delay_args$sd)) 1 else delay_args$sd

  # Centre the delay, as the narrow window and upper tail forms are chosen
  # by the size of the delay. With mean 0, H(t) = t - G(t) = -sigma g(-z).
  terms_fn <- function(t, p) p$sigma * .norm_shortfall(t / p$sigma)
  upper_fn <- function(t, p) -p$sigma * .norm_shortfall(-t / p$sigma)
  delay_cdf <- function(t, p) stats::pnorm(t, 0, p$sigma)

  .pcens_cdf_uniform(
    q - mu, pwindow, terms_fn, upper_fn, delay_cdf,
    list(sigma = sigma, mean = 0), lower = -Inf,
    survival = isTRUE(object$survival)
  )
}

#' Method for Chi-square delay with uniform primary
#'
#' The chi-square distribution with `df` degrees of freedom is the gamma
#' distribution with `shape = df / 2` and `scale = 2`, so this uses
#' [pcens_cdf.pcens_pgamma_dunif()].
#' A non-central chi-square (`ncp` not zero) has no such form and uses the
#' numerical [pcens_cdf.default()] method.
#'
#' @inheritParams pcens_cdf
#'
#' @family pcens
#'
#' @inherit pcens_cdf return
#'
#' @export
#' @examples
#' pcens_obj <- new_pcens(
#'   pdist = pchisq,
#'   dprimary = dunif,
#'   primary_args = list(min = 0, max = 1),
#'   df = 4
#' )
#' pcens_cdf(pcens_obj, q = c(1, 4, 8), pwindow = 1)
pcens_cdf.pcens_pchisq_dunif <- function(
  object,
  q,
  pwindow,
  use_numeric = FALSE
) {
  delay_args <- .delay_args(object, c("df", "ncp"), use_numeric)
  if (is.null(delay_args)) {
    return(pcens_cdf.default(object, q, pwindow, use_numeric))
  }
  if (is.null(delay_args$df)) {
    stop("df parameter is required for Chi-square distribution", call. = FALSE)
  }

  object$pdist <- pgamma
  object$args <- list(shape = delay_args$df / 2, scale = 2)
  pcens_cdf.pcens_pgamma_dunif(object, q, pwindow)
}

#' Method for Beta delay with uniform primary
#'
#' Analytical solution for the beta distribution, which has support on
#' \eqn{[0, 1]}.
#' A non-central beta (`ncp` not zero) uses the numerical
#' [pcens_cdf.default()] method.
#'
#' @inheritParams pcens_cdf
#'
#' @family pcens
#'
#' @inherit pcens_cdf return
#'
#' @export
#' @examples
#' pcens_obj <- new_pcens(
#'   pdist = pbeta,
#'   dprimary = dunif,
#'   primary_args = list(min = 0, max = 1),
#'   shape1 = 2,
#'   shape2 = 3
#' )
#' pcens_cdf(pcens_obj, q = c(0.2, 0.6, 1.5), pwindow = 0.5)
pcens_cdf.pcens_pbeta_dunif <- function(
  object,
  q,
  pwindow,
  use_numeric = FALSE
) {
  delay_args <- .delay_args(
    object, c("shape1", "shape2", "ncp"), use_numeric
  )
  if (is.null(delay_args)) {
    return(pcens_cdf.default(object, q, pwindow, use_numeric))
  }
  a <- delay_args$shape1
  b <- delay_args$shape2
  if (is.null(a) || is.null(b)) {
    stop(
      "shape1 and shape2 parameters are required for Beta distribution",
      call. = FALSE
    )
  }

  # The partial expectation distribution is a beta with shape1 + 1.
  # The terms need no clamping, as they give G(t) = t - mean above 1.
  terms_fn <- function(t, p) {
    t * stats::pbeta(t, p$a, p$b) - p$mean * stats::pbeta(t, p$a + 1, p$b)
  }
  upper_fn <- function(t, p) {
    t * stats::pbeta(t, p$a, p$b, lower.tail = FALSE) -
      p$mean * stats::pbeta(t, p$a + 1, p$b, lower.tail = FALSE)
  }
  delay_cdf <- function(t, p) stats::pbeta(t, p$a, p$b)

  .pcens_cdf_uniform(
    q, pwindow, terms_fn, upper_fn, delay_cdf,
    list(a = a, b = b, mean = a / (a + b)),
    survival = isTRUE(object$survival)
  )
}

#' Method for Pareto delay with uniform primary
#'
#' Analytical solution for the type I Pareto distribution of
#' `extraDistr::ppareto()`, with shape `a` and scale (minimum) `b`.
#' The `extraDistr` package is needed to create the `pcens` object.
#' The solution holds for every shape, including shapes at or below 1 where
#' the mean is infinite.
#' See `vignette("analytic-solutions")` for the derivation.
#'
#' @inheritParams pcens_cdf
#'
#' @family pcens
#'
#' @inherit pcens_cdf return
#'
#' @export
#' @examplesIf requireNamespace("extraDistr", quietly = TRUE)
#' pcens_obj <- new_pcens(
#'   pdist = extraDistr::ppareto,
#'   dprimary = dunif,
#'   primary_args = list(min = 0, max = 1),
#'   a = 2.5,
#'   b = 0.5
#' )
#' pcens_cdf(pcens_obj, q = c(1, 4, 8), pwindow = 1)
pcens_cdf.pcens_ppareto_dunif <- function(
  object,
  q,
  pwindow,
  use_numeric = FALSE
) {
  delay_args <- .delay_args(object, c("a", "b"), use_numeric)
  if (is.null(delay_args)) {
    return(pcens_cdf.default(object, q, pwindow, use_numeric))
  }
  # extraDistr::ppareto() defaults
  a <- if (is.null(delay_args$a)) 1 else delay_args$a
  b <- if (is.null(delay_args$b)) 1 else delay_args$b

  log_ratio <- function(t, p) log(pmax(t, p$b) / p$b)
  # G(t) = b * (expm1(L) + expm1(-e L) / e) with L = log(t / b) and
  # e = a - 1, which is 0 at and below b
  terms_fn <- function(t, p) {
    l <- log_ratio(t, p)
    e <- rep_len(p$a - 1, length(t))
    u <- -e * l
    g <- expm1(l) - l * ifelse(u == 0, 1, expm1(u) / u)
    # The terms cancel for small L, so use the series
    # sum_{n >= 2} L^n / n! * (1 + (-1)^n e^(n - 1))
    small <- which(l * pmax(1, abs(e)) < 0.1)
    if (length(small) > 0L) {
      l_small <- l[small]
      e_small <- e[small]
      l_term <- l_small
      e_term <- 1
      series <- 0
      for (n in 2:14) {
        l_term <- l_term * l_small / n
        e_term <- e_term * e_small
        series <- series + l_term * (1 + (-1)^n * e_term)
      }
      g[small] <- series
    }
    p$b * g
  }
  # Used only above the mean, so a > 1 and t > b
  upper_fn <- function(t, p) {
    e <- p$a - 1
    -p$b * exp(-e * log_ratio(t, p)) / e
  }
  delay_cdf <- function(t, p) -expm1(-p$a * log_ratio(t, p))

  .pcens_cdf_uniform(
    q, pwindow, terms_fn, upper_fn, delay_cdf,
    list(a = a, b = b, mean = ifelse(a > 1, a * b / (a - 1), Inf)),
    survival = isTRUE(object$survival)
  )
}

#' Method for inverse gamma delay with uniform primary
#'
#' Analytical solution for the inverse gamma distribution of
#' `extraDistr::pinvgamma()`, with shape `alpha` and scale `beta`.
#' The `extraDistr` package is needed to create the `pcens` object.
#' The solution needs a finite mean, so shapes at or below 1 use the
#' numerical [pcens_cdf.default()] method.
#' See `vignette("analytic-solutions")` for the derivation.
#'
#' @inheritParams pcens_cdf
#'
#' @family pcens
#'
#' @inherit pcens_cdf return
#'
#' @export
#' @examplesIf requireNamespace("extraDistr", quietly = TRUE)
#' pcens_obj <- new_pcens(
#'   pdist = extraDistr::pinvgamma,
#'   dprimary = dunif,
#'   primary_args = list(min = 0, max = 1),
#'   alpha = 3,
#'   beta = 2
#' )
#' pcens_cdf(pcens_obj, q = c(1, 4, 8), pwindow = 1)
pcens_cdf.pcens_pinvgamma_dunif <- function(
  object,
  q,
  pwindow,
  use_numeric = FALSE
) {
  delay_args <- .delay_args(object, c("alpha", "beta"), use_numeric)
  if (is.null(delay_args)) {
    return(pcens_cdf.default(object, q, pwindow, use_numeric))
  }
  alpha <- delay_args$alpha
  if (is.null(alpha)) {
    stop(
      "alpha parameter is required for inverse gamma distribution",
      call. = FALSE
    )
  }
  # The solution needs the mean, which is infinite for alpha <= 1
  if (any(alpha <= 1)) {
    return(pcens_cdf.default(object, q, pwindow))
  }
  # extraDistr::pinvgamma() default
  scale <- if (is.null(delay_args$beta)) 1 else delay_args$beta

  # F_T(t; alpha, beta) is the upper tail of a gamma at beta / t, and the
  # partial expectation distribution is an inverse gamma with alpha - 1
  terms_fn <- function(t, p) {
    x <- p$beta / t
    t * pgamma(x, p$alpha, lower.tail = FALSE) -
      p$mean * pgamma(x, p$alpha - 1, lower.tail = FALSE)
  }
  upper_fn <- function(t, p) {
    x <- p$beta / t
    t * pgamma(x, p$alpha) - p$mean * pgamma(x, p$alpha - 1)
  }
  delay_cdf <- function(t, p) {
    pgamma(p$beta / t, p$alpha, lower.tail = FALSE)
  }

  .pcens_cdf_uniform(
    q, pwindow, terms_fn, upper_fn, delay_cdf,
    list(alpha = alpha, beta = scale, mean = scale / (alpha - 1)),
    survival = isTRUE(object$survival)
  )
}

#' Method for inverse chi-square delay with uniform primary
#'
#' The inverse chi-square distribution of `extraDistr::pinvchisq()` with
#' `nu` degrees of freedom is the inverse gamma distribution with
#' `alpha = nu / 2` and `beta = 1 / 2`.
#' With a scale `tau` it is the scaled inverse chi-square distribution, with
#' `beta = nu * tau / 2`.
#' Both use [pcens_cdf.pcens_pinvgamma_dunif()], so `nu` at or below 2 uses
#' the numerical [pcens_cdf.default()] method.
#'
#' @inheritParams pcens_cdf
#'
#' @family pcens
#'
#' @inherit pcens_cdf return
#'
#' @export
#' @examplesIf requireNamespace("extraDistr", quietly = TRUE)
#' pcens_obj <- new_pcens(
#'   pdist = extraDistr::pinvchisq,
#'   dprimary = dunif,
#'   primary_args = list(min = 0, max = 1),
#'   nu = 5
#' )
#' pcens_cdf(pcens_obj, q = c(0.5, 1, 4), pwindow = 1)
pcens_cdf.pcens_pinvchisq_dunif <- function(
  object,
  q,
  pwindow,
  use_numeric = FALSE
) {
  delay_args <- .delay_args(object, c("nu", "tau"), use_numeric)
  if (is.null(delay_args)) {
    return(pcens_cdf.default(object, q, pwindow, use_numeric))
  }
  nu <- delay_args$nu
  if (is.null(nu)) {
    stop(
      "nu parameter is required for inverse chi-square distribution",
      call. = FALSE
    )
  }
  if (any(nu <= 2)) {
    return(pcens_cdf.default(object, q, pwindow))
  }
  tau <- if (is.null(delay_args$tau)) 1 / nu else delay_args$tau

  object$args <- list(alpha = nu / 2, beta = nu * tau / 2)
  pcens_cdf.pcens_pinvgamma_dunif(object, q, pwindow)
}

#' Delay distribution arguments an analytical solution handles
#'
#' @inheritParams pcens_cdf
#'
#' @param allowed Character vector of the argument names the solution uses.
#'
#' @return The delay arguments, or `NULL` if the numerical method should be
#'  used.
#'
#' @keywords internal
.delay_args <- function(object, allowed, use_numeric = FALSE) {
  if (isTRUE(use_numeric)) {
    return(NULL)
  }
  delay_args <- object$args
  if (length(delay_args) == 0L) {
    return(delay_args)
  }
  if (
    is.null(names(delay_args)) || !all(names(delay_args) %in% allowed) ||
      !isTRUE(all(delay_args[["ncp"]] == 0))
  ) {
    return(NULL)
  }
  delay_args
}

#' Evaluate x - 1 + exp(-x) for x >= 0
#'
#' A series is used for `x < 0.1` where the direct form cancels.
#'
#' @param x Non-negative numeric vector.
#'
#' @return Vector of `x - 1 + exp(-x)`.
#'
#' @keywords internal
.expon_shortfall <- function(x) {
  out <- x + expm1(-x)
  small <- which(x < 0.1)
  if (length(small) > 0L) {
    # x^2 / 2 * sum_k 2 (-x)^k / (k + 2)!
    xs <- x[small]
    term <- 1
    series <- 1
    for (k in 1:10) {
      term <- term * -xs / (k + 2)
      series <- series + term
    }
    out[small] <- xs^2 / 2 * series
  }
  out
}

#' Evaluate `z * pnorm(z) + dnorm(z)`, stably for very negative `z`
#'
#' @param z Numeric vector of standardised values.
#'
#' @return Vector of `z * pnorm(z) + dnorm(z)`.
#'
#' @keywords internal
.norm_shortfall <- function(z) {
  out <- stats::dnorm(z) + z * stats::pnorm(z)
  far <- which(z < -10)
  if (length(far) > 0L) {
    # The direct form cancels, so use the asymptotic series
    # dnorm(z) / z^2 * sum_n (-1)^n (2n + 1)!! / z^(2n)
    zf <- z[far]
    y <- 1 / zf^2
    term <- 1
    series <- 1
    for (k in 1:20) {
      term <- term * -(2 * k + 1) * y
      series <- series + term
    }
    out[far] <- stats::dnorm(zf) * y * series
  }
  out
}
