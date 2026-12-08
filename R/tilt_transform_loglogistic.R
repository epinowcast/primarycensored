# Tilt transform of a log-logistic delay
#
# With A = (t / scale)^shape and the partial moment ratio r_a(A) of
# `.loglogistic_ratio()`, the partial moments are
# int_0^t u^n f(u) du = t^n F(t) r_{n / shape}(A), so
#   T_f(xi; t) = F(t) sum_n (xi t)^n / n! r_{n / shape}(A).
# r_a decreases in a from r_0 = 1, so the terms are bounded by those of
# exp(xi t). They alternate for negative xi and are summed as the Stacy
# series is, see `.stacy_series()`. The total diverges for xi > 0, so the
# upper transform is `Inf` there, and it has no closed form for xi < 0, so it
# is `NaN` there.
#
# `.loglogistic_series()` keeps its own copy of the summation loop of
# `.stacy_series()`. The Stacy loop sums a first term that is the log CDF and
# can underflow, while here the CDF is factored out so the first term is 1.
# The Stan and C++ series mirror each loop in the same way.

#' Log-logistic shape and scale for the tilt transform
#'
#' @param object A `pcens` object with a log-logistic delay.
#'
#' @return A list with `shape` and `scale`, or `NULL` unless both are single
#'   finite numbers with a shape of at least `.loglogistic_floor_shape` and a
#'   positive scale.
#'
#' @noRd
.loglogistic_tilt_params <- function(object) {
  p <- .loglogistic_shape_scale(object)
  ok <- length(p$shape) == 1L && length(p$scale) == 1L &&
    is.finite(p$shape) && is.finite(p$scale) &&
    p$shape >= .loglogistic_floor_shape && p$scale > 0
  if (!ok) {
    return(NULL)
  }
  p
}

#' Partial moment ratio series of the tilt transform of a log-logistic delay
#'
#' @param t Numeric vector of positive points.
#'
#' @param xi Tilt, finite and not zero.
#'
#' @param shape,scale Log-logistic parameters.
#'
#' @return Numeric vector of log transforms with the attribute `log_loss`, the
#'   log of the sum of the absolute terms over the result. Both are `NaN`
#'   where that factor is more than `.exptilt_max_loss`, `|xi| t` is 400 or
#'   more, or 400 terms do not converge.
#'
#' @noRd
.loglogistic_series <- function(t, xi, shape, scale) {
  log_A <- shape * (log(t) - log(scale))
  log_cdf <- stats::plogis(log_A, log.p = TRUE)
  alternating <- xi < 0
  log_w <- log(abs(xi) * t)
  w <- exp(log_w)
  log_max_loss <- log(.exptilt_max_loss)
  m <- length(t)
  log_pos <- log_neg <- rep(-Inf, m)
  out <- rep(NaN, m)
  log_loss <- rep(NaN, m)
  active <- which(w < .stacy_max_terms)
  n_first <- 0L
  while (length(active) > 0L && n_first <= .stacy_max_terms) {
    n <- n_first:min(n_first + .stacy_block - 1L, .stacy_max_terms)
    n_active <- length(active)
    log_terms <- log(.loglogistic_ratio(n / shape, log_A[active])) +
      outer(log_w[active], n) -
      matrix(lgamma(n + 1), n_active, length(n), byrow = TRUE)
    negative <- alternating & n %% 2L == 1L
    log_pos[active] <- .log_sum_exp(
      log_pos[active], .row_log_sum_exp(log_terms[, !negative, drop = FALSE])
    )
    log_neg[active] <- .log_sum_exp(
      log_neg[active], .row_log_sum_exp(log_terms[, negative, drop = FALSE])
    )
    log_abs <- .log_sum_exp(log_pos[active], log_neg[active])
    n_last <- max(n)
    n_first <- n_last + 1L
    # The first term is 1, and the transform is at most the CDF for negative
    # xi
    too_lossy <- alternating & log_abs > log_max_loss
    converged <- !too_lossy & n_last + 1 > w[active] &
      log_terms[, length(n)] + log_w[active] -
        log(pmax(n_last + 1 - w[active], 0)) < log_abs + log(1e-17)
    # Terms that are not numbers stop the series, which leaves it NaN
    failed <- is.na(converged) | is.na(too_lossy)
    converged[failed] <- FALSE
    too_lossy[failed] <- TRUE
    done <- active[converged]
    if (length(done) > 0L) {
      result <- .stacy_sum(log_pos[done], log_neg[done], log_max_loss)
      out[done] <- log_cdf[done] + result
      log_loss[done] <- attr(result, "log_loss")
    }
    active <- active[!converged & !too_lossy]
  }
  structure(out, log_loss = log_loss)
}

#' Log tilt transform of a log-logistic delay
#'
#' @inheritParams .loglogistic_series
#'
#' @param upper If `TRUE` return the transform over `(t, Inf)`.
#'
#' @return Numeric vector of log transforms with the attribute `log_loss`.
#'
#' @noRd
.loglogistic_log_transform <- function(t, xi, shape, scale, upper) {
  log_loss <- rep(0, length(t))
  if (upper && xi != 0) {
    value <- if (xi > 0) Inf else NaN
    return(structure(rep(value, length(t)), log_loss = log_loss))
  }
  out <- rep(if (upper) 0 else -Inf, length(t))
  positive <- which(!is.na(t) & t > 0)
  if (length(positive) == 0L) {
    return(structure(out, log_loss = log_loss))
  }
  if (xi == 0) {
    log_A <- shape * (log(t[positive]) - log(scale))
    out[positive] <- stats::plogis(
      if (upper) -log_A else log_A,
      log.p = TRUE
    )
  } else {
    series <- .loglogistic_series(t[positive], xi, shape, scale)
    out[positive] <- series
    log_loss[positive] <- attr(series, "log_loss")
  }
  structure(out, log_loss = log_loss)
}

#' Log moments of a log-logistic delay about a point
#'
#' From the partial moments `t^j F(t) r_{j / shape}(A)`, see
#' [.moments_from_partial()].
#'
#' @param t Numeric vector of finite points.
#'
#' @inheritParams .loglogistic_series
#'
#' @return A matrix with columns `G1`, `G2` and `G3`, `-Inf` for `t <= 0`.
#'
#' @noRd
.loglogistic_moments <- function(t, shape, scale) {
  positive <- t > 0
  tp <- pmax(t, 0)
  log_t <- log(tp)
  log_A <- shape * (log_t - log(scale))
  log_cdf <- stats::plogis(log_A, log.p = TRUE)
  log_r <- matrix(-Inf, length(t), 4L)
  if (any(positive)) {
    log_r[positive, ] <- log(.loglogistic_ratio((0:3) / shape, log_A[positive]))
  }
  log_m <- function(j) j * log_t + log_cdf + log_r[, j + 1L]
  moments <- .moments_from_partial(
    log_t, log_m(0), log_m(1), log_m(2), log_m(3)
  )
  moments[!positive, ] <- -Inf
  moments
}

#' @exportS3Method
.pcens_tilt_lower.pcens_pllogis <- function(object) {
  0
}

#' @exportS3Method
.pcens_tilt_available.pcens_pllogis <- function(object, xi) {
  !is.null(.loglogistic_tilt_params(object))
}

#' @exportS3Method
.pcens_tilt_transform.pcens_pllogis <- function(object, t, xi, upper) {
  p <- .loglogistic_tilt_params(object)
  .tilt_transform_by_xi(t, xi, function(t, x) {
    .loglogistic_log_transform(t, x, p$shape, p$scale, upper)
  })
}

#' @exportS3Method
.pcens_tilt_moments.pcens_pllogis <- function(object, t) {
  p <- .loglogistic_tilt_params(object)
  .loglogistic_moments(t, p$shape, p$scale)
}
