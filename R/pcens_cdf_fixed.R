#' Primary event censored CDF using fixed quadrature
#'
#' Uses midpoint or composite Simpson integration for a
#' supplied primary density and delay CDF.
#' The integration weights are normalised to sum to one.
#'
#' @param object A pcens object with fixed quadrature settings.
#' @param q Evaluation points.
#' @param pwindow Primary event window.
#' @noRd
.pcens_cdf_fixed <- function(object, q, pwindow) {
  if (!length(q)) {
    return(numeric())
  }

  if (length(pwindow) != 1L || !is.finite(pwindow) ||
      pwindow <= 0) {
    stop("Fixed quadrature needs one positive primary window.",
         call. = FALSE)
  }

  config <- object$fixed_quadrature
  m <- config$n_subintervals

  if (config$method == "midpoint") {
    nodes <- pwindow * (seq_len(m) - 0.5) / m
    weights <- rep(pwindow / m, m)

  } else if (config$method == "simpson") {
    nodes <- pwindow * (0:m) / m
    weights <- c(1, rep(c(4, 2), length.out = m - 1L), 1) *
      pwindow / (3 * m)

  } else {
    stop("Unknown fixed quadrature method.", call. = FALSE)
  }

  density <- do.call(
    object$dprimary,
    c(list(x = nodes, min = 0, max = pwindow),
      object$primary_args)
  )

  if (length(density) != length(nodes)) {
    stop("Unexpected primary density output length.",
         call. = FALSE)
  }

  weights <- weights * density
  total <- sum(weights)

  if (any(!is.finite(weights) | weights < 0) ||
      !is.finite(total) || total <= 0) {
    stop("Fixed quadrature could not resolve the primary density.",
         call. = FALSE)
  }

  weights <- weights / total

  evaluate <- function(at, args) {
    values <- do.call(
      object$pdist,
      c(list(q = as.vector(outer(at, nodes, "-"))), args)
    )

    if (length(values) != length(at) * length(nodes)) {
      stop("Unexpected delay CDF output length.",
           call. = FALSE)
    }

    pmin(1, pmax(0,
                 drop(matrix(values, nrow = length(at)) %*% weights)
    ))
  }

  result <- evaluate(q, object$args)

  # Retain upper-tail precision where the delay CDF supports it.
  # Use the same fixed quadrature rule, not adaptive integration.
  if (isTRUE(object$survival)) {
    ccdf <- 1 - result
    tail_rows <- which(ccdf < .survival_tail & is.finite(q))

    if (length(tail_rows) &&
        "lower.tail" %in% names(formals(object$pdist))) {
      upper_args <- object$args
      upper_args$lower.tail <- FALSE
      ccdf[tail_rows] <- evaluate(q[tail_rows], upper_args)
    }

    attr(result, "ccdf") <- ccdf
  }

  result
}