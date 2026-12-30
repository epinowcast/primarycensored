#' Compute primary event censored PMF
#'
#' Computes the primary event censored PMF for a `pcens` object as created
#' by [new_pcens()]. Secondary event windows and truncation are handled as in
#' [dprimarycensored()].
#'
#' @inheritParams dprimarycensored
#'
#' @param object A `pcens` object as created by [new_pcens()].
#'
#' @param ... Additional arguments passed to methods.
#'
#' @inherit dprimarycensored return
#'
#' @family pcens
#'
#' @export
pcens_pmf <- function(
  object,
  x,
  pwindow,
  swindow = 1,
  L = -Inf,
  D = Inf,
  log = FALSE,
  ...
) {
  UseMethod("pcens_pmf")
}

#' Default method for computing primary event censored PMF
#'
#' Computes the PMF by differencing [pcens_cdf()] at `x` and
#' `min(x + swindow, D)`, normalised over \[L, D\]. Where `swindow = 0` the
#' primary event censored density at `x` is returned instead. Where almost no
#' delay is below `D`, the masses are calculated on the log scale if the
#' delay's CDF has a `log.p` argument. See [dprimarycensored()] for the
#' details.
#'
#' @inheritParams pcens_pmf
#' @inheritParams dprimarycensored
#'
#' @inherit dprimarycensored return
#'
#' @family pcens
#'
#' @export
#' @examples
#' obj <- new_pcens(
#'   pdist = pgamma, dprimary = dunif,
#'   primary_args = list(min = 0, max = 1),
#'   shape = 3, scale = 2
#' )
#' pcens_pmf(obj, x = 0:9, pwindow = 1, D = 10)
pcens_pmf.default <- function(
  object,
  x,
  pwindow,
  swindow = 1,
  L = -Inf,
  D = Inf,
  log = FALSE,
  ...
) {
  if (!inherits(object, "pcens")) {
    stop(
      "object must be a pcens object as created by new_pcens().",
      call. = FALSE
    )
  }
  .check_truncation_bounds(L, D, vector = TRUE)
  n <- length(x)
  .check_setting_lengths(
    n, list(pwindow = pwindow, swindow = swindow, L = L, D = D), "x"
  )
  if (n == 0) {
    return(numeric(0))
  }

  if (any(x < L)) {
    below <- which(x < L)
    i <- below[which.min(x[below])]
    stop(
      "Some values of x are below L. Minimum x is ", x[i],
      " and L is ", rep_len(L, n)[i],
      if (length(L) > 1) c(" (row ", i, ")"),
      ". Resolve this by filtering x to only include values >= L.",
      call. = FALSE
    )
  }

  if (any(is.finite(D) & x >= D)) {
    above <- which(is.finite(D) & x >= D)
    i <- above[which.max(x[above])]
    stop(
      "Upper truncation point is greater than D. Maximum x is ", x[i],
      " and D is ", rep_len(D, n)[i],
      if (length(D) > 1) c(" (row ", i, ")"),
      ". Under truncation at D no event with latent value >= D is ",
      "observable; resolve this by filtering x to values strictly less than D.",
      call. = FALSE
    )
  }

  # Clip the upper end of each secondary interval at D
  upper <- x + swindow
  if (any(upper > D)) {
    clipped <- which(upper > D)
    i <- clipped[which.max(upper[clipped])]
    message(
      "Upper truncation point is greater than D. It is ", upper[i],
      " and D is ", rep_len(D, n)[i],
      if (length(D) > 1) c(" (row ", i, ")"),
      "; clipping the upper end of secondary intervals at D."
    )
    upper <- pmin(upper, D)
  }

  # Rows with a zero-width secondary window contribute a density, so their
  # interval ends are set to -Inf, which needs no CDF evaluation
  exact <- swindow == 0
  lower <- x
  if (any(exact)) {
    exact <- rep_len(exact, n)
    lower[exact] <- -Inf
    upper[exact] <- -Inf
  }
  cdf <- .pcens_cdf_pooled(
    object, list(lower, upper, L, D), pwindow,
    survival = TRUE
  )
  result <- cdf[[2]] - cdf[[1]]
  # In the upper tail the CDF difference cancels, the survival one does not.
  # Elsewhere past the median the two are equal.
  ccdf <- attr(cdf, "ccdf")
  upper_half <- which(cdf[[1]] > 0.5)
  result[upper_half] <- (ccdf[[1]] - ccdf[[2]])[upper_half]
  if (any(exact)) {
    pwindow <- rep_len(pwindow, n)
    row_args <- .row_args(object, n)
    keys <- lapply(unname(unlist(row_args, recursive = FALSE)), `[`, exact)
    for (rows in do.call(.row_groups, c(list(pwindow[exact]), keys))) {
      rows <- which(exact)[rows]
      result[rows] <- .pcens_density(
        .row_object(object, row_args, rows[1]), x[rows], pwindow[rows[1]]
      )
    }
  }

  # Normalise by F(D) - F(L), skipped when it is 1 without truncation
  normaliser <- cdf[[4]] - cdf[[3]]
  upper_L <- which(rep_len(cdf[[3]] > 0.5, length(normaliser)))
  normaliser[upper_L] <- (ccdf[[3]] - ccdf[[4]])[upper_L]
  if (any(normaliser != 1)) {
    result <- result / normaliser
    # No mass is left between L and D at double precision
    result[rep_len(normaliser == 0, length(result))] <- 0
    # Nor are the masses precise when almost none is below D
    small <- which(
      rep_len(normaliser < .pcens_min_normaliser, n) &
        rep_len(cdf[[4]] < 0.5, n) & !exact
    )
    if (length(small) > 0 && .has_log_cdf(object)) {
      result[small] <- .pcens_small_pmf(
        object, lower[small], upper[small],
        rep_len(pwindow, n)[small], rep_len(L, n)[small],
        rep_len(D, n)[small], small, n
      )
    }
  }
  result <- pmax(0, result)

  if (log) {
    return(log(result))
  } else {
    return(result)
  }
}

# Probability between L and D below which the PMF is calculated on the log
# scale. Both ways agree above it.
.pcens_min_normaliser <- 1e-100

#' Whether the delay CDF can be returned on the log scale
#'
#' @param object A `pcens` object.
#'
#' @return `TRUE` if the CDF has a `log.p` argument.
#'
#' @keywords internal
.has_log_cdf <- function(object) {
  "log.p" %in% names(formals(args(object$pdist)))
}

#' Primary event censored PMF where almost no delay is below D
#'
#' The masses and the probability between `L` and `D` are differences of
#' [.pcens_log_cdf()], so their ratio is kept when they are too small for a
#' double.
#'
#' @param object A `pcens` object.
#'
#' @param lower,upper,pwindow,L,D Values for each row.
#'
#' @param rows The numbers of these rows, for parameters given per row.
#'
#' @param n The number of rows these parameters have.
#'
#' @return A numeric vector of masses, 0 where no delay is below `D` even on
#'   the log scale.
#'
#' @keywords internal
.pcens_small_pmf <- function(object, lower, upper, pwindow, L, D, rows, n) {
  row_args <- .row_args(object, n)
  keys <- lapply(unname(unlist(row_args, recursive = FALSE)), `[`, rows)
  out <- numeric(length(rows))
  for (i in do.call(.row_groups, c(list(pwindow), keys))) {
    at <- .row_object(object, row_args, rows[i[1]])
    points <- c(lower[i], upper[i], L[i], D[i])
    unique_points <- unique(points)
    log_cdf <- .pcens_log_cdf(at, unique_points, pwindow[i[1]])
    log_cdf <- matrix(log_cdf[match(points, unique_points)], ncol = 4)
    # Every value is relative to F(D), the largest
    relative <- exp(log_cdf - log_cdf[, 4])
    mass <- (relative[, 2] - relative[, 1]) / (1 - relative[, 3])
    mass[!is.finite(mass)] <- 0
    out[i] <- mass
  }
  out
}

#' Log of the delay CDF
#'
#' [stats::pweibull()] gives `-Inf` where the CDF is too small for a double,
#' so its leading term is used far into the lower tail.
#'
#' @param object A `pcens` object whose delay CDF has a `log.p` argument.
#'
#' @param q Vector of points.
#'
#' @return A numeric vector of log CDF values.
#'
#' @keywords internal
.delay_log_cdf <- function(object, q) {
  out <- do.call(object$pdist, c(list(q), object$args, list(log.p = TRUE)))
  if (inherits(object, "pcens_pweibull") && !is.null(object$args$scale)) {
    log_hazard <- object$args$shape * log(pmax(q, 0) / object$args$scale)
    # The next term is smaller by a factor of the cumulative hazard
    small <- which(log_hazard < log(.Machine$double.eps))
    out[small] <- log_hazard[small]
  }
  out
}

#' Log of the primary event censored CDF in the lower tail
#'
#' Integrates the delay CDF, relative to its value at the start of the
#' primary window, against the primary event density. The delay CDF falls
#' over the window, often within a small part of it, so the integral stops
#' where it has fallen by a factor of `exp(-60)`.
#'
#' @param object A `pcens` object whose delay CDF has a `log.p` argument.
#'
#' @param q Vector of finite or infinite points.
#'
#' @param pwindow Primary event window.
#'
#' @return A numeric vector of log CDF values.
#'
#' @keywords internal
.pcens_log_cdf <- function(object, q, pwindow) {
  log_delay <- function(x) .delay_log_cdf(object, x)
  top <- log_delay(q)
  if (.is_exact_window(pwindow)) {
    return(top)
  }
  vapply(seq_along(q), function(i) {
    if (!is.finite(top[i]) || is.infinite(q[i])) {
      return(top[i])
    }
    fallen <- function(p) log_delay(q[i] - p) - top[i]
    last <- pwindow
    if (fallen(last) < -60) {
      first <- 0
      for (step in seq_len(60)) {
        middle <- (first + last) / 2
        if (fallen(middle) < -60) last <- middle else first <- middle
      }
    }
    integrand <- function(p) {
      exp(fallen(p)) * do.call(
        object$dprimary,
        c(list(x = p, min = 0, max = pwindow), object$primary_args)
      )
    }
    top[i] + log(stats::integrate(
      integrand,
      lower = 0, upper = last, rel.tol = 1e-10
    )$value)
  }, numeric(1))
}

#' Primary event censored CDF at pooled points
#'
#' Evaluates [pcens_cdf()] once at the unique finite points of each set of
#' rows sharing a `pwindow` and the values of any distribution parameters
#' given per row, as the CDF depends on no other setting.
#'
#' @param object A `pcens` object.
#'
#' @param points List of numeric vectors of points, recycled with `pwindow`.
#'
#' @param pwindow Primary event window.
#'
#' @inheritParams pcens_cdf
#'
#' @param survival Whether to also return the survival function. It keeps
#'   its relative precision in the upper tail where the method has such a
#'   form, and is one minus the CDF otherwise.
#'
#' @return A list like `points` of CDF values, which are 0 at `-Inf` and 1
#'   at `Inf`. With `survival = TRUE` a list like it of survival function
#'   values is in its `"ccdf"` attribute.
#'
#' @keywords internal
.pcens_cdf_pooled <- function(object, points, pwindow,
                              use_numeric = FALSE, survival = FALSE) {
  n <- max(lengths(c(points, list(pwindow))))
  row_args <- .row_args(object, n)
  keys <- unname(unlist(row_args, recursive = FALSE))
  if (length(pwindow) > 1L || length(keys) > 0L) {
    pwindow <- rep_len(pwindow, n)
    # Single points, such as L and D, are kept as they are in every batch
    vary <- lengths(points) > 1L
    points[vary] <- lapply(points[vary], rep_len, n)
    cdf <- rep(list(numeric(n)), length(points))
    ccdf <- if (survival) cdf
    for (rows in do.call(.row_groups, c(list(pwindow), keys))) {
      batch <- points
      batch[vary] <- lapply(points[vary], `[`, rows)
      batch <- .pcens_cdf_pooled(
        .row_object(object, row_args, rows[[1L]]), batch,
        pwindow[[rows[[1L]]]], use_numeric, survival
      )
      for (k in seq_along(cdf)) {
        cdf[[k]][rows] <- batch[[k]]
        if (survival) {
          ccdf[[k]][rows] <- attr(batch, "ccdf")[[k]]
        }
      }
    }
    attr(cdf, "ccdf") <- ccdf
    return(cdf)
  }
  all_points <- unlist(points, use.names = FALSE)
  pts <- unique(all_points)
  # Infinite points are not evaluated, as some analytical methods give NaN
  finite <- !is.infinite(pts)
  cdf <- as.numeric(pts == Inf)
  ccdf <- if (survival) 1 - cdf
  if (any(finite)) {
    if (survival) {
      object$survival <- TRUE
    }
    values <- pcens_cdf(object, pts[finite], pwindow, use_numeric)
    cdf[finite] <- values
    if (survival) {
      ccdf[finite] <- if (is.null(attr(values, "ccdf"))) {
        1 - values
      } else {
        attr(values, "ccdf")
      }
    }
  }
  if (length(pts) < length(all_points)) {
    index <- match(all_points, pts)
    cdf <- cdf[index]
    ccdf <- ccdf[index]
  }
  result <- .split_points(cdf, points)
  if (survival) {
    attr(result, "ccdf") <- .split_points(ccdf, points)
  }
  result
}

#' Split values back into a list like the points they were computed at
#'
#' @param values Numeric vector with one value per element of
#'   `unlist(points)`.
#'
#' @param points List of numeric vectors of points.
#'
#' @return A list like `points` of the values.
#'
#' @keywords internal
.split_points <- function(values, points) {
  if (length(values) == length(points)) {
    return(as.list(values))
  }
  done <- 0
  for (k in seq_along(points)) {
    len <- length(points[[k]])
    points[[k]] <- values[done + seq_len(len)]
    done <- done + len
  }
  points
}

#' Distribution parameters given per row
#'
#' A parameter is given per row when its length is the number of rows, `n`,
#' and above 1.
#' Other lengths are passed to the distribution functions as they are, as
#' are all parameters of a function with a `vector_param` attribute, such
#' as [pdiscretestep()], which takes whole vectors.
#'
#' @param object A `pcens` object.
#'
#' @param n Number of rows.
#'
#' @return A list of the delay (`args`) and primary (`primary_args`)
#'   parameters of `object` given per row, each named, with unnamed
#'   parameters named by their position in the form `args[[2]]`.
#'
#' @keywords internal
.row_args <- function(object, n) {
  sets <- list(args = object$pdist, primary_args = object$dprimary)
  lapply(setNames(nm = names(sets)), function(set) {
    x <- object[[set]]
    if (n <= 1L || length(x) == 0L ||
      !is.null(attr(sets[[set]], "vector_param"))) {
      return(list())
    }
    nms <- names(x)
    if (is.null(nms)) nms <- character(length(x))
    unnamed <- !nzchar(nms)
    nms[unnamed] <- paste0(set, "[[", which(unnamed), "]]")
    names(x) <- nms
    x[lengths(x) == n]
  })
}

#' A pcens object with the parameters of one row
#'
#' @param object A `pcens` object.
#'
#' @param args Per row parameters from [.row_args()].
#'
#' @param row Row whose parameter values are used.
#'
#' @return `object` with each per row parameter set to its value at `row`.
#'
#' @keywords internal
.row_object <- function(object, args, row) {
  for (set in names(args)) {
    for (nm in names(args[[set]])) {
      value <- args[[set]][[nm]][row]
      if (startsWith(nm, paste0(set, "[["))) {
        nm <- as.integer(gsub("\\D", "", nm))
      }
      object[[set]][[nm]] <- value
    }
  }
  object$dprimary_args <- object$primary_args
  object
}

#' Group rows that share values
#'
#' @param ... Vectors of the same length, one element per row.
#'
#' @return A list of integer row indices, one element per unique combination
#'   of values, in order of first appearance.
#'
#' @keywords internal
.row_groups <- function(...) {
  keys <- list(...)
  id <- match(keys[[1L]], unique(keys[[1L]]))
  for (key in keys[-1L]) {
    values <- unique(key)
    # Renumber the combinations so far, so ids stay at most the row count
    # Double arithmetic, as the product can exceed the integer range
    id <- (id - 1) * length(values) + match(key, values)
    id <- match(id, unique(id))
  }
  unname(split(seq_along(id), id))
}

#' Primary event censored density
#'
#' Computes the density of the primary event censored delay, the derivative
#' of [pcens_cdf()] in `x`. This is the contribution of an observation with a
#' zero-width secondary window.
#'
#' With `pwindow = 0` this is the delay density. With a uniform primary
#' event distribution it is \eqn{(F(x) - F(x - pwindow)) / pwindow}, which
#' only needs the delay CDF. Otherwise the delay density is integrated
#' against the primary event density over \[0, pwindow\].
#'
#' @param object A `pcens` object as created by [new_pcens()].
#'
#' @param x Vector of points at which to evaluate the density.
#'
#' @param pwindow Primary event window.
#'
#' @return Vector of densities, not normalised for truncation.
#'
#' @keywords internal
.pcens_density <- function(object, x, pwindow) {
  exact_primary <- .is_exact_window(pwindow)
  # The class ends in "_dunif" for a uniform primary, as set by
  # .format_class() and used to dispatch the analytical pcens_cdf() methods
  if (!exact_primary && endsWith(class(object)[1], "_dunif")) {
    return(
      (.delay_cdf(object, x) - .delay_cdf(object, x - pwindow)) / pwindow
    )
  }
  ddist <- .lookup_ddist(object$pdist)
  if (exact_primary) {
    return(do.call(ddist, c(list(x), object$args)))
  }
  vapply(
    x,
    function(d) {
      integrand <- function(p) {
        do.call(ddist, c(list(d - p), object$args)) *
          do.call(
            object$dprimary,
            c(list(x = p, min = 0, max = pwindow), object$primary_args)
          )
      }
      stats::integrate(integrand, lower = 0, upper = pwindow)$value
    },
    numeric(1)
  )
}

#' Look up the density matching a delay CDF
#'
#' Finds the `d` function paired with a `p` function by name, for example
#' `dgamma()` for `pgamma()`. The name is taken from the `"name"` attribute
#' of `pdist` or inferred with [.dist_name()]. The density is searched
#' for from the environment of `pdist`, then in `stats` and
#' `primarycensored`.
#'
#' @param pdist Delay distribution CDF.
#'
#' @return The density function. An error is raised if none is found.
#'
#' @keywords internal
.lookup_ddist <- function(pdist) {
  pdist_name <- .dist_name(pdist)
  ddist_name <- sub("^p", "d", pdist_name)
  if (startsWith(pdist_name, "p")) {
    envs <- list(
      environment(pdist), asNamespace("stats"),
      asNamespace("primarycensored")
    )
    # Primitives have no environment
    for (env in Filter(Negate(is.null), envs)) {
      ddist <- get0(ddist_name, envir = env, mode = "function")
      if (!is.null(ddist)) {
        return(ddist)
      }
    }
  }
  stop(
    "A zero-width secondary window (swindow = 0) needs the delay density, ",
    "but no density '", ddist_name, "' matching pdist ('", pdist_name,
    "') was found. Define it where pdist is defined, or name pdist with ",
    "add_name_attribute().",
    call. = FALSE
  )
}
