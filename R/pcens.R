#' S3 class for primary event censored distribution computation
#'
#' @inheritParams pprimarycensored
#'
#' @param pprimary CDF of the primary event distribution. May be a function
#'   or a character string naming a primary distribution in
#'   \code{pcd_primary_distributions}. When \code{NULL} (the default), it is
#'   looked up automatically from the registry using the \code{"name"}
#'   attribute of \code{dprimary}. When both \code{dprimary} and
#'   \code{pprimary} carry a name, the two must agree on everything other
#'   than the leading \code{d}/\code{p} prefix; mismatches such as
#'   \code{dunif} + \code{pexpgrowth} raise an error.
#'
#' @param primary_args List of additional arguments to be passed to
#'   \code{dprimary} (and the looked-up \code{pprimary}). Replaces the
#'   deprecated \code{dprimary_args}.
#'
#' @param dprimary_args \[Deprecated\] Use \code{primary_args} instead.
#'
#' @return An object with class hierarchy
#'   \code{c("pcens_{pdist_name}_{dprimary_name}", "pcens_{pdist_name}",
#'   "pcens")}. It is a list with the fields:
#'   \describe{
#'     \item{\code{pdist}}{The delay distribution CDF.}
#'     \item{\code{dprimary}}{The primary event distribution density.}
#'     \item{\code{primary_args}}{A list of arguments passed to
#'       \code{dprimary} and \code{pprimary}.}
#'     \item{\code{dprimary_args}}{A copy of \code{primary_args}, kept for
#'       backward compatibility.}
#'     \item{\code{pprimary}}{The primary event CDF, or \code{NULL} if none
#'       is available.}
#'     \item{\code{args}}{A named list of the delay distribution parameters
#'       passed through \code{...}.}
#'   }
#'   It can be used with [pcens_cdf()] to compute the primary event
#'   censored CDF and with [pcens_pmf()] to compute the PMF. Use
#'   [update()][update.pcens()] to change its parameters.
#'
#' @family pcens
#'
#' @export
#' @examples
#' new_pcens(
#'   pdist = pgamma, dprimary = dunif,
#'   primary_args = list(min = 0, max = 1),
#'   shape = 1, scale = 1
#' )
new_pcens <- function(
    pdist,
    dprimary,
    primary_args = NULL,
    pprimary = NULL,
    dprimary_args = NULL,
    ...) {
  primary_args <- .resolve_primary_args(
    primary_args, dprimary_args, "new_pcens"
  )
  dprim_name <- .dist_name(dprimary)
  pprimary <- .resolve_pprimary(dprimary, pprimary, dprim_name)
  .new_pcens(
    pdist, dprimary, primary_args, pprimary, list(...),
    dprim_name = dprim_name
  )
}

#' Build a pcens object from resolved inputs
#'
#' Internal constructor used by [new_pcens()] and the functions that build a
#' `pcens` object for each call. It does no validation or lookups other than
#' the names used for the class.
#'
#' @inheritParams new_pcens
#'
#' @param primary_args List of primary event distribution arguments.
#'
#' @param pprimary The primary event CDF, or `NULL`.
#'
#' @param args Named list of delay distribution parameters.
#'
#' @inheritParams .format_class
#'
#' @return A `pcens` object. See [new_pcens()].
#'
#' @keywords internal
.new_pcens <- function(pdist, dprimary, primary_args, pprimary, args,
                       pdist_name = .dist_name(pdist),
                       dprim_name = .dist_name(dprimary)) {
  .check_log_p(args)
  obj <- list(
    pdist = pdist,
    dprimary = dprimary,
    primary_args = primary_args,
    # Keep dprimary_args alias for backward compatibility with downstream
    # consumers that read object$dprimary_args directly.
    dprimary_args = primary_args,
    pprimary = pprimary,
    args = args
  )
  class(obj) <- .format_class(pdist, dprimary, pdist_name, dprim_name)
  obj
}

# The last pcens object built by .build_pcens() and the inputs it was built
# from
.pcens_last <- new.env(parent = emptyenv())

#' Resolve, validate and build the pcens object for one call
#'
#' Shared by [dprimarycensored()], [pprimarycensored()] and
#' [qprimarycensored()]. Distribution names are looked up once here and
#' reused for the primary CDF and the class.
#'
#' The last object built is kept. A call with the same `pdist`,
#' `dprimary`, `pprimary` and `primary_args` reuses it with the new `args`,
#' as [update()][update.pcens()] does, rather than looking up the names and
#' class again. Repeated calls that change only the delay parameters, as in
#' [fitdistdoublecens()], then build the object once. `pdist` is resolved
#' to its function first, and functions are compared as objects with
#' [identical()], so a different function with the same name is rebuilt.
#' Primary distributions given by name are not reused. Only the last object
#' is kept, and reuse never changes results.
#'
#' @inheritParams pprimarycensored
#'
#' @param primary_args List of primary event distribution arguments.
#'
#' @param args Named list of delay distribution parameters.
#'
#' @param n Number of rows, used to find parameters given per row.
#'
#' @return A `pcens` object. See [new_pcens()].
#'
#' @keywords internal
.build_pcens <- function(pdist, dprimary, primary_args, pprimary, args,
                         pwindow, D, check, n) {
  # A name can resolve to a user's function on the search path, so the key
  # holds the resolved function. Primary distributions given by name are not
  # reused.
  pdist <- .resolve_pdist(pdist, type = "p")
  key <- list(pdist, dprimary, pprimary, primary_args)
  reusable <- is.function(dprimary) &&
    (is.null(pprimary) || is.function(pprimary))
  if (reusable && identical(.pcens_last$key, key)) {
    .check_log_p(args)
    obj <- .pcens_last$obj
    obj$args <- args
  } else {
    dprim_name <- .dist_name(dprimary)
    # Resolve `pprimary` before the checks so name-mismatch errors surface
    # before the delay/primary checks, which may otherwise fail first with
    # a less specific message.
    pprimary <- .resolve_pprimary(dprimary, pprimary, dprim_name)
    obj <- .new_pcens(
      pdist, dprimary, primary_args, pprimary, args,
      dprim_name = dprim_name
    )
    if (reusable) {
      .pcens_last$key <- key
      .pcens_last$obj <- obj
    }
  }
  if (isTRUE(check)) {
    # Parameters given per row are checked at their values in the first row
    first <- .row_object(obj, .row_args(obj, n), 1L)
    do.call(check_pdist, c(list(obj$pdist, D = max(D)), first$args))
    for (pw in unique(pwindow)) {
      check_dprimary(dprimary, pw, first$primary_args)
    }
  }
  obj
}

#' Update the parameters of a pcens object
#'
#' Replaces the delay distribution parameters, and optionally the primary
#' event distribution arguments, of an existing `pcens` object.
#' The delay and primary distribution functions, the primary event CDF and
#' the class are kept as they are.
#' The updated object therefore dispatches to the same [pcens_cdf()] method
#' without looking up names or rebuilding the class.
#' This is cheaper than calling [new_pcens()] again when one distribution is
#' evaluated for many parameter sets, for example posterior draws.
#'
#' @param object A `pcens` object as created by [new_pcens()].
#'
#' @param ... Named delay distribution parameters. Each one replaces the
#'   entry of the same name in `object$args`, or is added if not present.
#'   Parameters that are not given keep their current values.
#'
#' @param primary_args Optional named list of primary event distribution
#'   arguments. These are merged into `object$primary_args` in the same way
#'   as `...` is merged into `object$args`. Defaults to `NULL`, which leaves
#'   the primary event distribution arguments unchanged.
#'
#' @param check Logical. If `TRUE`, the default, validate `...` and
#'   `primary_args`. Set to `FALSE` when repeatedly updating one object with
#'   names that have already been checked. As `check` comes after `...`, a
#'   delay parameter called `check` cannot be set.
#'
#' @details
#' Parameters are merged rather than replaced as a whole, so
#' `update(object, scale = 3)` changes `scale` and keeps all other
#' parameters. Parameters cannot be removed; use [new_pcens()] for that.
#'
#' A name in `...` that is not already in `object$args` must be an argument
#' of `object$pdist` other than its first, unless `pdist` takes `...`.
#' Otherwise an error is raised. Names in `primary_args` are not checked
#' against `dprimary`.
#'
#' With `check = FALSE` none of these checks are run, so only use it with
#' names that have already been checked.
#' A fully unnamed `...` is then ignored.
#' Misspelt or partly unnamed parameters are added to the object, and when
#' it is evaluated they may give an error, be ignored or change the result.
#'
#' @return A `pcens` object with the same class as `object` and updated
#'   `args`, `primary_args` and `dprimary_args` fields. See [new_pcens()] for
#'   the fields of a `pcens` object.
#'
#' @family pcens
#'
#' @importFrom stats update
#' @export
#' @examples
#' obj <- new_pcens(
#'   pdist = pgamma, dprimary = dunif,
#'   primary_args = list(min = 0, max = 1),
#'   shape = 1, scale = 1
#' )
#' obj <- update(obj, shape = 2, scale = 3)
#' pcens_cdf(obj, q = c(1, 5, 10), pwindow = 1)
#'
#' # Update the primary event distribution arguments
#' obj <- new_pcens(
#'   pdist = pgamma, dprimary = dexpgrowth,
#'   primary_args = list(r = 0.2),
#'   shape = 2, scale = 3
#' )
#' obj <- update(obj, primary_args = list(r = 0.5))
#' pcens_pmf(obj, x = 0:5, pwindow = 1)
update.pcens <- function(object, ..., primary_args = NULL, check = TRUE) {
  new_args <- list(...)
  nms <- names(new_args)
  if (!isFALSE(check)) {
    if (length(new_args) > 0L) {
      .check_named_list(new_args, "Delay parameters passed to update()")
      .check_log_p(new_args)
    }
    unknown <- nms[!nms %in% names(object$args)]
    if (length(unknown) > 0L) {
      # Drop the first formal, the point at which pdist is evaluated
      pdist_args <- names(formals(object$pdist))[-1]
      unknown <- unknown[!unknown %in% pdist_args]
      if (length(unknown) > 0L && !is.null(pdist_args) &&
        !"..." %in% pdist_args) {
        stop(
          "Unknown delay parameter(s) for pdist: ", toString(unknown), ".",
          call. = FALSE
        )
      }
    }
    if (!is.null(primary_args) && !is.list(primary_args)) {
      stop("primary_args must be a list.", call. = FALSE)
    }
    if (length(primary_args) > 0L) {
      .check_named_list(primary_args, "primary_args")
    }
  }
  if (length(new_args) > 0L) {
    object$args[nms] <- new_args
  }
  if (length(primary_args) > 0L) {
    object$primary_args[names(primary_args)] <- primary_args
    object$dprimary_args <- object$primary_args
  }
  object
}

#' Check that the delay CDF is not on the log scale
#'
#' The delay CDF is integrated over the primary event window, so log values
#' would give a wrong result.
#'
#' @param args Named list of delay distribution parameters.
#'
#' @return `NULL` invisibly. Called for its error.
#'
#' @keywords internal
.check_log_p <- function(args) {
  # R also matches `log` to `log.p`, and takes numbers as logical
  is_on <- function(x) is.atomic(x) && isTRUE(as.logical(x[1]))
  if (is_on(args[["log.p"]]) || is_on(args[["log"]])) {
    stop(
      "log.p must not be TRUE, as the delay CDF is needed on the natural ",
      "scale. Take the log of the result instead.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Check that every element of a list is named
#'
#' @param x A list.
#'
#' @param what Character string describing `x` for the error message.
#'
#' @return `NULL` invisibly. Called for its error.
#'
#' @keywords internal
.check_named_list <- function(x, what) {
  nms <- names(x)
  if (is.null(nms) || anyNA(nms) || !all(nzchar(nms))) {
    stop(what, " must be named.", call. = FALSE)
  }
  invisible(NULL)
}
