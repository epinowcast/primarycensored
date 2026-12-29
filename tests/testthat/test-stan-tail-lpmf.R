skip_on_cran()

# Upper tail log masses of the vectorised Stan log PMF, which integrate the
# delay density against the primary

# nolint start: object_usage_linter.
test_that("the tail log masses match integrals of the survival function", {
  for (case in growth_tail_cases) {
    log_s <- function(t) case$log_s(t, case$params)
    for (pwindow in c(1, 3, 7)) {
      d <- growth_tail_delays(case, pwindow)
      for (r in c(-0.5, -0.005, 0, 1e-6, 0.005, 0.5)) {
        # The log-logistic and normal have no uniform primary survival form
        if (r == 0 && case$dist_id %in% c(18L, 29L)) next
        primary_id <- if (r == 0) 1L else 2L
        primary_params <- if (r == 0) numeric(0) else r
        start <- min(d)
        n <- max(d)
        out <- primarycensored_tail_lpmf_vectorized(
          start, n, case$dist_id, case$params, pwindow, primary_id,
          primary_params
        )[start:n]
        expect_lt(
          max(abs(out - ref_growth_log_mass(log_s, start:n, pwindow, r))),
          1e-8,
          label = sprintf("%s, r = %g, pwindow = %g", case$name, r, pwindow)
        )
      }
    }
  }
})

test_that("the tail log masses are right for steep delays", {
  # The density changes too much over a day for the rule, from the first day
  # or from a later one
  cases <- list(
    list(dist_id = 2L, params = c(3, 14), log_s = function(t, p) {
      pgamma(t, p[1], p[2], lower.tail = FALSE, log.p = TRUE)
    }),
    list(dist_id = 3L, params = c(2.5, 5), log_s = function(t, p) {
      -(t / p[2])^p[1]
    }),
    list(dist_id = 2L, params = c(3, 25), log_s = function(t, p) {
      pgamma(t, p[1], p[2], lower.tail = FALSE, log.p = TRUE)
    })
  )
  for (case in cases) {
    log_s <- function(t) case$log_s(t, case$params)
    d <- 5:40
    d <- d[log_s(d - 1) < log(1e-4) & log_s(d - 1) > -600]
    for (r in c(0, 0.2)) {
      out <- primarycensored_tail_lpmf_vectorized(
        min(d), max(d), case$dist_id, case$params, 1, if (r == 0) 1L else 2L,
        if (r == 0) numeric(0) else r
      )[d]
      expect_lt(
        max(abs(out - ref_growth_log_mass(log_s, d, 1, r))), 1e-6,
        label = toString(c(case$params, r))
      )
    }
  }
})

test_that("skipping CDFs in the tail does not change the log PMF", {
  # The per delay log PMF computes every CDF
  for (case in growth_tail_cases) {
    for (r in list(NULL, 0.1, 0.005, -0.1)) {
      primary_id <- if (is.null(r)) 1L else 2L
      primary_params <- if (is.null(r)) numeric(0) else r
      for (trunc in list(c(0, 60), c(0, Inf), c(2, 60), c(0, 75))) {
        out <- primarycensored_sone_lpmf_vectorized(
          59, trunc[1], trunc[2], case$dist_id, case$params, 1, primary_id,
          primary_params
        )
        d <- which(out > -500) - 1
        d <- d[d >= trunc[1]]
        expected <- vapply(d, function(x) {
          primarycensored_lpmf(
            x, case$dist_id, case$params, 1, x + 1, trunc[1], trunc[2],
            primary_id, primary_params
          )
        }, numeric(1))
        expect_lt(
          max(abs(out[d + 1] - expected)), 1e-6,
          label = toString(c(case$name, r, trunc))
        )
      }
    }
  }
})
# nolint end
