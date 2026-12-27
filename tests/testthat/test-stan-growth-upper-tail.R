skip_on_cran()

# Upper tail of the Stan log PMF with a growing or declining primary, and
# with a uniform primary for the exponential and generalised gamma

growth_tail_label <- function(case, r, pwindow, ...) {
  sprintf("%s, r = %g, pwindow = %g%s", case$name, r, pwindow, paste0(...))
}

test_that("Stan log PMFs keep upper tail masses", {
  for (case in growth_tail_cases) {
    log_s <- function(t) case$log_s(t, case$params)
    rates <- c(-2, -0.1, -1e-6, 1e-9, 0.1, 2)
    settings <- expand.grid(r = rates, pwindow = c(1, 3), primary_id = 2L)
    if (case$dist_id %in% 4:5) {
      settings <- rbind(
        settings, expand.grid(r = 0, pwindow = c(1, 3), primary_id = 1L)
      )
    }
    for (i in seq_len(nrow(settings))) {
      r <- settings$r[i]
      pwindow <- settings$pwindow[i]
      primary_id <- settings$primary_id[i]
      primary_params <- if (primary_id == 2L) r else numeric(0)
      d <- growth_tail_delays(case, pwindow)
      expected <- ref_growth_log_mass(log_s, d, pwindow, r)
      label <- growth_tail_label(case, r, pwindow)
      vectorized <- primarycensored_sone_lpmf_vectorized(
        60, -Inf, Inf, case$dist_id, case$params, pwindow, primary_id,
        primary_params
      )[d + 1]
      expect_lt(max(abs(vectorized - expected)), 1e-6, label = label)
      ends <- unique(range(d))
      scalar <- vapply(ends, function(x) {
        primarycensored_lpmf(
          x, case$dist_id, case$params, pwindow, x + 1, -Inf, Inf,
          primary_id, primary_params
        )
      }, numeric(1))
      expect_lt(
        max(abs(scalar - expected[match(ends, d)])), 1e-6,
        label = label
      )
    }
  }
})

test_that("Stan log PMFs match dprimarycensored() with a growing primary and
  truncation", {
  for (case in Filter(function(x) !is.null(x$pdist), growth_tail_cases)) {
    args <- stats::setNames(as.list(case$params), case$args)
    expected <- do.call(dprimarycensored, c(
      list(0:39, case$pdist,
        pwindow = 1, L = 0, D = 40, dprimary = dexpgrowth,
        primary_args = list(r = 0.1), log = TRUE
      ), args
    ))
    lpmf <- primarycensored_sone_lpmf_vectorized(
      39, 0, 40, case$dist_id, case$params, 1, 2L, 0.1
    )
    keep <- expected > -600
    expect_equal(
      lpmf[keep], expected[keep],
      tolerance = 1e-6, info = case$name
    )
  }
})

test_that("Stan log PMF gradients are right in the upper tail with a growing
  primary", {
  skip_if_no_log_prob()
  models <- compile_cpp_and_stan(
    cpp_probe_code(
      "  int max_delay;\n  real pwindow;",
      paste(
        "  out = primarycensored_sone_lpmf_vectorized(max_delay,",
        "negative_infinity(), positive_infinity(), dist_id, params,",
        "pwindow, primary_id, primary_params);"
      )
    ),
    "pcdgrowthtail"
  )
  for (case in growth_tail_cases) {
    d <- growth_tail_delays(case, 1)
    for (r in c(-0.1, 1e-9, 0.5)) {
      theta <- cpp_probe_theta(case$dist_id, case$params, r)
      n <- length(case$params)
      target <- function(theta) {
        p <- exp(theta[seq_len(n)])
        if (case$dist_id %in% c(1L, 18L)) p[1] <- theta[1]
        sum(ref_growth_log_mass(
          function(t) case$log_s(t, p), d, 1, theta[n + 1]
        ))
      }
      # Fourth order central difference
      expected <- vapply(seq_along(theta), function(j) {
        at <- function(e) target(replace(theta, j, theta[j] + e))
        (8 * (at(1e-3) - at(-1e-3)) - at(2e-3) + at(-2e-3)) / 12e-3
      }, numeric(1))
      data <- list(
        dist_id = case$dist_id, n_params = n, primary_id = 2L,
        n_primary = 1L, N = 61L, max_delay = 60L, pwindow = 1,
        w = as.numeric(0:60 %in% d)
      )
      for (model in names(models)) {
        res <- stan_log_prob(models[[model]], data, list(theta = theta))
        expect_equal(
          res$grad, expected,
          tolerance = 1e-5, info = growth_tail_label(case, r, 1, ", ", model)
        )
      }
    }
  }
})
