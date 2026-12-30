skip_on_cran()

# Upper tail of the Stan log PMF with a growing or declining primary, and
# with a uniform primary for the exponential and generalised gamma

growth_tail_label <- function(case, r, pwindow, ...) {
  sprintf("%s, r = %g, pwindow = %g%s", case$name, r, pwindow, paste0(...))
}

test_that("Stan log PMFs keep upper tail masses", {
  for (case in growth_tail_cases) {
    log_s <- function(t) case$log_s(t, case$params)
    rates <- c(-2, -0.1, -0.005, -1e-6, 1e-9, 0.005, 0.1, 2)
    settings <- expand.grid(r = rates, pwindow = c(1, 3, 7), primary_id = 2L)
    if (case$dist_id %in% 1:5) {
      settings <- rbind(
        settings, expand.grid(r = 0, pwindow = c(1, 3, 7), primary_id = 1L)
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
      expect_lt(max(abs(vectorized - expected)), 1e-8, label = label)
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

test_that("Stan log PMFs are right for a short delay in a wide window", {
  for (case in short_delay_cases) {
    lpmf <- primarycensored_lpmf(
      case$d, case$dist_id, case$params, case$pwindow, case$d + 1, -Inf, Inf,
      2L, case$r
    )
    expect_equal(
      lpmf, ref_short_delay_log_mass(case),
      tolerance = 1e-6, info = toString(unlist(case))
    )
  }
})

test_that("Stan log PMFs are right for truncation at L in the upper tail", {
  for (case in growth_tail_cases) {
    log_s <- function(t) case$log_s(t, case$params)
    d <- growth_tail_delays(case, 1)
    uniform <- case$dist_id %in% 1:5
    # Days that hold all the mass past L, more for the power law tail
    n_days <- if (case$dist_id == 29L) 1000 else 60
    for (r in c(if (uniform) 0, -0.1, 0.1)) {
      primary_id <- if (r == 0) 1L else 2L
      primary_params <- if (r == 0) numeric(0) else r
      for (L in unique(c(d[1], d[ceiling(length(d) / 2)]))) {
        for (D in c(L + 5, Inf)) {
          all_mass <- ref_growth_log_mass(
            log_s, L:(L + if (is.finite(D)) 4 else n_days), 1, r
          )
          expected <- ref_growth_log_mass(log_s, L:(L + 3), 1, r) -
            max(all_mass) - log(sum(exp(all_mass - max(all_mass))))
          label <- growth_tail_label(case, r, 1, ", L = ", L, ", D = ", D)
          vectorized <- primarycensored_sone_lpmf_vectorized(
            L + 3, L, D, case$dist_id, case$params, 1, primary_id,
            primary_params
          )[L + 1:4]
          expect_lt(max(abs(vectorized - expected)), 1e-6, label = label)
          scalar <- primarycensored_lpmf(
            L + 1, case$dist_id, case$params, 1, L + 2, L, D, primary_id,
            primary_params
          )
          expect_lt(abs(scalar - expected[2]), 1e-6, label = label)
        }
      }
    }
  }
})

test_that("the Stan log PMF is right for a non-integer L in the upper tail", {
  # Exponential delays past L are exponential again
  lpmf <- primarycensored_sone_lpmf_vectorized(
    46, 40.5, Inf, 4L, 1, 1, 2L, 0.1
  )
  expected <- c(log(-expm1(-0.5)), -0.5 + log(-expm1(-1)))
  expect_equal(lpmf[41:42], expected, tolerance = 1e-8)
})

test_that("Stan log PMFs are right for an L close to the upper tail", {
  # The CDFs of these come from the ODE solver. Rate 1 with r = -1 has no
  # closed form, and that of the Weibull cancels.
  cases <- list(
    list(
      dist_id = 4L, params = 1, pwindow = 3, r = -1, L = c(4.5, 7, 9.5),
      log_s = function(t) pexp(t, 1, FALSE, TRUE)
    ),
    list(
      dist_id = 3L, params = c(1.5, 3), pwindow = 7, r = 1,
      L = c(9.5, 14, 17.5),
      log_s = function(t) pweibull(t, 1.5, 3, FALSE, TRUE)
    )
  )
  for (case in cases) {
    for (L in case$L) {
      d <- ceiling(L)
      log_total <- ref_growth_log_mass(
        case$log_s, L + 0:60, case$pwindow, case$r
      )
      expected <- ref_growth_log_mass(
        case$log_s, d, case$pwindow, case$r
      ) - log(sum(exp(log_total)))
      label <- toString(c(case$dist_id, case$r, L))
      vectorized <- primarycensored_sone_lpmf_vectorized(
        d, L, Inf, case$dist_id, case$params, case$pwindow, 2L, case$r
      )[d + 1]
      expect_lt(abs(vectorized - expected), 1e-8, label = label)
      scalar <- primarycensored_lpmf(
        d, case$dist_id, case$params, case$pwindow, d + 1, L, Inf, 2L, case$r
      )
      expect_lt(abs(scalar - expected), 1e-8, label = label)
    }
  }
})

test_that("Stan log PMFs are -Inf where no mass is left after L", {
  # The chi-square has no log survival function
  lpmf <- primarycensored_sone_lpmf_vectorized(
    201, 200, Inf, 13L, 3, 1, 1L, numeric(0)
  )
  expect_identical(lpmf[201:202], c(-Inf, -Inf))
})

test_that("C++ gradients match Stan far in the upper tail", {
  skip_if_no_log_prob()
  models <- compile_cpp_and_stan(
    cpp_probe_code(
      "  int d;\n  real pwindow;",
      paste(
        "  out[1] = primarycensored_lpmf(d | dist_id, params, pwindow, d + 1,",
        "negative_infinity(), positive_infinity(), primary_id,",
        "primary_params);"
      )
    ),
    "pcdfartail"
  )
  cases <- list(
    list(3L, c(20, 5)), list(3L, c(10, 1)), list(2L, c(3, 1e8)),
    list(2L, c(3, 1e14)), list(5L, c(8, 1, 2))
  )
  for (case in cases) {
    for (r in list(numeric(0), 0.1)) {
      n <- length(case[[2]])
      data <- list(
        dist_id = case[[1]], n_params = n, primary_id = 1L + length(r),
        n_primary = length(r), N = 1L, d = 20L, pwindow = 1, w = as.array(1)
      )
      theta <- list(theta = cpp_probe_theta(case[[1]], case[[2]], r))
      stan <- stan_log_prob(models$stan, data, theta)
      cpp <- stan_log_prob(models$cpp, data, theta)
      info <- toString(c(unlist(case), r))
      expect_true(all(is.finite(stan$grad)), info = info)
      expect_equal(cpp$lp, stan$lp, tolerance = 1e-10, info = info)
      expect_equal(cpp$grad, stan$grad, tolerance = 1e-8, info = info)
    }
  }
})
