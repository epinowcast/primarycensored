skip_on_cran()

# Simple step PMF: 3 intervals, boundaries 0:3
pmf_vals <- c(0.2, 0.5, 0.3)
boundaries_vals <- 0:3

# Packed params for dist_id 26: [boundaries (K+1=4), pmf (K=3)],
# total length = 7
packed_params <- c(as.numeric(boundaries_vals), pmf_vals)

test_that("Stan dist_lcdf with dist_id 26 matches pstep_lcdf directly", {
  for (t in c(0.5, 1.5, 2.5, 2.99)) {
    via_dist <- dist_lcdf(t, packed_params, 26L)
    direct <- pstep_lcdf(t, as.numeric(boundaries_vals), pmf_vals)
    expect_equal(via_dist, direct, tolerance = 1e-9)
  }
})

test_that("Stan pstep_lcdf matches R pdiscretestep at the bin edges", {
  # Right-continuous CDF: F jumps up at each right edge, so
  # F(boundaries[i + 1]) = cumsum(pmf)[i]. The previous Stan
  # implementation advanced past the jump and returned cumsum[i + 1].
  edges <- as.numeric(boundaries_vals[-1])
  cum_pmf <- cumsum(pmf_vals)
  for (i in seq_along(edges)) {
    stan_val <- exp(pstep_lcdf(
      edges[i], as.numeric(boundaries_vals), pmf_vals
    ))
    r_val <- pdiscretestep(
      edges[i], boundaries_vals, pmf_vals
    )
    expect_equal(stan_val, cum_pmf[i], tolerance = 1e-9)
    expect_equal(stan_val, r_val, tolerance = 1e-9)
  }
})

test_that(
  "Stan pstep_lcdf agrees with R pdiscretestep around every edge",
  {
    # Probes the exact failure mode of the old bug: at `t = b_{i+1}`
    # Stan should still report the cumulative mass *up to and including*
    # bin i, not the next bin's mass. Compare on the natural scale.
    edges <- as.numeric(boundaries_vals[-1])
    eps <- 1e-9
    for (i in seq_along(edges)) {
      for (t in c(edges[i] - eps, edges[i], edges[i] + eps)) {
        stan_val <- exp(pstep_lcdf(
          t, as.numeric(boundaries_vals), pmf_vals
        ))
        r_val <- pdiscretestep(t, boundaries_vals, pmf_vals)
        expect_equal(
          stan_val, r_val,
          tolerance = 1e-9,
          info = sprintf("Stan vs R at t = %.12g", t)
        )
      }
    }
    # At the rightmost edge `b_K` the CDF must be exactly 1, so the
    # log CDF is exactly 0. Off-by-one would skip past and return -Inf.
    expect_equal(
      pstep_lcdf(
        as.numeric(boundaries_vals[length(boundaries_vals)]),
        as.numeric(boundaries_vals), pmf_vals
      ),
      0,
      tolerance = 1e-12
    )
  }
)

test_that("Stan analytic step CDF matches R pprimarycensored", {
  # Cross-check the analytic Stan path against the R reference
  # `pprimarycensored` for both supported primaries.
  d_vals <- c(0.5, 1.0, 1.5, 2.0, 2.5, 2.99)

  # Uniform primary, pwindow = 1
  for (d in d_vals) {
    stan_val <- primarycensored_cdf(
      d, 26L, packed_params, 1.0, 0, Inf, 1L, numeric(0)
    )
    r_ref <- pprimarycensored(
      d, pdiscretestep,
      pwindow = 1.0,
      boundaries = boundaries_vals, pmf = pmf_vals
    )
    expect_equal(stan_val, r_ref,
      tolerance = 1e-6,
      info = sprintf("uniform mismatch at d = %s", d)
    )
  }

  # Exponential-growth primary, pwindow = 3, r = 0.3
  for (d in d_vals) {
    stan_val <- primarycensored_cdf(
      d, 26L, packed_params, 3.0, 0, Inf, 2L, 0.3
    )
    r_ref <- pprimarycensored(
      d, pdiscretestep,
      dprimary = dexpgrowth, primary_args = list(r = 0.3),
      pwindow = 3.0,
      boundaries = boundaries_vals, pmf = pmf_vals
    )
    expect_equal(stan_val, r_ref,
      tolerance = 1e-6,
      info = sprintf("expgrowth mismatch at d = %s", d)
    )
  }

  # Truncated Gumbel primary, pwindow = 3, mu = 1, beta = 0.5
  for (d in d_vals) {
    stan_val <- primarycensored_cdf(
      d, 26L, packed_params, 3.0, 0, Inf, 4L, c(1, 0.5)
    )
    r_ref <- pprimarycensored(
      d, pdiscretestep,
      dprimary = dtgumbel, primary_args = list(mu = 1, beta = 0.5),
      pwindow = 3.0,
      boundaries = boundaries_vals, pmf = pmf_vals
    )
    expect_equal(stan_val, r_ref,
      tolerance = 1e-6,
      info = sprintf("tgumbel mismatch at d = %s", d)
    )
  }
})

test_that("the analytic step CDF with a truncated Gumbel primary matches
  the ODE path", {
  d <- c(0.5, 1.5, 2.5, 4, 5.5)
  analytic <- vapply(
    d, primarycensored_cdf, numeric(1), 26L, packed_params, 3, 0, Inf, 4L,
    c(1, 0.5)
  )
  ode <- vapply(
    d, primarycensored_numeric_cdf, numeric(1), 26L, packed_params, 3, 4L,
    c(1, 0.5)
  )
  # The step CDF has kinks, so the ODE path is accurate to about 1e-4
  expect_lt(max(abs(analytic - ode)), 1e-4)
})

test_that("step and hazard delays are analytic for every primary", {
  for (dist_id in 26:28) {
    for (primary_id in 1:4) {
      expect_identical(
        check_for_analytical(dist_id, primary_id), 1L,
        info = sprintf("dist_id = %d, primary_id = %d", dist_id, primary_id)
      )
    }
  }
})

test_that(
  "primarycensored_lpmf returns finite mass at the d=1 boundary case",
  {
    # Regression test for the `log(0) = -Inf` autodiff propagation in
    # `discretestep_lcdf`: the lower-edge interval [0, 1] has zero
    # cumulative-before mass, so `log_diff_exp(lcdf(d_upper), lcdf(d))`
    # evaluates against a literal -inf rather than a `log(0)` autodiff
    # value. The vignette's `delay > 1` workaround should be unnecessary.
    d_upper <- 2L
    D <- 3.0
    stan_val <- primarycensored_lpmf(
      1L, 26L, packed_params, 1.0, d_upper, 0.0, D, 1L, numeric(0)
    )
    expect_true(is.finite(stan_val))

    # Cross-validate against R's PMF construction.
    r_ref <- log(
      dprimarycensored(
        1, pdiscretestep,
        pwindow = 1.0, swindow = 1.0, D = D,
        boundaries = boundaries_vals, pmf = pmf_vals
      )
    )
    expect_equal(stan_val, r_ref, tolerance = 1e-9)
  }
)

test_that("discretestep_lcdf handles d=K and d_upper=D boundary cases", {
  # d at the upper support edge (K = 3): convolution still includes the
  # bulk of bin K under the primary smear, so the result must be finite
  # and agree with `pprimarycensored`.
  for (d in c(3, 3 - 1e-6)) {
    stan_val <- primarycensored_cdf(
      d, 26L, packed_params, 1.0, 0, Inf, 1L, numeric(0)
    )
    r_ref <- pprimarycensored(
      d, pdiscretestep,
      pwindow = 1.0, boundaries = boundaries_vals, pmf = pmf_vals
    )
    expect_equal(stan_val, r_ref, tolerance = 1e-6)
  }

  # d_upper = D: `primarycensored_lpmf` must reuse the cached cdf at the
  # upper truncation point and return finite mass.
  stan_val <- primarycensored_lpmf(
    2L, 26L, packed_params, 1.0, 3.0, 0.0, 3.0, 1L, numeric(0)
  )
  expect_true(is.finite(stan_val))
})

test_that(
  "Stan analytic step CDF matches R for bins wider than pwindow and for
   boundaries starting below zero",
  {
    # Bins wider than the primary window (uniform and exponential growth).
    wide_boundaries <- c(0, 3, 4, 7)
    wide_pmf <- c(0.5, 0.2, 0.3)
    wide_params <- c(wide_boundaries, wide_pmf)
    for (d in c(0.5, 1, 2.5, 3.2, 3.9, 4.5, 6.5)) {
      stan_unif <- primarycensored_cdf(
        d, 26L, wide_params, 1.0, -Inf, Inf, 1L, numeric(0)
      )
      r_unif <- pprimarycensored(
        d, pdiscretestep,
        pwindow = 1.0, boundaries = wide_boundaries, pmf = wide_pmf
      )
      expect_equal(stan_unif, r_unif, tolerance = 1e-6)
      stan_exp <- primarycensored_cdf(
        d, 26L, wide_params, 2.0, -Inf, Inf, 2L, 0.4
      )
      r_exp <- pprimarycensored(
        d, pdiscretestep,
        dprimary = dexpgrowth, primary_args = list(r = 0.4),
        pwindow = 2.0, boundaries = wide_boundaries, pmf = wide_pmf
      )
      expect_equal(stan_exp, r_exp, tolerance = 1e-6)
    }

    # Boundaries starting below zero (delays with negative support).
    neg_boundaries <- -2:3
    neg_pmf <- c(0.1, 0.2, 0.3, 0.25, 0.15)
    neg_params <- c(neg_boundaries, neg_pmf)
    for (d in c(-1.5, -1, -0.5, 0, 0.5, 1.5, 2.5)) {
      stan_val <- primarycensored_cdf(
        d, 26L, neg_params, 1.0, -Inf, Inf, 1L, numeric(0)
      )
      r_ref <- pprimarycensored(
        d, pdiscretestep,
        pwindow = 1.0, boundaries = neg_boundaries, pmf = neg_pmf
      )
      expect_equal(stan_val, r_ref, tolerance = 1e-6)
    }
    expect_gt(
      primarycensored_cdf(
        -0.5, 26L, neg_params, 1.0, -Inf, Inf, 1L, numeric(0)
      ),
      0
    )
  }
)
