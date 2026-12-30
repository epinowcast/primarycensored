/**
  * Primary event censored distribution functions
  */

/**
  * Compute the log of the difference between two CDF values
  * @ingroup truncation_helpers
  *
  * Far in the upper tail both log CDFs round to about 0 and `log_diff_exp`
  * can be NaN. The interval has no mass to double precision, so this
  * returns `-inf`.
  *
  * @param log_cdf_upper Log CDF at the upper end of the interval
  * @param log_cdf_lower Log CDF at the lower end of the interval
  *
  * @return log(F(upper) - F(lower)), or `-inf` if F(upper) <= F(lower)
  */
real primarycensored_log_cdf_diff(real log_cdf_upper, real log_cdf_lower) {
  if (log_cdf_upper <= log_cdf_lower) {
    return negative_infinity();
  }
  return log_diff_exp(log_cdf_upper, log_cdf_lower);
}

/**
  * Check if log PMFs use the survival function from its median
  * @ingroup truncation_helpers
  *
  * Log PMFs take masses from the survival function, where there is one, once
  * it is below 1e-4. There a difference of CDFs loses more than 1e-12 of its
  * relative precision per unit of delay. With an exponentially tilted primary
  * the CDF can come from the ODE solver, with an error of about 1e-7.
  * Truncation at L divides that by the survival function at L, so the log
  * PMFs then use the survival function once it is below one half. This needs
  * L past the primary window, as the normalizer cannot use the survival
  * function otherwise, see check_survival_delay().
  *
  * @param L Lower truncation point (-inf indicates no lower truncation)
  * @param pwindow Primary event window
  * @param primary_id Primary distribution identifier
  *
  * @return 1 if the upper tail starts at the median, 0 if it starts where the
  * survival function is 1e-4
  */
int primarycensored_tail_from_median(data real L, data real pwindow,
                                     data int primary_id) {
  return primary_id == 2 && L > pwindow;
}

/**
  * Compute the log normalizer for truncation: log(F(D) - F(L))
  * @ingroup truncation_helpers
  *
  * @param log_cdf_D Log CDF at upper truncation point D
  * @param log_cdf_L Log CDF at lower truncation point L (negative_infinity if
  *   L = -inf, i.e. no lower truncation)
  * @param L Lower truncation point (-inf indicates no lower truncation)
  *
  * @return Log normalizer for truncation
  */
real primarycensored_log_normalizer(real log_cdf_D, real log_cdf_L, real L) {
  if (!is_inf(L)) {
    return log_diff_exp(log_cdf_D, log_cdf_L);
  } else {
    return log_cdf_D;
  }
}

/**
  * Compute the log normalizer of a log PMF for truncation to [L, D]
  * @ingroup truncation_helpers
  *
  * As primarycensored_log_normalizer(), but where L is in the upper tail it
  * uses the log survival function if there is one, as the masses do. Where
  * no mass is left between L and D at double precision it is infinite, so
  * that the log PMF is -inf.
  *
  * @param log_cdf_D Log CDF at D
  * @param log_cdf_L Log CDF at L
  * @param L Lower truncation point (-inf indicates no lower truncation)
  * @param D Upper truncation point (inf indicates no upper truncation)
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Log normalizer for truncation
  */
real primarycensored_lpmf_log_normalizer(
  real log_cdf_D, real log_cdf_L, data real L, data real D,
  data int dist_id, array[] real params, data real pwindow,
  data int primary_id, array[] real primary_params
) {
  real log_normalizer;
  if (primarycensored_use_survival(L, log_cdf_L, dist_id, params, pwindow,
                                   primary_id, L)) {
    log_normalizer = primarycensored_analytical_lccdf(
      L | dist_id, params, pwindow, primary_id, primary_params
    );
    if (!is_inf(D)) {
      log_normalizer = primarycensored_log_cdf_diff(
        log_normalizer,
        primarycensored_analytical_lccdf(
          D | dist_id, params, pwindow, primary_id, primary_params
        )
      );
    }
  } else {
    log_normalizer = primarycensored_log_normalizer(log_cdf_D, log_cdf_L, L);
  }
  if (log_normalizer == negative_infinity()) return positive_infinity();
  return log_normalizer;
}

/**
  * Check if a mass above a delay is taken from the log survival function
  * @ingroup truncation_helpers
  *
  * @param d Delay
  * @param log_cdf Log CDF at d
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param primary_id Primary distribution identifier
  * @param L Lower truncation point, see
  * primarycensored_tail_from_median()
  *
  * @return 1 if d is in the upper tail and there is a log survival function
  * at d, 0 otherwise
  */
int primarycensored_use_survival(data real d, real log_cdf,
                                 data int dist_id, array[] real params,
                                 data real pwindow, data int primary_id,
                                 data real L) {
  return !is_inf(d)
         && check_for_survival(dist_id, primary_id)
         && log_cdf > (
           primarycensored_tail_from_median(L, pwindow, primary_id)
           ? -log2() : log1m(1e-4)
         )
         && check_survival_delay(d, dist_id, params, pwindow, primary_id);
}

/**
  * Apply truncation normalization to a log CDF value
  * @ingroup truncation_helpers
  *
  * Computes log((F(x) - F(L)) / (F(D) - F(L)))
  *
  * @param log_cdf Log CDF value to normalize
  * @param log_cdf_L Log CDF at lower truncation point L (negative_infinity if
  *   L = -inf, i.e. no lower truncation)
  * @param log_normalizer Log normalizer from primarycensored_log_normalizer
  * @param L Lower truncation point (-inf indicates no lower truncation)
  *
  * @return Normalized log CDF value
  */
real primarycensored_apply_truncation(real log_cdf, real log_cdf_L,
                                      real log_normalizer, real L) {
  if (!is_inf(L)) {
    return log_diff_exp(log_cdf, log_cdf_L) - log_normalizer;
  } else {
    return log_cdf - log_normalizer;
  }
}

/**
  * Compute log CDFs at both truncation bounds L and D
  * @ingroup truncation_helpers
  *
  * @param L Lower truncation point (-inf indicates no lower truncation)
  * @param D Upper truncation point (+inf indicates no upper truncation)
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return 2-element vector: [log_cdf_L, log_cdf_D]
  *
  * @note F(L) for finite L is computed via primarycensored_lcdf with internal
  *   bounds `[0, +inf]` for distributions with non-negative support and
  *   `[-inf, +inf]` for distributions with support on the reals, controlled
  *   by `dist_has_positive_support(dist_id)`. The positive-support branch
  *   lets the `d <= L` early-exit short-circuit `F(L) = 0` for `L <= 0`,
  *   while the real-support branch evaluates the underlying CDF directly so
  *   F(L) is non-zero for negative L.
  */
vector primarycensored_truncation_bounds(
  data real L, data real D,
  data int dist_id, array[] real params, data real pwindow,
  data int primary_id, array[] real primary_params
) {
  vector[2] result;
  // Internal lower bound for the un-truncated distribution: 0 lets the
  // `d <= L` early-exit in primarycensored_lcdf return -inf for delays below
  // the natural support of positive-support distributions; -inf disables that
  // short-circuit so distributions with support on the reals are integrated.
  // Expression is inlined (rather than bound to a local) so Stan's data-flow
  // checker recognises it as data-only.

  // Get CDF at lower truncation point L
  if (is_inf(L)) {
    result[1] = negative_infinity();
  } else {
    result[1] = primarycensored_lcdf(
      L | dist_id, params, pwindow,
      dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
      positive_infinity(), primary_id, primary_params
    );
  }

  // Get CDF at upper truncation point D
  if (is_inf(D)) {
    result[2] = 0;
  } else {
    result[2] = primarycensored_lcdf(
      D | dist_id, params, pwindow,
      dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
      positive_infinity(), primary_id, primary_params
    );
  }

  return result;
}

/**
  * Compute the primary event censored CDF by numerical integration
  * @ingroup primary_censored_single
  *
  * The numerical path of primarycensored_cdf(), without truncation, using
  * `ode_rk45`. The integration variable ranges over the primary event time,
  * from d - pwindow to d. For delays on the non-negative reals the integrand
  * is 0 below 0, so the integral starts at 0 to keep the solver from stepping
  * over the kink there. For a truncated logistic primary (primary_id 3) the
  * integral is solved in parts around the location, with `ode_rk45_tol`.
  * The truncated Gumbel window (primary_id 4) can be a narrow spike that
  * this integral steps over, so it uses primarycensored_gumbel_numeric_cdf().
  *
  * @param d Delay
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Primary event censored CDF, not normalized for truncation
  */
real primarycensored_numeric_cdf(data real d, data int dist_id,
                                 array[] real params, data real pwindow,
                                 data int primary_id,
                                 array[] real primary_params) {
  if (primary_id == 4) {
    return primarycensored_gumbel_numeric_cdf(
      d | dist_id, params, pwindow, primary_params[1], primary_params[2]
    );
  }
  real lower_bound = dist_has_positive_support(dist_id)
                     ? fmax(d - pwindow, 0) : d - pwindow;
  int n_params = num_elements(params);
  int n_primary_params = num_elements(primary_params);
  array[n_params + n_primary_params] real theta = append_array(
    params, primary_params
  );
  array[4] int ids = {dist_id, primary_id, n_params, n_primary_params};

  vector[1] y = rep_vector(0.0, 1);
  if (primary_id != 3) {
    return ode_rk45(
      primarycensored_ode, y, lower_bound, {d}, theta, {d, pwindow}, ids
    )[1, 1];
  }
  // Solve in parts around a narrow truncated logistic density, with tighter
  // tolerances, so that the solver does not step over it
  vector[12] stops = append_row(
    tlogis_spike_times(d, pwindow, primary_params[1], primary_params[2]), d
  );
  real start = lower_bound;
  for (i in 1:12) {
    if (i < 12 && (stops[i] <= start || stops[i] >= d)) continue;
    y = ode_rk45_tol(
      primarycensored_ode, y, start, {stops[i]}, 1e-9, 1e-10, 1000000,
      theta, {d, pwindow}, ids
    )[1];
    start = stops[i];
  }
  return y[1];
}

/**
  * Compute the primary event censored CDF for a single delay
  * @ingroup primary_censored_single
  *
  * @param d Delay
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param L Minimum delay (lower truncation point)
  * @param D Upper truncation point, before secondary censoring
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Primary event censored CDF, normalized over [L, D] if truncation
  * is applied
  */
real primarycensored_cdf(data real d, data int dist_id, array[] real params,
                               data real pwindow, data real L, data real D,
                               data int primary_id,
                               array[] real primary_params) {
  real result;
  if (d <= L) {
    return 0;
  }

  if (d >= D) {
    return 1;
  }

  // Check if an analytical solution exists and applies for these parameters
  if (check_for_analytical_params(dist_id, params, primary_id,
                                  primary_params, pwindow)) {
    // Use analytical solution
    result = primarycensored_analytical_cdf(
      d | dist_id, params, pwindow, L, D, primary_id, primary_params
    );
  } else {
    // Use numerical integration for other cases. For positive-support
    // delays the integral is 0 for d <= 0.
    if (dist_has_positive_support(dist_id) && d <= 0) {
      return 0;
    }
    result = primarycensored_numeric_cdf(
      d | dist_id, params, pwindow, primary_id, primary_params
    );

    // Apply truncation normalization on log scale for numerical stability.
    // Skip when F(L) = 0 makes it a no-op (positive support, L <= 0).
    if (!is_inf(D) || L > 0 ||
        (!is_inf(L) && !dist_has_positive_support(dist_id))) {
      real log_result = log(result);
      vector[2] bounds = primarycensored_truncation_bounds(
        L, D, dist_id, params, pwindow, primary_id, primary_params
      );
      real log_cdf_L = bounds[1];
      real log_cdf_D = bounds[2];

      real log_normalizer = primarycensored_log_normalizer(log_cdf_D, log_cdf_L, L);
      log_result = primarycensored_apply_truncation(
        log_result, log_cdf_L, log_normalizer, L
      );
      result = exp(log_result);
    }
  }

  return result;
}

/**
  * Compute the primary event censored log CDF for a single delay
  * @ingroup primary_censored_single
  *
  * @param d Delay
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param L Minimum delay (lower truncation point)
  * @param D Upper truncation point, before secondary censoring
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Primary event censored log CDF, normalized over [L, D] if truncation
  * is applied
  *
  * @code
  * // Example: Weibull delay distribution with uniform primary distribution
  * real d = 3.0;
  * int dist_id = 3; // Weibull
  * array[2] real params = {2.0, 1.5}; // shape and scale
  * real pwindow = 1.0;
  * real L = 0.0;
  * real D = positive_infinity();
  * int primary_id = 1; // Uniform
  * array[0] real primary_params = rep_array(0.0, 0);
  * real log_cdf = primarycensored_lcdf(
  *   d, dist_id, params, pwindow, L, D, primary_id, primary_params
  * );
  * @endcode
  */
real primarycensored_lcdf(data real d, data int dist_id, array[] real params,
                                data real pwindow, data real L, data real D,
                                data int primary_id,
                                array[] real primary_params) {
  real result;

  if (d <= L) {
    return negative_infinity();
  }

  if (d >= D) {
    return 0;
  }

  // Check if an analytical solution exists. The internal lower bound is 0 for
  // positive-support delays (lets the d <= L early-exit return -inf for d <= 0)
  // and -inf for distributions with support on the reals.
  if (check_for_analytical_params(dist_id, params, primary_id,
                                  primary_params, pwindow)) {
    result = primarycensored_analytical_lcdf(
      d | dist_id, params, pwindow,
      dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
      positive_infinity(), primary_id, primary_params
    );
  } else {
    // Use numerical integration
    if (primary_id == 4) {
      // The truncated Gumbel integral is on the log scale, so a CDF below
      // 1e-300 is not lost
      result = primarycensored_gumbel_numeric_lcdf(
        d | dist_id, params, pwindow, primary_params[1], primary_params[2]
      );
    } else {
      result = log(primarycensored_cdf(
        d | dist_id, params, pwindow,
        dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
        positive_infinity(), primary_id, primary_params
      ));
    }
  }

  // Handle truncation normalization. Skip when F(L) = 0 makes it a no-op
  // (positive support, L <= 0) to avoid the cancelling log_diff_exp.
  if (!is_inf(D) || L > 0 ||
      (!is_inf(L) && !dist_has_positive_support(dist_id))) {
    vector[2] bounds = primarycensored_truncation_bounds(
      L, D, dist_id, params, pwindow, primary_id, primary_params
    );
    real log_cdf_L = bounds[1];
    real log_cdf_D = bounds[2];

    real log_normalizer = primarycensored_log_normalizer(log_cdf_D, log_cdf_L, L);
    result = primarycensored_apply_truncation(result, log_cdf_L, log_normalizer, L);
  }

  return result;
}

/**
  * Compute the primary event censored log PMF for a single delay
  * @ingroup primary_censored_single
  *
  * @param d Delay (integer)
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param d_upper Upper bound for the delay interval
  * @param L Minimum delay (lower truncation point)
  * @param D Upper truncation point, before secondary censoring
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Primary event censored log PMF, normalized over [L, D] if truncation
  * is applied
  *
  * @code
  * // Example: Weibull delay distribution with uniform primary distribution
  * int d = 3;
  * int dist_id = 3; // Weibull
  * array[2] real params = {2.0, 1.5}; // shape and scale
  * real pwindow = 1.0;
  * real d_upper = 4.0;
  * real L = 0.0;
  * real D = positive_infinity();
  * int primary_id = 1; // Uniform
  * array[0] real primary_params = {};
  * real log_pmf = primarycensored_lpmf(
  *   d, dist_id, params, pwindow, d_upper, L, D, primary_id, primary_params
  * );
  * @endcode
  */
real primarycensored_lpmf(data int d, data int dist_id, array[] real params,
                                data real pwindow, data real d_upper,
                                data real L, data real D, data int primary_id,
                                array[] real primary_params) {
  if (d_upper > D) {
    reject("Upper truncation point is greater than D. It is ", d_upper,
           " and D is ", D, ". Resolve this by increasing D to be greater or equal to d + swindow or decreasing swindow.");
  }
  if (d_upper <= d) {
    reject("Upper truncation point is less than or equal to d. It is ", d_upper,
           " and d is ", d, ". Resolve this by increasing d to be less than d_upper.");
  }
  if (d < L) {
    return negative_infinity();
  }
  real log_cdf_upper;
  real log_cdf_lower;
  if (check_for_exptilt(dist_id, primary_id)
      && check_for_analytical_params(dist_id, params, primary_id,
                                     primary_params, pwindow)) {
    // Share the tilt quantities of the two analytical evaluations
    vector[2] log_cdfs = primarycensored_exptilt_lcdf_pair(
      d, d_upper, dist_id, params, pwindow, primary_params[1]
    );
    log_cdf_lower = log_cdfs[1];
    log_cdf_upper = log_cdfs[2];
  } else {
    log_cdf_upper = primarycensored_lcdf(
      d_upper | dist_id, params, pwindow,
      dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
      positive_infinity(), primary_id, primary_params
    );
    log_cdf_lower = primarycensored_lcdf(
      d | dist_id, params, pwindow,
      dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
      positive_infinity(), primary_id, primary_params
    );
  }

  // In the upper tail the log CDFs round towards 0 and their difference
  // cancels, unlike that of the log survival functions
  real log_mass;
  if (primarycensored_use_survival(d, log_cdf_lower, dist_id, params,
                                   pwindow, primary_id, L)) {
    if (d_upper == d + 1 && d >= 1) {
      log_mass = primarycensored_tail_lpmf_vectorized(
        d, d, dist_id, params, pwindow, primary_id, primary_params
      )[d];
    } else {
      log_mass = primarycensored_log_cdf_diff(
        primarycensored_analytical_lccdf(
          d | dist_id, params, pwindow, primary_id, primary_params
        ),
        primarycensored_analytical_lccdf(
          d_upper | dist_id, params, pwindow, primary_id, primary_params
        )
      );
    }
  } else {
    log_mass = primarycensored_log_cdf_diff(log_cdf_upper, log_cdf_lower);
  }

  // Apply truncation normalization: log((F(d_upper) - F(d)) / (F(D) - F(L))).
  // Skip when F(L) = 0 makes it a no-op (positive support, L <= 0).
  if (!is_inf(D) || L > 0 ||
      (!is_inf(L) && !dist_has_positive_support(dist_id))) {
    real log_cdf_D;
    real log_cdf_L;

    // Get CDF at lower truncation point L
    if (is_inf(L)) {
      // No left truncation (L = -inf sentinel)
      log_cdf_L = negative_infinity();
    } else if (d == L) {
      // Reuse already computed CDF at d
      log_cdf_L = log_cdf_lower;
    } else {
      // Compute CDF at L directly
      log_cdf_L = primarycensored_lcdf(
        L | dist_id, params, pwindow,
        dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
        positive_infinity(), primary_id, primary_params
      );
    }

    // Get CDF at upper truncation point D
    if (d_upper == D) {
      log_cdf_D = log_cdf_upper;
    } else if (is_inf(D)) {
      log_cdf_D = 0;
    } else {
      log_cdf_D = primarycensored_lcdf(
        D | dist_id, params, pwindow,
        dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
        positive_infinity(), primary_id, primary_params
      );
    }

    return log_mass - primarycensored_lpmf_log_normalizer(
      log_cdf_D, log_cdf_L, L, D, dist_id, params, pwindow, primary_id,
      primary_params
    );
  } else {
    return log_mass;
  }
}

/**
  * Compute the primary event censored PMF for a single delay
  * @ingroup primary_censored_single
  *
  * @param d Delay (integer)
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param d_upper Upper bound for the delay interval
  * @param L Minimum delay (lower truncation point)
  * @param D Upper truncation point, before secondary censoring
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Primary event censored PMF, normalized over [L, D] if truncation
  * is applied
  *
  * @code
  * // Example: Weibull delay distribution with uniform primary distribution
  * int d = 3;
  * int dist_id = 3; // Weibull
  * array[2] real params = {2.0, 1.5}; // shape and scale
  * real pwindow = 1.0;
  * real swindow = 1.0;
  * real d_upper = d + swindow; // = 4.0
  * real L = 0.0;
  * real D = positive_infinity();
  * int primary_id = 1; // Uniform
  * array[0] real primary_params = {};
  * real pmf = primarycensored_pmf(d, dist_id, params, pwindow, d_upper, L, D, primary_id, primary_params);
  * @endcode
  */
real primarycensored_pmf(data int d, data int dist_id, array[] real params,
                               data real pwindow, data real d_upper,
                               data real L, data real D, data int primary_id,
                               array[] real primary_params) {
  return exp(
    primarycensored_lpmf(
      d | dist_id, params, pwindow, d_upper, L, D, primary_id, primary_params
    )
  );
}

/**
  * Compute the primary event censored log CDF at integer delays
  * @ingroup primary_censored_vectorized
  *
  * Uses primarycensored_analytical_lcdf_vectorized() when
  * check_for_analytical_vectorized() and check_for_analytical_params() are 1,
  * primarycensored_tlogis_lcdf_vectorized() when
  * check_for_tlogis_vectorized() and check_for_analytical_params() are 1, and
  * otherwise calls primarycensored_lcdf() at each delay. No truncation is
  * applied.
  *
  * @param start First delay to compute
  * @param n Last delay to compute, and the length of the result
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Vector whose element d is the log CDF at d, for d in start:n.
  * Elements before start are not computed.
  */
vector primarycensored_lcdf_vectorized(data int start, data int n,
                                       data int dist_id, array[] real params,
                                       data real pwindow, data int primary_id,
                                       array[] real primary_params) {
  if (check_for_analytical_vectorized(dist_id, primary_id, pwindow) &&
      check_for_analytical_params(dist_id, params, primary_id,
                                  primary_params, pwindow)) {
    return primarycensored_analytical_lcdf_vectorized(
      start, n, dist_id, params, pwindow, primary_id, primary_params
    );
  }
  if (check_for_tlogis_vectorized(dist_id, primary_id, pwindow)
      && check_for_analytical_params(dist_id, params, primary_id,
                                     primary_params, pwindow)) {
    return primarycensored_tlogis_lcdf_vectorized(
      start, n, dist_id, params, pwindow, primary_params[1],
      primary_params[2]
    );
  }
  vector[n] log_cdfs;
  // The internal lower bound below is 0 for positive-support delays and -inf
  // otherwise; it is inlined rather than bound to a local so Stan's type
  // checker treats it as data-only.
  for (d in start:n) {
    log_cdfs[d] = primarycensored_lcdf(
      d | dist_id, params, pwindow,
      dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
      positive_infinity(), primary_id, primary_params
    );
  }
  return log_cdfs;
}

/**
  * Compute the primary event censored log PMF for integer delays up to max_delay
  * @ingroup primary_censored_vectorized
  *
  * @param max_delay Maximum delay to compute PMF for
  * @param L Minimum delay (lower truncation point)
  * @param D Upper truncation point, before secondary censoring, must be at least max_delay + 1
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Vector of primary event censored log PMFs for delays \[0, 1\] to
  * \[max_delay, max_delay + 1\].
  *
  * This function differs from primarycensored_lpmf in that it:
  * 1. Computes PMFs for all integer delays from \[0, 1\] to \[max_delay,
  *    max_delay + 1\] in one call.
  * 2. Assumes integer delays (swindow = 1)
  * 3. Is more computationally efficient for multiple delay calculation as it
  *    reduces the number of integration calls.
  *
  * The log CDFs at the integer delays come from
  * primarycensored_lcdf_vectorized(), which uses the analytical solution
  * where check_for_analytical_vectorized() or check_for_tlogis_vectorized()
  * allows it.
  *
  * @code
  * // Example: Weibull delay distribution with uniform primary distribution
  * int max_delay = 10;
  * real L = 0.0;
  * real D = 15.0;
  * int dist_id = 3; // Weibull
  * array[2] real params = {2.0, 1.5}; // shape and scale
  * real pwindow = 7.0;
  * int primary_id = 1; // Uniform
  * array[0] real primary_params = {};

  * vector[max_delay] log_pmf =
  *   primarycensored_sone_lpmf_vectorized(
  *      max_delay, L, D, dist_id, params, pwindow, primary_id,
  *      primary_params
  *   );
  * @endcode
  */
vector primarycensored_sone_lpmf_vectorized(
  data int max_delay, data real L, data real D, data int dist_id,
  array[] real params, data real pwindow,
  data int primary_id, array[] real primary_params
) {

  int upper_interval = max_delay + 1;
  vector[upper_interval] log_pmfs;
  vector[upper_interval] log_cdfs;
  real log_normalizer;

  // Check if D is at least max_delay + 1
  if (D < upper_interval) {
    reject("D must be at least max_delay + 1");
  }

  // Compute log CDFs (without truncation normalization).
  // Start from max(1, floor(L)) to avoid computing unused CDFs when L > 0;
  // for L <= 0 (including -inf) start at 1 since F(d) = 0 for d <= 0.
  int start_idx = (!is_inf(L) && L > 0) ? max(1, to_int(floor(L))) : 1;
  // With a survival function the CDFs stop in the upper tail, at last_cdf.
  int survival = check_for_survival(dist_id, primary_id);
  int last_cdf = upper_interval;
  if (survival && pwindow >= 1 && floor(pwindow) == pwindow) {
    last_cdf = primarycensored_tail_start(
      start_idx, upper_interval, dist_id, params, to_int(pwindow), primary_id,
      primarycensored_tail_from_median(L, pwindow, primary_id)
    );
  }
  log_cdfs[1:last_cdf] = primarycensored_lcdf_vectorized(
    start_idx, last_cdf, dist_id, params, pwindow, primary_id, primary_params
  );

  // In the upper tail the log CDFs round towards 0 and their difference
  // cancels, so the log PMF there comes from the delay density
  int tail_start = last_cdf < upper_interval ? last_cdf : upper_interval + 1;
  if (survival) {
    for (d in start_idx:last_cdf) {
      if (primarycensored_use_survival(d, log_cdfs[d], dist_id, params,
                                       pwindow, primary_id, L)) {
        tail_start = d;
        break;
      }
    }
  }
  vector[max_delay] log_tail;
  if (tail_start <= max_delay) {
    log_tail = primarycensored_tail_lpmf_vectorized(
      tail_start, max_delay, dist_id, params, pwindow, primary_id,
      primary_params
    );
  }

  // Get CDF at lower truncation point L
  real log_cdf_L;
  if (is_inf(L)) {
    // No left truncation (L = -inf sentinel)
    log_cdf_L = negative_infinity();
  } else if (L >= 1 && L <= last_cdf && floor(L) == L) {
    // L is a positive integer within computed range, reuse cached value
    log_cdf_L = log_cdfs[to_int(L)];
  } else {
    // L is outside computed range or non-integer, compute directly
    log_cdf_L = primarycensored_lcdf(
      L | dist_id, params, pwindow,
      dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
      positive_infinity(), primary_id, primary_params
    );
  }

  // Compute log normalizer: log(F(D) - F(L))
  real log_cdf_D;
  if (D > upper_interval) {
    if (is_inf(D)) {
      log_cdf_D = 0; // log(1) = 0 for infinite D
    } else {
      log_cdf_D = primarycensored_lcdf(
        D | dist_id, params, pwindow,
        dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
        positive_infinity(), primary_id, primary_params
      );
    }
  } else if (last_cdf == upper_interval) {
    log_cdf_D = log_cdfs[upper_interval];
  } else {
    log_cdf_D = log_sum_exp(
      append_row(log_cdfs[last_cdf], log_tail[last_cdf:max_delay])
    );
  }

  log_normalizer = primarycensored_lpmf_log_normalizer(
    log_cdf_D, log_cdf_L, L, D, dist_id, params, pwindow, primary_id,
    primary_params
  );

  // Compute log PMFs: log((F(d) - F(d-1)) / (F(D) - F(L)))
  for (d in 1:upper_interval) {
    if (d <= L) {
      // Delay interval [d-1, d) is entirely at or below L
      log_pmfs[d] = negative_infinity();
    } else if (d - 1 < L) {
      // L falls within interval [d-1, d), so compute mass in [L, d)
      if (primarycensored_use_survival(L, log_cdf_L, dist_id, params,
                                       pwindow, primary_id, L)) {
        log_pmfs[d] = primarycensored_log_cdf_diff(
          primarycensored_analytical_lccdf(
            L | dist_id, params, pwindow, primary_id, primary_params
          ),
          primarycensored_analytical_lccdf(
            d | dist_id, params, pwindow, primary_id, primary_params
          )
        ) - log_normalizer;
      } else {
        log_pmfs[d] = primarycensored_log_cdf_diff(log_cdfs[d], log_cdf_L)
                      - log_normalizer;
      }
    } else if (d == 1 && dist_has_positive_support(dist_id)) {
      // First interval [0, 1) with L <= 0 and positive-support delay:
      // F(0) = 0, so PMF = F(1) / normalizer
      log_pmfs[d] = log_cdfs[d] - log_normalizer;
    } else if (d == 1) {
      // First interval [0, 1) with L <= 0 and real-support delay: F(0) is
      // non-zero in general, so compute it explicitly.
      real log_cdf_0 = primarycensored_lcdf(
        0.0 | dist_id, params, pwindow,
        negative_infinity(), positive_infinity(),
        primary_id, primary_params
      );
      log_pmfs[d] = primarycensored_log_cdf_diff(log_cdfs[d], log_cdf_0)
                    - log_normalizer;
    } else if (d - 1 >= tail_start) {
      log_pmfs[d] = log_tail[d - 1] - log_normalizer;
    } else {
      // Standard case: PMF = (F(d) - F(d-1)) / normalizer
      log_pmfs[d] = primarycensored_log_cdf_diff(log_cdfs[d], log_cdfs[d-1])
                    - log_normalizer;
    }
  }

  return log_pmfs;
}

/**
  * Compute the primary event censored PMF for integer delays up to max_delay
  * @ingroup primary_censored_vectorized
  *
  * @param max_delay Maximum delay to compute PMF for
  * @param L Minimum delay (lower truncation point)
  * @param D Upper truncation point, before secondary censoring, must be at least max_delay + 1
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Vector of primary event censored PMFs for integer delays 1 to
  * max_delay
  *
  * This function differs from primarycensored_pmf in that it:
  * 1. Computes PMFs for all integer delays from \[0, 1\] to \[max_delay,
  *    max_delay + 1\] in one call.
  * 2. Assumes integer delays (swindow = 1)
  * 3. Is more computationally efficient for multiple delay calculations
  *
  * @code
  * // Example: Weibull delay distribution with uniform primary distribution
  * int max_delay = 10;
  * real L = 0.0;
  * real D = 15.0;
  * int dist_id = 3; // Weibull
  * array[2] real params = {2.0, 1.5}; // shape and scale
  * real pwindow = 7.0;
  * int primary_id = 1; // Uniform
  * array[0] real primary_params = {};
  * vector[max_delay] pmf =
  *   primarycensored_sone_lpmf_vectorized(
  *      max_delay, L, D, dist_id, params, pwindow, primary_id, primary_params
  *   );
  * @endcode
  */
vector primarycensored_sone_pmf_vectorized(
  data int max_delay, data real L, data real D, data int dist_id,
  array[] real params, data real pwindow,
  data int primary_id,
  array[] real primary_params
) {
  return exp(
    primarycensored_sone_lpmf_vectorized(
      max_delay, L, D, dist_id, params, pwindow, primary_id, primary_params
    )
  );
}

/**
  * Compute the summed primary event censored log PMF for a group of delays
  * @ingroup primary_censored_vectorized
  *
  * The delays share pwindow, L and D, and each delay interval runs from
  * points[lower_index[j]] to points[upper_index[j]], so intervals can have any
  * secondary window. The log CDF is computed at most once per point, and F(L)
  * and F(D) once per group, rather than for every interval as in repeated
  * calls to the per-delay overload. The result is the same as the sum of
  * n[j] * primarycensored_lpmf(d[j] | ...) over the intervals.
  * This overload is selected by the array of counts in place of a single
  * delay.
  *
  * @param n Number of observations of each interval
  * @param points Interval end points, sorted and unique, within [L, D]
  * @param lower_index Position in points of the lower end of each interval
  * @param upper_index Position in points of the upper end of each interval
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param L Minimum delay (lower truncation point)
  * @param D Upper truncation point, before secondary censoring
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Sum over intervals of n times the log PMF, normalized over
  * [L, D] if truncation is applied
  *
  * @code
  * // Example: delays 0 (twice) and 1 with a secondary window of 2
  * array[2] int n = {2, 1};
  * array[4] real points = {0.0, 1.0, 2.0, 3.0};
  * array[2] int lower_index = {1, 2};
  * array[2] int upper_index = {3, 4};
  * int dist_id = 3; // Weibull
  * array[2] real params = {2.0, 1.5}; // shape and scale
  * array[0] real primary_params = {};
  * real lp = primarycensored_lpmf(
  *   n | points, lower_index, upper_index, dist_id, params, 1.0, 0.0,
  *   positive_infinity(), 1, primary_params
  * );
  * @endcode
  */
real primarycensored_lpmf(data array[] int n, data array[] real points,
                          data array[] int lower_index,
                          data array[] int upper_index, data int dist_id,
                          array[] real params, data real pwindow,
                          data real L, data real D, data int primary_id,
                          array[] real primary_params) {
  int n_points = size(points);
  if (n_points == 0) {
    return 0;
  }
  if (points[1] < L || points[n_points] > D) {
    reject("Points must be within [L, D]. They span ", points[1], " to ",
           points[n_points], " and [L, D] is [", L, ", ", D, "].");
  }
  // In the upper tail the masses do not come from CDFs, as in the per-delay
  // overload. With whole number points and window they are sums of the masses
  // of each day from `tail_start`, and no CDF is needed there.
  int survival = check_for_survival(dist_id, primary_id);
  int by_day = survival && pwindow >= 1 && floor(pwindow) == pwindow
               && points[n_points] >= 2 && points[n_points] < 1e6
               && (dist_has_positive_support(dist_id) || points[1] >= 1);
  for (k in 1:n_points) by_day = by_day && floor(points[k]) == points[k];
  int last = by_day ? to_int(points[n_points]) : 0;
  real tail_start = positive_infinity();
  if (by_day) {
    tail_start = primarycensored_tail_start(
      1, last, dist_id, params, to_int(pwindow), primary_id,
      primarycensored_tail_from_median(L, pwindow, primary_id)
    );
  }
  array[n_points] int needs_cdf = rep_array(0, n_points);
  for (j in 1:size(n)) {
    if (points[lower_index[j]] < tail_start) {
      needs_cdf[lower_index[j]] = 1;
      needs_cdf[upper_index[j]] = 1;
    }
  }
  vector[n_points] log_cdfs;
  vector[n_points] log_ccdfs;
  array[n_points] int tail = rep_array(0, n_points);
  for (k in 1:n_points) {
    if (needs_cdf[k]) {
      log_cdfs[k] = primarycensored_lcdf(
        points[k] | dist_id, params, pwindow,
        dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),
        positive_infinity(), primary_id, primary_params
      );
      tail[k] = survival && primarycensored_use_survival(
        points[k], log_cdfs[k], dist_id, params, pwindow, primary_id, L
      );
    } else {
      tail[k] = 1;
    }
    if (tail[k] && !by_day) {
      log_ccdfs[k] = primarycensored_analytical_lccdf(
        points[k] | dist_id, params, pwindow, primary_id, primary_params
      );
    }
  }
  vector[max(last - 1, 0)] log_days;
  if (by_day) {
    // The first day whose mass is needed
    int first = last;
    for (j in 1:size(n)) {
      if (tail[lower_index[j]]) {
        first = min(first, to_int(points[lower_index[j]]));
      }
    }
    if (first < last) {
      log_days = primarycensored_tail_lpmf_vectorized(
        first, last - 1, dist_id, params, pwindow, primary_id, primary_params
      );
    }
  }
  real lp = 0;
  for (j in 1:size(n)) {
    int from = lower_index[j];
    int to = upper_index[j];
    if (!(tail[from] && tail[to])) {
      lp += n[j] * primarycensored_log_cdf_diff(
        log_cdfs[to], log_cdfs[from]
      );
    } else if (by_day) {
      lp += n[j] * log_sum_exp(
        log_days[to_int(points[from]):(to_int(points[to]) - 1)]
      );
    } else {
      lp += n[j] * primarycensored_log_cdf_diff(
        log_ccdfs[from], log_ccdfs[to]
      );
    }
  }
  // Skip the normalization when F(L) = 0 makes it a no-op, as in the
  // per-delay overload
  if (!is_inf(D) || L > 0 ||
      (!is_inf(L) && !dist_has_positive_support(dist_id))) {
    vector[2] bounds = primarycensored_truncation_bounds(
      L, D, dist_id, params, pwindow, primary_id, primary_params
    );
    lp -= sum(n) * primarycensored_lpmf_log_normalizer(
      bounds[2], bounds[1], L, D, dist_id, params, pwindow, primary_id,
      primary_params
    );
  }
  return lp;
}
