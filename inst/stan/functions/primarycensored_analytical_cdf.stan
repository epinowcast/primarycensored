/**
  * Check if the analytical solution is built from uniform primary terms
  * @ingroup analytical_solution_helpers
  *
  * These are the delays whose censored CDF with a uniform primary is
  * primarycensored_uniform_lcdf_from_terms() applied to
  * primarycensored_uniform_terms() at d and q. Some only hold for part of
  * the parameter space, see check_uniform_terms_params().
  *
  * @param dist_id Distribution identifier for the delay distribution
  * @param primary_id Distribution identifier for the primary distribution
  *
  * @return 1 if the solution is built from uniform primary terms, 0
  * otherwise
  */
int check_for_uniform_terms(int dist_id, int primary_id) {
  if (primary_id != 1) return 0;
  return dist_id == 1 || dist_id == 2 || dist_id == 3 || dist_id == 4 ||
    dist_id == 5 || dist_id == 9 || dist_id == 13 || dist_id == 16 ||
    dist_id == 18 || dist_id == 19 || dist_id == 21 || dist_id == 22 ||
    dist_id == 29;
}

/**
  * Check if the uniform primary log CDF has a C++ version
  * @ingroup analytical_solution_helpers
  *
  * These delays use primarycensored_uniform_lcdf() and
  * primarycensored_uniform_lcdf_vectorized(), which have C++ versions.
  * The log-logistic goes through primarycensored_loglogistic_uniform_lcdf()
  * and primarycensored_loglogistic_uniform_lcdf_vectorized(), which call
  * them and use the numerical CDF where the solution is ill conditioned.
  * The beta delay stays in Stan: with integer delays and windows its terms
  * are at 0 or past its support, so there is no special function to speed
  * up.
  *
  * @param dist_id Distribution identifier for the delay distribution
  *
  * @return 1 for lognormal (1), gamma (2), Weibull (3), exponential (4),
  * generalised gamma (5), chi-square (13), inverse gamma (16), normal (18),
  * inverse chi-square (19), Pareto (21), scaled inverse chi-square (22)
  * and log-logistic (29) delays, 0 otherwise
  */
int check_for_cpp_uniform(int dist_id) {
  return dist_id == 1 || dist_id == 2 || dist_id == 3 || dist_id == 4 ||
    dist_id == 5 || dist_id == 13 || dist_id == 16 || dist_id == 18 ||
    dist_id == 19 || dist_id == 21 || dist_id == 22 || dist_id == 29;
}

/**
  * Check the uniform primary terms are valid for the delay parameters
  * @ingroup analytical_solution_helpers
  *
  * The Inverse gamma terms need a finite mean, `alpha > 1`, and the Inverse
  * chi-square (19) and Scaled inverse chi-square (22) need `nu > 2`. The
  * Log-logistic (29) partial expectation needs a shape of at least 0.01.
  * Otherwise the numerical path is used.
  *
  * @param dist_id Distribution identifier for the delay distribution
  * @param params Array of distribution parameters
  *
  * @return 1 if the uniform primary terms are valid for the parameters, 0
  * otherwise
  */
int check_uniform_terms_params(int dist_id, array[] real params) {
  if (dist_id == 16) return params[1] > 1;
  if (dist_id == 19 || dist_id == 22) return params[1] > 2;
  if (dist_id == 29) return params[2] >= 0.01;
  return 1;
}

/**
  * Check if an analytical solution exists for the given distribution
  * combination
  * @ingroup analytical_solution_helpers
  *
  * The non-parametric step (26) and discrete-hazard (27, 28) delays are
  * analytic for every primary `primary_lcdf` currently supports, the uniform
  * (1), exponential growth (2), truncated logistic (3) and truncated Gumbel
  * (4). That list is repeated by hand below, so adding a primary to
  * `primary_lcdf` does not extend the analytic path on its own: without a
  * matching update here the new primary silently falls back to numerical
  * integration.
  *
  * @param dist_id Distribution identifier for the delay distribution
  * @param primary_id Distribution identifier for the primary distribution
  *
  * @return 1 if an analytical solution exists, 0 otherwise
  */
int check_for_analytical(int dist_id, int primary_id) {
  // Delays with uniform primary terms and a Uniform primary, see
  // check_for_uniform_terms()
  if (check_for_uniform_terms(dist_id, primary_id)) return 1;
  // Keep this primary list in sync with `primary_lcdf`; see the note above.
  if (dist_id == 26 || dist_id == 27 || dist_id == 28) {
    return primary_id == 1 || primary_id == 2 || primary_id == 3 ||
      primary_id == 4;
  }
  return 0; // No analytical solution for other combinations
}

/**
  * Check if the analytical solution applies for the given parameters
  * @ingroup analytical_solution_helpers
  *
  * This is check_for_analytical() with check_uniform_terms_params() and, for
  * the exponentially tilted solutions, which check_for_analytical() does not
  * include, that the tilted delay exists, see check_for_tilt_transform(). The
  * truncated logistic solutions, also not in check_for_analytical(), need a
  * truncation rule for each series and the largest tilt of the delay, see
  * check_for_tlogis_params(). The truncated Gumbel solutions, also not in
  * check_for_analytical(), need a usable series, see
  * check_for_gumbel_params(). It chooses the path in primarycensored_cdf()
  * and primarycensored_lcdf().
  *
  * @param dist_id Distribution identifier for the delay distribution
  * @param params Array of delay distribution parameters
  * @param primary_id Distribution identifier for the primary distribution
  * @param primary_params Array of primary distribution parameters
  * @param pwindow Primary event window
  *
  * @return 1 if the analytical solution applies, 0 if the numerical path is
  * needed
  */
int check_for_analytical_params(int dist_id, array[] real params,
                                int primary_id, array[] real primary_params,
                                data real pwindow) {
  if (check_for_exptilt(dist_id, primary_id)) {
    return check_for_tilt_transform(dist_id, -primary_params[1], params);
  }
  if (check_for_tlogis(dist_id, primary_id)) {
    return check_for_tlogis_params(dist_id, params, primary_params, pwindow);
  }
  if (check_for_gumbel(dist_id, primary_id)) {
    return check_for_gumbel_params(
      dist_id, params, primary_params[1], primary_params[2]
    );
  }
  return check_for_analytical(dist_id, primary_id) &&
    check_uniform_terms_params(dist_id, params);
}

/**
  * Combine the uniform primary terms at d and q into the censored log CDF
  * @ingroup analytical_solution_helpers
  *
  * For a delay T with mean E and a uniform primary over a window of width
  * w_P, the primary event censored CDF at d is
  *   F_{S+}(d) = (A - B) / w_P, with
  *   A = d * F_T(d) + E * tilde F_T(q),
  *   B = q * F_T(q) + E * tilde F_T(d),
  * where q = max(d - w_P, 0) and tilde F_T is the CDF of the partial
  * expectation distribution. Each of A and B is a sum of one term at d and
  * one at q, and those terms depend on d or q alone (see
  * primarycensored_uniform_terms()). Ordering A >= B is guaranteed by
  * F_{S+}(d) >= 0.
  *
  * Delays with support on the reals use q = d - w_P. Delays with one
  * positive antiderivative G of F_T have terms [log G(t), -inf].
  *
  * @param terms_d Terms at d from primarycensored_uniform_terms()
  * @param terms_q Terms at q from primarycensored_uniform_terms()
  * @param pwindow Primary event window
  *
  * @return Log of the primary event censored CDF at d
  */
real primarycensored_uniform_lcdf_from_terms(vector terms_d, vector terms_q,
                                             data real pwindow) {
  real log_A = log_sum_exp(terms_d[1], terms_q[2]);
  real log_B = log_sum_exp(terms_q[1], terms_d[2]);
  // Deep enough into the lower tail every term underflows together, or the
  // two agree to rounding. `log_diff_exp` would then give NaN, so return the
  // limit directly.
  if (log_A <= log_B) {
    return negative_infinity();
  }
  real log_cdf = log_diff_exp(log_A, log_B) - log(pwindow);
  // Rounding can put the upper tail a few ulp above 1. Not fmin, which
  // would turn a NaN into 0.
  return log_cdf > 0 ? 0 : log_cdf;
}

/**
  * Compute the uniform primary terms at t for a Gamma delay
  * @ingroup analytical_solution_helpers
  *
  * F_T(t; k) comes from F_T(t; k + 1) and the recursion
  * P(k, y) = P(k + 1, y) + y^k e^{-y} / Gamma(k + 1), with y = rate * t,
  * which adds terms so stays accurate in the lower tail. Rejects a rate that
  * is not positive and finite.
  *
  * @param t Time (d or q)
  * @param params Array of Gamma distribution parameters [shape, rate]
  *
  * @return Vector [log(t * F_T(t; k)), log(E * F_T(t; k + 1))], both
  * `-inf` for t <= 0
  */
vector primarycensored_gamma_uniform_terms(real t,
                                           array[] real params) {
  if (t <= 0) {
    return rep_vector(negative_infinity(), 2);
  }
  real shape = params[1];
  real rate = params[2];
  real log_rate = gamma_log_rate(rate);
  // log E where E = k * theta = shape / rate is the mean of the delay
  real log_E = log(shape) - log_rate;
  real log_t = log(t);
  real log_y = log_t + log_rate;
  real log_F_T_kp1 = gamma_lcdf_logx(log_y, shape + 1);
  real log_lead = gamma_lead_logx(log_y, shape);
  return [
    log_t + log_sum_exp(log_F_T_kp1, log_lead),
    log_E + log_F_T_kp1
  ]';
}

/**
  * Compute the uniform primary terms at t for a Lognormal delay
  * @ingroup analytical_solution_helpers
  *
  * The partial expectation is not small where its normal CDF underflows, as
  * exp(mu + sigma^2 / 2) is large there. Both terms are therefore kept on
  * the log scale, and dropped only together, for t <= 0 and where log F_T(t)
  * is below -5e5. They are then constants. Adding a `-inf` log CDF to the
  * parameter-dependent `log_E` would leave an edge back to the parameters
  * that `log_sum_exp` differentiates to `exp(-inf - -inf)`.
  *
  * @param t Time (d or q)
  * @param params Array of Lognormal distribution parameters [mu, sigma]
  *
  * @return Vector [log(t * F_T(t)), log(E * tilde F_T(t))]. Rejects a mu that
  * is not finite and a sigma that is not positive and finite.
  */
vector primarycensored_lognormal_uniform_terms(real t,
                                               array[] real params) {
  real mu = params[1];
  real sigma = params[2];
  if (t <= 0) {
    return rep_vector(negative_infinity(), 2);
  }
  if (is_nan(mu) || is_inf(mu)) {
    reject("Lognormal meanlog must be finite, found ", mu);
  }
  if (!(sigma > 0) || is_inf(sigma)) {
    reject("Lognormal sdlog must be positive finite, found ", sigma);
  }
  real z = (log(t) - mu) / sigma;
  if (z < -1000) {
    return rep_vector(negative_infinity(), 2);
  }
  // log E where E = exp(mu + sigma^2/2) is the mean of the delay
  real log_E = mu + 0.5 * square(sigma);
  return [
    log(t) + primarycensored_log_std_normal_cdf(z),
    log_E + primarycensored_log_std_normal_cdf(z - sigma)
  ]';
}

/**
  * Compute the log of the lower incomplete gamma function
  * @ingroup analytical_solution_helpers
  *
  * This function is used in the analytical solution for the primary censored
  * Weibull distribution with uniform primary censoring. It corresponds to the
  * Weibull partial moment M(t) / λ of the analytic solutions vignette.
  *
  * @param t Upper bound of integration
  * @param shape Shape parameter (k) of the Weibull distribution
  * @param scale Scale parameter (λ) of the Weibull distribution
  *
  * @return Log of g(t; λ, k) = γ(1 + 1/k, (t/λ)^k)
  */
real log_weibull_g(real t, real shape, real scale) {
  real a = 1 + inv(shape);
  // log P(a, x) for x = (t / scale)^shape. gamma_lcdf_logx() keeps the
  // shape gradient accurate where x is small against a, as for small shapes,
  // which gamma_p() and gamma_lcdf() do not.
  return gamma_lcdf_logx(shape * (log(t) - log(scale)), a) + lgamma(a);
}

/**
  * Compute the uniform primary terms at t for a Weibull delay
  * @ingroup analytical_solution_helpers
  *
  * For Weibull, E = scale (lambda) and tilde F_T(t) = g(t; lambda, k).
  *
  * @param t Time (d or q)
  * @param params Array of Weibull distribution parameters [shape, scale]
  *
  * @return Vector [log(t * F_T(t)), log(scale * g(t; lambda, k))], both
  * `-inf` for t <= 0
  */
vector primarycensored_weibull_uniform_terms(real t,
                                             array[] real params) {
  if (t <= 0) {
    return rep_vector(negative_infinity(), 2);
  }
  real shape = params[1];
  real scale = params[2];
  // Outside the vector literal, as these can reject
  real log_t_F_T = log(t) + weibull_lcdf(t | shape, scale);
  real log_E_tF_T = log(scale) + log_weibull_g(t, shape, scale);
  return [log_t_F_T, log_E_tF_T]';
}

/**
  * Compute the uniform primary terms at t for a generalised gamma delay
  * @ingroup analytical_solution_helpers
  *
  * Uses the Stacy parameterisation of `flexsurv::pgengamma.orig()`, see
  * `gengamma_lcdf`. The mean is E = scale * Gamma(k + 1/shape) / Gamma(k)
  * and the partial expectation distribution is the generalised gamma with k
  * replaced by k + 1/shape, so this generalises the Gamma (shape = 1) and
  * Weibull (k = 1) solutions.
  *
  * @param t Time (d or q)
  * @param params Array of generalised gamma distribution parameters
  * [shape, scale, k]
  *
  * @return Vector [log(t * F_T(t)), log(E * tilde F_T(t))], both `-inf` for
  * t <= 0
  */
vector primarycensored_gengamma_uniform_terms(real t,
                                              array[] real params) {
  if (t <= 0) {
    return rep_vector(negative_infinity(), 2);
  }
  real shape = params[1];
  real scale = params[2];
  real k = params[3];
  real k_shift = k + inv(shape);
  real log_E = log(scale) + lgamma_increment(k, inv(shape));
  // Outside the vector literal, as these can reject
  real log_t_F_T = log(t) + gengamma_lcdf(t | shape, scale, k);
  real log_E_tF_T = log_E + gengamma_lcdf(t | shape, scale, k_shift);
  return [log_t_F_T, log_E_tF_T]';
}

// Log-logistic delay. With scale s and shape k, F(x) = 1 / (1 + (x / s)^(-k))
// and the partial expectation is int_0^t u f(u) du = t F(t) r_{1/k}(A) for
// A = (t / s)^k and r_a(A) = (1 + A) / A^(a + 1) int_0^A y^a / (1 + y)^2 dy.
// The ratio r_a is computed from three series that do not cancel, as the R
// function `.loglogistic_ratio()`. The parameters are [scale, shape], the
// order of Stan's loglogistic_cdf().

/**
  * Compute the log CDF of the log-logistic distribution
  * @ingroup delay_log_cdfs
  *
  * @param y Value at which to evaluate the log CDF (y > 0)
  * @param scale Scale parameter
  * @param shape Shape parameter
  *
  * @return Log CDF of the log-logistic distribution
  */
real primarycensored_loglogistic_lcdf(real y, real scale, real shape) {
  return -log1p_exp(-shape * (log(y) - log(scale)));
}

/**
  * Compute the log survival of the log-logistic distribution
  * @ingroup delay_log_cdfs
  *
  * @param y Value at which to evaluate the log survival (y > 0)
  * @param scale Scale parameter
  * @param shape Shape parameter
  *
  * @return Log survival of the log-logistic distribution
  */
real primarycensored_loglogistic_lccdf(real y, real scale, real shape) {
  return -log1p_exp(shape * (log(y) - log(scale)));
}

/**
  * Partial moment ratio of the log-logistic for A up to 1
  * @ingroup analytical_solution_helpers
  *
  * @param a Power, non-negative
  * @param log_A Log of A, at most 0
  * @param tol Relative tolerance of the series
  *
  * @return r_a(A)
  */
real loglogistic_ratio_small(real a, real log_A, real tol) {
  real A = exp(log_A);
  real B = A / (1 + A);
  real weight = exp(-a * log1p(A));
  real total = weight / (a + 1);
  for (m in 0:5000) {
    weight *= B * (a + m) / (m + 1);
    real term = weight / (a + m + 2);
    total += term;
    if (term <= tol * total) break;
  }
  return total;
}

/**
  * Partial moment M_a(1) of the log-logistic from the digamma function
  * @ingroup analytical_solution_helpers
  *
  * @param a Power, non-negative
  *
  * @return M_a(1)
  */
real loglogistic_partial_at_one(real a) {
  if (a <= 0) return 0.5;
  return 0.5 * (a * (digamma((a + 1) / 2) - digamma(a / 2)) - 1);
}

/**
  * Power series of M_a(A) - M_a(1) in tau = (A - 1) / (A + 1)
  * @ingroup analytical_solution_helpers
  *
  * The recurrence runs on the terms times tau^j so a large power does not
  * overflow.
  *
  * @param a Power, non-negative
  * @param tau Point, at most 1 / 2
  * @param tol Relative tolerance of the series
  *
  * @return M_a(A) - M_a(1)
  */
real loglogistic_tau_integral(real a, real tau, real tol) {
  real shift = 2 * a * tau;
  real tau_sq = square(tau);
  real previous = 0;
  real current = 1;
  real total = 1;
  for (j in 0:5000) {
    real following = (shift * current + (j - 1) * tau_sq * previous)
                     / (j + 1);
    previous = current;
    current = following;
    total += current / (j + 2);
    if (current <= tol * total) break;
  }
  return 0.5 * tau * total;
}

/**
  * Term of the tail series of the log-logistic partial moment ratio
  * @ingroup analytical_solution_helpers
  *
  * A^(-a) int_3^A y^(a - m - 2) dy, finite at a = m + 1.
  *
  * @param a Power, non-negative
  * @param m Term of the series in 1 / y
  * @param log_A Log of the upper limit, above log(3)
  * @param shrink (3 / A)^a, passed so it is computed once
  *
  * @return The term
  */
real loglogistic_tail_term(real a, int m, real log_A, real shrink) {
  real ell = log_A - log(3);
  real x = a - m - 1;
  real z = x * ell;
  if (abs(z) < 1) {
    // Series for (1 - exp(-z)) / z, to keep its derivative in a
    real exprel = abs(z) < 1e-2
                  ? 1 - z / 2 + square(z) / 6 - z * square(z) / 24
                    + square(square(z)) / 120 - z * square(square(z)) / 720
                  : -expm1(-z) / z;
    return exp(-(m + 1) * log_A) * ell * exprel;
  }
  return (exp(-(m + 1) * log_A)
          - shrink * pow(3.0, -(m + 1))) / x;
}

/**
  * Partial moment ratio of the log-logistic for A above the tail start
  * @ingroup analytical_solution_helpers
  *
  * @param a Power, non-negative
  * @param log_A Log of A, above log(3)
  * @param tol Relative tolerance of the series
  *
  * @return r_a(A)
  */
real loglogistic_ratio_large(real a, real log_A, real tol) {
  // M_a(3) / 3^a, the integral up to the start of the tail series
  real at_start = (loglogistic_partial_at_one(a)
                   + loglogistic_tau_integral(a, 0.5, tol))
                  * exp(-a * log(3));
  real shrink = exp(-a * (log_A - log(3)));
  real total = shrink * at_start;
  // Every term is proportional to log(A / 3) close to A = 3, so the stop is
  // scaled by it. Otherwise the series stops after one term there and its
  // derivative in log(A) is wrong.
  real stop = tol * fmin(log_A - log(3), 1);
  for (m in 0:200) {
    real term = (m + 1) * loglogistic_tail_term(a, m, log_A, shrink);
    total += m % 2 == 0 ? term : -term;
    if (abs(term) <= stop * abs(total)) break;
  }
  return (1 + exp(-log_A)) * total;
}

/**
  * Partial moment ratio r_a(A) of the log-logistic
  * @ingroup analytical_solution_helpers
  *
  * @param a Power, non-negative
  * @param log_A Log of A
  * @param tol Relative tolerance of the series
  *
  * @return r_a(A), at most 1 / (a + 1)
  */
real loglogistic_moment_ratio(real a, real log_A, real tol) {
  if (log_A <= 0) {
    return loglogistic_ratio_small(a, log_A, tol);
  }
  if (log_A > log(3)) {
    return loglogistic_ratio_large(a, log_A, tol);
  }
  // 1 < A <= 3
  real A = exp(log_A);
  real tau = (A - 1) / (A + 1);
  return (loglogistic_partial_at_one(a) + loglogistic_tau_integral(a, tau, tol))
         * (1 + A) / A * exp(-a * log_A);
}

/**
  * Rounding error scale of a value held on the log scale
  * @ingroup analytical_solution_helpers
  *
  * @param x Value on the log scale
  *
  * @return x + log(1 + |x|), `-inf` for `-inf`
  */
real loglogistic_log_error_scale(real x) {
  if (x == negative_infinity()) return negative_infinity();
  return x + log1p(abs(x));
}

/**
  * Check if a window difference of the partial expectation is ill conditioned
  * @ingroup analytical_solution_helpers
  *
  * The CDF is a difference of t F(t) terms at d and d - pwindow over pwindow.
  * The bound on its error is 4e-16 times the two scaled terms. It is too
  * large where it exceeds 1e-8 of the smaller of the CDF and the survival,
  * not taken below 1e-15 in the upper tail, or 1e-6 of the density of the
  * CDF, not taken below 1e-13 of the smaller tail. The R equivalent is
  * `.loglogistic_uniform_ill()`.
  *
  * @param log_t_cdf_d Log of d F(d), see
  * primarycensored_loglogistic_uniform_terms()
  * @param log_t_cdf_q Log of q F(q), `-inf` for q <= 0
  * @param d Delay
  * @param pwindow Primary event window
  * @param log_cdf Log CDF at d from the solution, NaN where it failed
  *
  * @return 1 if the numerical CDF is needed, 0 otherwise
  */
int loglogistic_window_ill_conditioned(real log_t_cdf_d, real log_t_cdf_q,
                                       real d, data real pwindow,
                                       real log_cdf) {
  if (is_nan(log_cdf)) return 1;
  if (log_t_cdf_d == negative_infinity()) return 0;
  real log_error = log(4e-16) - log(pwindow) + log_sum_exp(
    loglogistic_log_error_scale(log_t_cdf_d),
    loglogistic_log_error_scale(log_t_cdf_q)
  );
  real log_cdf_q = log_t_cdf_q == negative_infinity()
                   ? negative_infinity() : log_t_cdf_q - log(d - pwindow);
  real log_density = primarycensored_log_diff_exp(
    log_t_cdf_d - log(d), log_cdf_q
  ) - log(pwindow);
  real log_capped = fmin(log_cdf, 0);
  // log1m_exp(0) has an infinite derivative, which would make the gradient
  // NaN even though this check does not change the log CDF
  real log_tail = log_capped < 0 ? fmin(log_capped, log1m_exp(log_capped))
                                 : negative_infinity();
  real log_limit = log(1e-8) + log_tail;
  if (log_capped > -log2()) {
    log_limit = fmax(log_limit, log(1e-15));
  }
  log_limit = fmin(
    log_limit, fmax(log(1e-6) + log_density, log(1e-13) + log_tail)
  );
  return log_error > log_limit;
}

/**
  * ODE system for the numerical log-logistic primary event censored CDF
  * @ingroup ode
  *
  * The integrand is the delay CDF, or the survival, at d - x, integrated
  * from x = 0 so the resolution does not fall as d grows. It is divided by
  * its bound so the absolute tolerance is relative to the integral. The
  * bound is the delay CDF at d for the CDF.
  *
  * @param x Primary event time
  * @param y State, the scaled integral
  * @param theta Parameters [scale, shape, log of the scale of the integrand]
  * @param x_r Real data [d]
  * @param x_i Integer data [1 to integrate the survival]
  *
  * @return Derivative of the state
  */
vector loglogistic_numeric_ode(real x, vector y, array[] real theta,
                               array[] real x_r, array[] int x_i) {
  real u = x_r[1] - x;
  real log_delay;
  if (u <= 0) {
    log_delay = x_i[1] ? 0 : negative_infinity();
  } else if (x_i[1]) {
    log_delay = primarycensored_loglogistic_lccdf(u | theta[1], theta[2]);
  } else {
    log_delay = primarycensored_loglogistic_lcdf(u | theta[1], theta[2]);
  }
  return rep_vector(exp(log_delay - theta[3]), 1);
}

/**
  * Log of the numerical log-logistic primary event censored CDF
  * @ingroup analytical_solution_helpers
  *
  * The CDF used where the uniform solution is not accurate. It integrates
  * the delay CDF over the primary event time with an ODE solver, see
  * loglogistic_numeric_ode(), with a relative tolerance of 1e-13 and an
  * absolute tolerance of 1e-20 for the scaled integrand. The survival is
  * integrated where the delay CDF at the window midpoint is above a half, so
  * the upper tail keeps its relative precision.
  *
  * @param d Delay
  * @param params Array of log-logistic parameters [scale, shape]
  * @param pwindow Primary event window
  *
  * @return Log of the numerical primary event censored CDF with a uniform
  * primary, at most 0, `-inf` for d <= 0
  */
real loglogistic_numeric_lcdf(data real d, array[] real params,
                              data real pwindow) {
  if (d <= 0) return negative_infinity();
  real x_end = fmin(d, pwindow);
  real mid = d - 0.5 * pwindow;
  int use_survival = mid > 0
              && primarycensored_loglogistic_lcdf(mid | params[1], params[2])
                 > -log2();
  real log_scale = use_survival
                   ? 0
                   : primarycensored_loglogistic_lcdf(d | params[1], params[2]);
  real integral = ode_rk45_tol(
    loglogistic_numeric_ode, rep_vector(0.0, 1), 0.0, {x_end}, 1e-13, 1e-20,
    1000000, {params[1], params[2], log_scale}, {d}, {use_survival}
  )[1, 1];
  if (use_survival) {
    real survival = integral / pwindow;
    if (d < pwindow) {
      survival += 1 - d / pwindow;
    }
    return survival >= 1 ? negative_infinity() : log1m(survival);
  }
  return integral > 0 ? fmin(log(integral) + log_scale - log(pwindow), 0)
                      : negative_infinity();
}

/**
  * Compute log(t F(t)) for a log-logistic delay
  * @ingroup analytical_solution_helpers
  *
  * The first of the uniform primary terms, see
  * primarycensored_loglogistic_uniform_terms().
  *
  * @param t Time (d or q)
  * @param params Array of log-logistic distribution parameters
  * [scale, shape]
  *
  * @return log(t F(t)), `-inf` for t <= 0
  */
real loglogistic_log_tf(real t, array[] real params) {
  if (t <= 0) return negative_infinity();
  return log(t) - log1p_exp(-params[2] * (log(t) - log(params[1])));
}

/**
  * Compute the uniform primary terms at t for a log-logistic delay
  * @ingroup analytical_solution_helpers
  *
  * The partial expectation is t F(t) r_{1/shape}(A), see
  * loglogistic_moment_ratio().
  *
  * @param t Time (d or q)
  * @param params Array of log-logistic distribution parameters
  * [scale, shape]
  *
  * @return Vector [log(t * F_T(t)), log(E * tilde F_T(t))], both `-inf` for
  * t <= 0
  */
vector primarycensored_loglogistic_uniform_terms(real t,
                                                 array[] real params) {
  if (t <= 0) {
    return rep_vector(negative_infinity(), 2);
  }
  real shape = params[2];
  real log_ratio = shape * (log(t) - log(params[1]));
  real log_t_F_T = loglogistic_log_tf(t, params);
  return [
    log_t_F_T,
    log_t_F_T + log(loglogistic_moment_ratio(1 / shape, log_ratio, 1e-16))
  ]';
}

/**
  * Compute the uniform primary terms at t for an Exponential delay
  * @ingroup analytical_solution_helpers
  *
  * The antiderivative of F_T is G(t) = t - 1 / rate + exp(-rate * t) / rate,
  * so the terms are [log G(t), -inf]. A series is used below `rate * t = 0.1`
  * where the difference cancels.
  *
  * @param t Time (d or q)
  * @param params Array of Exponential distribution parameters [rate]
  *
  * @return Vector [log G(t), -inf], both `-inf` for t <= 0
  */
vector primarycensored_exponential_uniform_terms(real t,
                                                 array[] real params) {
  if (t <= 0) {
    return rep_vector(negative_infinity(), 2);
  }
  real rate = params[1];
  real x = rate * t;
  real log_x_shortfall;
  if (x < 0.1) {
    // x - 1 + exp(-x) = x^2 / 2 * sum_k 2 (-x)^k / (k + 2)!
    real term = 1;
    real series = 1;
    for (k in 1:10) {
      term *= -x / (k + 2);
      series += term;
    }
    log_x_shortfall = 2 * log(x) - log2() + log(series);
  } else {
    log_x_shortfall = log_diff_exp(log(x), log1m_exp(-x));
  }
  return [log_x_shortfall - log(rate), negative_infinity()]';
}

/**
  * Compute the uniform primary terms at t for a Normal delay
  * @ingroup analytical_solution_helpers
  *
  * The positive antiderivative of F_T is
  * G(t) = sigma * (z * Phi(z) + phi(z)) with z = (t - mu) / sigma.
  *
  * @param t Time (d or q)
  * @param params Array of Normal distribution parameters [mu, sigma]
  *
  * @return Vector [log G(t), -inf]
  */
vector primarycensored_normal_uniform_terms(real t, array[] real params) {
  real mu = params[1];
  real sigma = params[2];
  real z = (t - mu) / sigma;
  real log_g;
  if (z < -10) {
    // z * Phi(z) and phi(z) cancel, so use the asymptotic series
    real y = inv(square(z));
    real term = 1;
    real series = 1;
    for (k in 1:20) {
      term *= -(2 * k + 1) * y;
      series += term;
    }
    log_g = std_normal_lpdf(z) + log(y) + log(series);
  } else {
    // erfc has an exact autodiff derivative, unlike std_normal_lcdf
    log_g = log(exp(std_normal_lpdf(z)) + z * 0.5 * erfc(-z / sqrt2()));
  }
  return [log(sigma) + log_g, negative_infinity()]';
}

/**
  * Compute the uniform primary terms at t for a Beta delay
  * @ingroup analytical_solution_helpers
  *
  * The mean is E = a / (a + b) and the partial expectation distribution is
  * the Beta with shape1 `a + 1`. For t >= 1 both CDFs are 1.
  *
  * @param t Time (d or q)
  * @param params Array of Beta distribution parameters [a, b]
  *
  * @return Vector [log(t * F_T(t)), log(E * tilde F_T(t))], both `-inf` for
  * t <= 0
  */
vector primarycensored_beta_uniform_terms(real t, array[] real params) {
  if (t <= 0) {
    return rep_vector(negative_infinity(), 2);
  }
  real a = params[1];
  real b = params[2];
  real log_E = log(a) - log(a + b);
  if (t >= 1) {
    return [log(t), log_E]';
  }
  // Outside the vector literal, as these can reject
  real log_t_F_T = log(t) + beta_lcdf(t | a, b);
  real log_E_tF_T = log_E + beta_lcdf(t | a + 1, b);
  return [log_t_F_T, log_E_tF_T]';
}

/**
  * Compute the log CDF of an Inverse gamma delay
  * @ingroup delay_log_cdfs
  *
  * The CDF is Q(alpha, x) with x = beta / y, see gamma_lcdf_lccdf_logx().
  * Unlike `inv_gamma_lcdf` it does not underflow in the lower tail.
  *
  * @param y Positive value at which the log CDF is evaluated
  * @param alpha Shape parameter
  * @param beta Scale parameter
  *
  * @return Log CDF at y
  */
real primarycensored_inv_gamma_lcdf(real y, real alpha, real beta) {
  return gamma_lcdf_lccdf_logx(log(beta) - log(y), alpha)[2];
}

/**
  * Compute the uniform primary terms at t for an Inverse gamma delay
  * @ingroup analytical_solution_helpers
  *
  * The mean is E = beta / (alpha - 1) and the partial expectation
  * distribution is the Inverse gamma with shape `alpha - 1`, so `alpha > 1`
  * is required. This is not checked here, so callers must first apply
  * check_uniform_terms_params().
  *
  * @param t Time (d or q)
  * @param params Array of Inverse gamma distribution parameters
  * [alpha, beta]
  *
  * @return Vector [log(t * F_T(t)), log(E * tilde F_T(t))], both `-inf` for
  * t <= 0
  */
vector primarycensored_invgamma_uniform_terms(real t, array[] real params) {
  real alpha = params[1];
  real beta = params[2];
  if (t <= 0) {
    return rep_vector(negative_infinity(), 2);
  }
  real log_E = log(beta) - log(alpha - 1);
  // Outside the vector literal, as these can reject
  real log_t_F_T = log(t) + primarycensored_inv_gamma_lcdf(t | alpha, beta);
  real log_E_tF_T = log_E
                    + primarycensored_inv_gamma_lcdf(t | alpha - 1, beta);
  return [log_t_F_T, log_E_tF_T]';
}

/**
  * Compute the uniform primary terms at t for a Pareto delay
  * @ingroup analytical_solution_helpers
  *
  * The antiderivative of F_T from `y_min` is
  * G(t) = y_min * (delta + expm1(-(alpha - 1) * L) / (alpha - 1)), with
  * delta = t / y_min - 1 and L = log(t / y_min). It holds for every
  * `alpha > 0`. A series in L is used when `L * max(1, |alpha - 1|) < 0.1`
  * where the terms cancel.
  *
  * @param t Time (d or q)
  * @param params Array of Pareto distribution parameters [y_min, alpha]
  *
  * @return Vector [log G(t), -inf], both `-inf` for t <= y_min
  */
vector primarycensored_pareto_uniform_terms(real t, array[] real params) {
  real y_min = params[1];
  real alpha = params[2];
  if (t <= y_min) {
    return rep_vector(negative_infinity(), 2);
  }
  real L = log(t) - log(y_min);
  real e = alpha - 1;
  real log_G_over_y_min;
  if (L * fmax(1, abs(e)) < 0.1) {
    // sum_{n >= 2} L^n / n! * (1 + (-1)^n e^(n - 1))
    real power = L;
    real e_power = 1;
    real g = 0;
    for (n in 2:14) {
      power *= L / n;
      e_power *= e;
      g += power * (1 + (n % 2 == 0 ? e_power : -e_power));
    }
    log_G_over_y_min = log(g);
  } else {
    real u = -e * L;
    // expm1(u) / u, with a series near 0 so the derivative is finite
    real expm1_over_u = abs(u) < 1e-4
      ? 1 + u * (0.5 + u * (inv(6) + u * inv(24))) : expm1(u) / u;
    log_G_over_y_min = log(expm1(L) - L * expm1_over_u);
  }
  return [log(y_min) + log_G_over_y_min, negative_infinity()]';
}

/**
  * Compute the uniform primary terms at t for a delay distribution
  * @ingroup analytical_solution_helpers
  *
  * @param t Time (d or q)
  * @param dist_id Distribution identifier (1: Lognormal, 2: Gamma,
  *   3: Weibull, 4: Exponential, 5: Generalised gamma, 9: Beta,
  *   13: Chi-square, 16: Inverse gamma, 18: Normal, 19: Inverse chi-square,
  *   21: Pareto, 22: Scaled inverse chi-square, 29: Log-logistic), see
  *   check_for_uniform_terms()
  * @param params Array of distribution parameters
  *
  * @return Vector of the two terms at t, see
  * primarycensored_uniform_lcdf_from_terms()
  */
vector primarycensored_uniform_terms(real t, data int dist_id,
                                     array[] real params) {
  if (dist_id == 2) {
    return primarycensored_gamma_uniform_terms(t, params);
  } else if (dist_id == 1) {
    return primarycensored_lognormal_uniform_terms(t, params);
  } else if (dist_id == 3) {
    return primarycensored_weibull_uniform_terms(t, params);
  } else if (dist_id == 5) {
    return primarycensored_gengamma_uniform_terms(t, params);
  } else if (dist_id == 4) {
    return primarycensored_exponential_uniform_terms(t, params);
  } else if (dist_id == 18) {
    return primarycensored_normal_uniform_terms(t, params);
  } else if (dist_id == 16) {
    return primarycensored_invgamma_uniform_terms(t, params);
  } else if (dist_id == 13) {
    // Gamma with shape nu / 2 and rate 1 / 2
    return primarycensored_gamma_uniform_terms(t, {params[1] / 2, 0.5});
  } else if (dist_id == 19) {
    // Inverse gamma with shape nu / 2 and scale 1 / 2
    return primarycensored_invgamma_uniform_terms(
      t, {params[1] / 2, 0.5}
    );
  } else if (dist_id == 22) {
    // Inverse gamma with shape nu / 2 and scale nu * s^2 / 2
    return primarycensored_invgamma_uniform_terms(
      t, {params[1] / 2, params[1] * square(params[2]) / 2}
    );
  } else if (dist_id == 21) {
    return primarycensored_pareto_uniform_terms(t, params);
  } else if (dist_id == 9) {
    return primarycensored_beta_uniform_terms(t, params);
  } else if (dist_id == 29) {
    return primarycensored_loglogistic_uniform_terms(t, params);
  }
  reject("Invalid distribution identifier: ", dist_id);
}

/**
  * Compute the primary event censored log CDF analytically for Gamma delay with Uniform primary
  * @ingroup primary_event_analytical_distributions
  *
  * @param d Delay time
  * @param q Lower bound of integration (max(d - pwindow, 0))
  * @param params Array of Gamma distribution parameters [shape, rate]
  * @param pwindow Primary event window
  *
  * @return Log of the primary event censored CDF for Gamma delay with Uniform
  * primary
  */
real primarycensored_gamma_uniform_lcdf(data real d, real q,
                                        array[] real params,
                                        data real pwindow) {
  return primarycensored_uniform_lcdf_from_terms(
    primarycensored_gamma_uniform_terms(d, params),
    primarycensored_gamma_uniform_terms(q, params), pwindow
  );
}

/**
  * Compute the primary event censored log CDF analytically for Lognormal delay with Uniform primary
  * @ingroup primary_event_analytical_distributions
  *
  * @param d Delay time
  * @param q Lower bound of integration (max(d - pwindow, 0))
  * @param params Array of Lognormal distribution parameters [mu, sigma]
  * @param pwindow Primary event window
  *
  * @return Log of the primary event censored CDF for Lognormal delay with
  * Uniform primary
  */
real primarycensored_lognormal_uniform_lcdf(data real d, real q,
                                            array[] real params,
                                            data real pwindow) {
  return primarycensored_uniform_lcdf_from_terms(
    primarycensored_lognormal_uniform_terms(d, params),
    primarycensored_lognormal_uniform_terms(q, params), pwindow
  );
}

/**
  * Compute the primary event censored log CDF analytically for Weibull delay with Uniform primary
  * @ingroup primary_event_analytical_distributions
  *
  * @param d Delay time
  * @param q Lower bound of integration (max(d - pwindow, 0))
  * @param params Array of Weibull distribution parameters [shape, scale]
  * @param pwindow Primary event window
  *
  * @return Log of the primary event censored CDF for Weibull delay with
  * Uniform primary
  */
real primarycensored_weibull_uniform_lcdf(data real d, real q,
                                          array[] real params,
                                          data real pwindow) {
  return primarycensored_uniform_lcdf_from_terms(
    primarycensored_weibull_uniform_terms(d, params),
    primarycensored_weibull_uniform_terms(q, params), pwindow
  );
}

/**
  * Compute the primary event censored log CDF analytically for generalised gamma delay with Uniform primary
  * @ingroup primary_event_analytical_distributions
  *
  * @param d Delay time
  * @param q Lower bound of integration (max(d - pwindow, 0))
  * @param params Array of generalised gamma distribution parameters
  * [shape, scale, k]
  * @param pwindow Primary event window
  *
  * @return Log of the primary event censored CDF for generalised gamma delay
  * with Uniform primary
  */
real primarycensored_gengamma_uniform_lcdf(data real d, real q,
                                           array[] real params,
                                           data real pwindow) {
  return primarycensored_uniform_lcdf_from_terms(
    primarycensored_gengamma_uniform_terms(d, params),
    primarycensored_gengamma_uniform_terms(q, params), pwindow
  );
}

/**
  * Compute the primary event censored log CDF analytically for log-logistic
  * delay with Uniform primary
  * @ingroup primary_event_analytical_distributions
  *
  * @param d Delay time
  * @param q Lower bound of integration (max(d - pwindow, 0))
  * @param params Array of log-logistic distribution parameters
  * [scale, shape]
  * @param pwindow Primary event window
  *
  * @return Log of the primary event censored CDF for log-logistic delay with
  * Uniform primary, from loglogistic_numeric_lcdf() where the solution is
  * ill conditioned. The solution is primarycensored_uniform_lcdf(), which
  * has a C++ version.
  */
real primarycensored_loglogistic_uniform_lcdf(data real d, real q,
                                              array[] real params,
                                              data real pwindow) {
  real log_cdf = primarycensored_uniform_lcdf(d | 29, params, pwindow);
  if (loglogistic_window_ill_conditioned(loglogistic_log_tf(d, params),
                                         loglogistic_log_tf(q, params),
                                         d, pwindow, log_cdf)) {
    return loglogistic_numeric_lcdf(d | params, pwindow);
  }
  return fmin(log_cdf, 0);
}

/**
  * Compute the primary event censored log CDF analytically for a single delay
  * (internal version without truncation)
  * @ingroup primary_event_analytical_distributions
  */
real primarycensored_analytical_lcdf_raw(data real d, int dist_id,
                                         array[] real params,
                                         data real pwindow,
                                         int primary_id,
                                         array[] real primary_params) {
  if (check_for_exptilt(dist_id, primary_id)) {
    return primarycensored_exptilt_lcdf(
      d | dist_id, params, pwindow, primary_params[1]
    );
  }
  if (check_for_tlogis(dist_id, primary_id)) {
    return primarycensored_tlogis_lcdf(
      d | dist_id, params, pwindow, primary_params[1], primary_params[2]
    );
  }
  if (check_for_gumbel(dist_id, primary_id)) {
    if (!check_for_gumbel_params(
          dist_id, params, primary_params[1], primary_params[2])) {
      reject(
        "The truncated Gumbel solution does not apply for mu ",
        primary_params[1], " and beta ", primary_params[2],
        ". Use the numerical path, see check_for_analytical_params()."
      );
    }
    return primarycensored_gumbel_lcdf(
      d | dist_id, params, pwindow, primary_params[1], primary_params[2]
    );
  }
  // Delays on the reals are not clipped at 0
  real q = dist_has_positive_support(dist_id) ? max({d - pwindow, 0.0})
                                              : d - pwindow;

  if (dist_id == 29 && primary_id == 1) {
    return primarycensored_loglogistic_uniform_lcdf(d | q, params, pwindow);
  }
  // Far past the mean the terms cancel, but the survival function does not
  if (check_for_uniform_survival(dist_id, primary_id)
      && d > 1000 * pwindow
      && check_uniform_survival_delay(d, dist_id, params, pwindow)) {
    return log1m_exp(
      primarycensored_uniform_lccdf(d | dist_id, params, pwindow)
    );
  }
  if (primary_id == 1 && check_for_cpp_uniform(dist_id)) {
    return primarycensored_uniform_lcdf(d | dist_id, params, pwindow);
  } else if (check_for_uniform_terms(dist_id, primary_id)) {
    // The Beta CDF is exactly 1 once the window is above its support
    if (dist_id == 9 && q >= 1) return 0;
    return primarycensored_uniform_lcdf_from_terms(
      primarycensored_uniform_terms(d, dist_id, params),
      primarycensored_uniform_terms(q, dist_id, params), pwindow
    );
  } else if (dist_id == 26) {
    // params = [boundaries (K+1), pmf (K)]; length 2*K + 1.
    int K = (size(params) - 1) %/% 2;
    return discretestep_lcdf(
      d | to_vector(segment(params, 1, K + 1)),
          to_vector(segment(params, K + 2, K)),
          primary_id, primary_params, pwindow
    );
  } else if (dist_id == 27 || dist_id == 28) {
    // params = [boundaries (K+1), hazards (K)]; length 2*K + 1. The last
    // hazard must equal 1. RW (27) and RE (28) only differ in their
    // prior so they share this likelihood dispatch.
    int K = (size(params) - 1) %/% 2;
    return discretehazard_lcdf(
      d | to_vector(segment(params, 1, K + 1)),
          to_vector(segment(params, K + 2, K)),
          primary_id, primary_params, pwindow
    );
  }
  return negative_infinity();
}

/**
  * Compute the primary event censored log CDF analytically for a single delay
  * @ingroup primary_event_analytical_distributions
  *
  * @param d Delay
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param L Minimum delay (lower truncation point)
  * @param D Maximum delay (upper truncation point)
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Primary event censored log CDF, normalized over [L, D] if truncation
  * is applied
  */
real primarycensored_analytical_lcdf(data real d, int dist_id,
                                           array[] real params,
                                           data real pwindow, data real L,
                                           data real D, int primary_id,
                                           array[] real primary_params) {
  if (d <= L) return negative_infinity();
  if (d >= D) return 0;

  real result = primarycensored_analytical_lcdf_raw(
    d, dist_id, params, pwindow, primary_id, primary_params
  );

  // Apply truncation normalization. Skip when F(L) = 0 makes it a no-op
  // (positive support, L <= 0), as in primarycensored_cdf().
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
  * Compute the primary event censored CDF analytically for a single delay
  * @ingroup primary_event_analytical_distributions
  *
  * @param d Delay
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param L Minimum delay (lower truncation point)
  * @param D Maximum delay (upper truncation point)
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Primary event censored CDF, normalized over [L, D] if truncation
  * is applied
  */
real primarycensored_analytical_cdf(data real d, int dist_id,
                                          array[] real params,
                                          data real pwindow, data real L,
                                          data real D, int primary_id,
                                          array[] real primary_params) {
  return exp(primarycensored_analytical_lcdf(d | dist_id, params, pwindow, L, D, primary_id, primary_params));
}

/**
  * Check if the analytical solution can be vectorised over integer delays
  * @ingroup analytical_solution_helpers
  *
  * The analytical CDF at d combines terms at d and at q = max(d - pwindow, 0)
  * (d - pwindow for delays on the reals). With an integer pwindow q is an
  * integer delay too, so primarycensored_analytical_lcdf_vectorized() can
  * compute the terms once per delay and share them. This needs the
  * analytical solutions built from primarycensored_uniform_terms(), see
  * check_for_uniform_terms(), or the exponentially tilted or truncated Gumbel
  * solutions, see check_for_exptilt() and check_for_gumbel(). The
  * non-parametric delays in check_for_analytical() have no such terms.
  *
  * @param dist_id Distribution identifier for the delay distribution
  * @param primary_id Distribution identifier for the primary distribution
  * @param pwindow Primary event window
  *
  * @return 1 if the vectorised analytical solution applies, 0 otherwise
  */
int check_for_analytical_vectorized(int dist_id, int primary_id,
                                    data real pwindow) {
  return (check_for_uniform_terms(dist_id, primary_id)
          || check_for_exptilt(dist_id, primary_id)
          || check_for_gumbel(dist_id, primary_id)) &&
    pwindow >= 1 && floor(pwindow) == pwindow;
}

/**
  * Compute the primary event censored log CDF analytically at integer delays
  * @ingroup primary_event_analytical_distributions
  *
  * Exponentially tilted primaries go through
  * primarycensored_exptilt_lcdf_vectorized(). With a uniform primary,
  * delays where check_for_cpp_uniform() is 1 go through
  * primarycensored_uniform_lcdf_vectorized(), which has a C++ version.
  * The log-logistic goes through
  * primarycensored_loglogistic_uniform_lcdf_vectorized(), which also calls
  * it. Other delays use primarycensored_uniform_terms_lcdf_vectorized().
  * Truncated Gumbel primaries go through
  * primarycensored_gumbel_lcdf_vectorized().
  * Only for cases where check_for_analytical_vectorized() and
  * check_for_analytical_params() are 1.
  *
  * @param start First delay to compute
  * @param n Last delay to compute, and the length of the result
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window, a positive integer
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Vector whose element d is the log CDF at d, for d in start:n.
  * Elements before start are not computed.
  */
vector primarycensored_analytical_lcdf_vectorized(
  data int start, data int n, data int dist_id, array[] real params,
  data real pwindow, data int primary_id, array[] real primary_params
) {
  if (check_for_exptilt(dist_id, primary_id)) {
    return primarycensored_exptilt_lcdf_vectorized(
      start, n, dist_id, params, to_int(pwindow), primary_params[1]
    );
  }
  if (check_for_gumbel(dist_id, primary_id)) {
    return primarycensored_gumbel_lcdf_vectorized(
      start, n, dist_id, params, pwindow, primary_params[1],
      primary_params[2]
    );
  }
  if (dist_id == 29) {
    return primarycensored_loglogistic_uniform_lcdf_vectorized(
      start, n, params, pwindow
    );
  }
  if (check_for_cpp_uniform(dist_id)) {
    return primarycensored_uniform_lcdf_vectorized(
      start, n, dist_id, params, pwindow
    );
  }
  return primarycensored_uniform_terms_lcdf_vectorized(
    start, n, dist_id, params, pwindow
  );
}

/**
  * Compute the uniform primary censored log CDF at integer delays from terms
  * @ingroup primary_event_analytical_distributions
  *
  * The log CDF at d combines the terms at d and at q (see
  * primarycensored_uniform_lcdf_from_terms()). Both are integer delays, so
  * the terms are computed once per delay and used for both, halving the CDF
  * evaluations. The values are the same as from
  * primarycensored_analytical_lcdf() at each delay without truncation.
  * Only for cases where check_for_analytical_vectorized() and
  * check_uniform_terms_params() are 1.
  *
  * @param start First delay to compute
  * @param n Last delay to compute, and the length of the result
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window, a positive integer
  *
  * @return Vector whose element d is the log CDF at d, for d in start:n.
  * Elements before start are not computed.
  */
vector primarycensored_uniform_terms_lcdf_vectorized(data int start,
                                                     data int n,
                                                     data int dist_id,
                                                     array[] real params,
                                                     data real pwindow) {
  int pw = to_int(pwindow);
  vector[n] log_cdfs;
  int first = dist_has_positive_support(dist_id) ? max(start - pw, 0)
                                                 : start - pw;
  // terms[t - first + 1] holds the terms at delay t
  array[n - first + 1] vector[2] terms;
  for (t in first:n) {
    terms[t - first + 1] = primarycensored_uniform_terms(t, dist_id, params);
  }
  for (d in start:n) {
    int q = dist_has_positive_support(dist_id) ? max(d - pw, 0) : d - pw;
    log_cdfs[d] = (dist_id == 9 && q >= 1) ? 0
      : primarycensored_uniform_lcdf_from_terms(
          terms[d - first + 1], terms[q - first + 1], pwindow
        );
  }
  return log_cdfs;
}

/**
  * Compute the log-logistic uniform primary censored log CDF at integer
  * delays
  * @ingroup primary_event_analytical_distributions
  *
  * The solution is primarycensored_uniform_lcdf_vectorized(), which has a
  * C++ version. Where it is ill conditioned (see
  * loglogistic_window_ill_conditioned()) the numerical CDF is used, as
  * primarycensored_loglogistic_uniform_lcdf() does. Only for cases where
  * check_for_analytical_vectorized() and check_uniform_terms_params() are 1.
  *
  * @param start First delay to compute
  * @param n Last delay to compute, and the length of the result
  * @param params Array of log-logistic distribution parameters
  * [scale, shape]
  * @param pwindow Primary event window, a positive integer
  *
  * @return Vector whose element d is the log CDF at d, for d in start:n.
  * Elements before start are not computed.
  */
vector primarycensored_loglogistic_uniform_lcdf_vectorized(
  data int start, data int n, array[] real params, data real pwindow
) {
  int pw = to_int(pwindow);
  vector[n] log_cdfs = primarycensored_uniform_lcdf_vectorized(
    start, n, 29, params, pwindow
  );
  int first = max(start - pw, 0);
  // log_t_cdf[t - first + 1] holds log(t F(t)) at delay t
  vector[n - first + 1] log_t_cdf;
  for (t in first:n) {
    log_t_cdf[t - first + 1] = loglogistic_log_tf(t, params);
  }
  // The numerical CDF can be out of order by its tolerance, which would make
  // the PMF NaN
  int previous_numerical = 0;
  for (d in start:n) {
    int numerical = loglogistic_window_ill_conditioned(
      log_t_cdf[d - first + 1], log_t_cdf[max(d - pw, 0) - first + 1], d,
      pwindow, log_cdfs[d]
    );
    if (numerical) {
      log_cdfs[d] = loglogistic_numeric_lcdf(d | params, pwindow);
    }
    log_cdfs[d] = fmin(log_cdfs[d], 0);
    if (d > start && (numerical || previous_numerical)) {
      log_cdfs[d] = fmax(log_cdfs[d], log_cdfs[d - 1]);
    }
    previous_numerical = numerical;
  }
  return log_cdfs;
}

/**
  * Compute the uniform primary censored log CDF at a delay
  * @ingroup primary_event_analytical_distributions
  *
  * For delays where check_for_cpp_uniform() is 1. Has a C++ version,
  * see `pcd_stan_header()` in R. For the log-logistic this is the
  * analytical solution only, without the switch to the numerical CDF of
  * primarycensored_loglogistic_uniform_lcdf().
  *
  * @param d Delay
  * @param dist_id Distribution identifier, see check_for_cpp_uniform()
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  *
  * @return Log of the primary event censored CDF at d, without truncation
  */
real primarycensored_uniform_lcdf(data real d, data int dist_id,
                                  array[] real params, data real pwindow) {
  // Delays on the reals are not clipped at 0
  real q = dist_has_positive_support(dist_id) ? max({d - pwindow, 0.0})
                                              : d - pwindow;
  return primarycensored_uniform_lcdf_from_terms(
    primarycensored_uniform_terms(d, dist_id, params),
    primarycensored_uniform_terms(q, dist_id, params), pwindow
  );
}

/**
  * Compute the uniform primary censored log CDF at integer delays
  * @ingroup primary_event_analytical_distributions
  *
  * For delays where check_for_cpp_uniform() is 1. Has a C++ version,
  * see `pcd_stan_header()` in R. The Stan body calls
  * primarycensored_uniform_terms_lcdf_vectorized(). For the log-logistic
  * this is the analytical solution only, see
  * primarycensored_loglogistic_uniform_lcdf_vectorized().
  *
  * @param start First delay to compute, at least 1
  * @param n Last delay to compute, and the length of the result
  * @param dist_id Distribution identifier, see check_for_cpp_uniform()
  * @param params Array of distribution parameters
  * @param pwindow Primary event window, a positive integer
  *
  * @return Vector whose element d is the log CDF at d, for d in start:n.
  * Elements before start are not computed.
  */
vector primarycensored_uniform_lcdf_vectorized(data int start, data int n,
                                               data int dist_id,
                                               array[] real params,
                                               data real pwindow) {
  return primarycensored_uniform_terms_lcdf_vectorized(
    start, n, dist_id, params, pwindow
  );
}

/**
  * Check if the uniform primary solution has a survival form
  * @ingroup analytical_solution_helpers
  *
  * @param dist_id Distribution identifier for the delay distribution
  * @param primary_id Distribution identifier for the primary distribution
  *
  * @return 1 for lognormal (1), gamma (2), Weibull (3), exponential (4) and
  * generalised gamma (5) delays with a uniform primary (1), 0 otherwise
  */
int check_for_uniform_survival(int dist_id, int primary_id) {
  return primary_id == 1 && dist_id >= 1 && dist_id <= 5;
}

/**
  * Compute the log of the integrated delay survival function
  * @ingroup analytical_solution_helpers
  *
  * K(t) = int_t^inf S_T(x) dx = E tilde S_T(t) - t S_T(t), the upper tail
  * counterpart of the uniform primary terms. It is the delay mean E at
  * t <= 0. For a gamma delay with y = rate * t,
  * rate K(t) = y^k e^{-y} / Gamma(k) + (k - y) Q(k, y), and for a Weibull
  * delay K(t) = scale Gamma(1 + 1/k) Q(1/k, (t / scale)^k), with Q the
  * regularised upper incomplete gamma function. An exponential delay has
  * K(t) = e^{-rate t} / rate, and a generalised gamma delay with
  * x = (t / scale)^shape has
  * K(t) = scale Gamma(k + 1/shape) / Gamma(k) Q(k + 1/shape, x) - t Q(k, x).
  * Only for delays where check_for_uniform_survival() is 1.
  *
  * @param t Time
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  *
  * @return log K(t)
  */
real primarycensored_uniform_log_survival_integral(real t, data int dist_id,
                                                   array[] real params) {
  if (dist_id == 1) {
    real mu = params[1];
    real sigma = params[2];
    real log_E = mu + 0.5 * square(sigma);
    if (t <= 0) return log_E;
    // S_T(t) = Phi(-z). Both terms are kept until log S_T(t) is below -5e5,
    // as dropping one alone leaves the other uncancelled.
    real z = (log(t) - mu) / sigma;
    if (z > 1000) return negative_infinity();
    real log_t_S = log(t) + primarycensored_log_std_normal_cdf(-z);
    real log_E_tS = log_E + primarycensored_log_std_normal_cdf(sigma - z);
    return primarycensored_log_cdf_diff(log_E_tS, log_t_S);
  }
  if (dist_id == 2) {
    real shape = params[1];
    real log_rate = gamma_log_rate(params[2]);
    if (t <= 0) return log(shape) - log_rate;
    real y = params[2] * t;
    real log_q = gamma_lcdf_lccdf_logx(log(y), shape)[2];
    real log_lead = gamma_lead_logx(log(y), shape) + log(shape);
    if (y < shape) {
      return log_sum_exp(log_lead, log(shape - y) + log_q) - log_rate;
    }
    if (y == shape) return log_lead - log_rate;
    return primarycensored_log_cdf_diff(log_lead, log(y - shape) + log_q)
      - log_rate;
  }
  if (dist_id == 3) {
    real shape = params[1];
    real scale = params[2];
    real a = inv(shape);
    real log_E = log(scale) + lgamma(1 + a);
    if (t <= 0) return log_E;
    real log_x = shape * (log(t) - log(scale));
    // Q(a, x) is below 1e-300 well before x overflows
    if (log_x > 700) return negative_infinity();
    return log_E + gamma_lcdf_lccdf_logx(log_x, a)[2];
  }
  if (dist_id == 4) {
    return -params[1] * fmax(t, 0) - log(params[1]);
  }
  if (dist_id == 5) {
    real shape = params[1];
    real scale = params[2];
    real k = params[3];
    real k_shift = k + inv(shape);
    real log_E = log(scale) + lgamma_increment(k, inv(shape));
    if (t <= 0) return log_E;
    real log_x = shape * (log(t) - log(scale));
    if (log_x > 700) return negative_infinity();
    return primarycensored_log_cdf_diff(
      log_E + gamma_lcdf_lccdf_logx(log_x, k_shift)[2],
      log(t) + gamma_lcdf_lccdf_logx(log_x, k)[2]
    );
  }
  reject("Invalid distribution identifier: ", dist_id);
}

/**
  * Check if the uniform primary survival form applies at a delay
  * @ingroup analytical_solution_helpers
  *
  * The window must start past the delay mean. Before it the integrated
  * survival function is close to the mean and its difference cancels.
  * Only for delays where check_for_uniform_survival() is 1.
  *
  * @param d Delay
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  *
  * @return 1 if pwindow is positive and d - pwindow is above the delay mean,
  * 0 otherwise
  */
int check_uniform_survival_delay(data real d, data int dist_id,
                                 array[] real params, data real pwindow) {
  return pwindow > 0 && d - pwindow > exp(
    primarycensored_uniform_log_survival_integral(0, dist_id, params)
  );
}

/**
  * Compute the uniform primary censored log survival function at a delay
  * @ingroup primary_event_analytical_distributions
  *
  * The survival function is (K(d - pwindow) - K(d)) / pwindow, see
  * primarycensored_uniform_log_survival_integral(). Far in the upper tail
  * it keeps its relative precision where one minus the log CDF does not.
  * Only for delays where check_for_uniform_survival() is 1, and where
  * check_uniform_survival_delay() is 1 at d.
  *
  * @param d Delay
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  *
  * @return Log of the primary event censored survival function at d,
  * without truncation
  */
real primarycensored_uniform_lccdf(data real d, data int dist_id,
                                   array[] real params, data real pwindow) {
  return primarycensored_log_cdf_diff(
    primarycensored_uniform_log_survival_integral(
      d - pwindow, dist_id, params
    ),
    primarycensored_uniform_log_survival_integral(d, dist_id, params)
  ) - log(pwindow);
}

/**
  * Compute the uniform primary censored log survival function at integer
  * delays
  * @ingroup primary_event_analytical_distributions
  *
  * As primarycensored_uniform_lccdf() at each delay. With an integer
  * pwindow the integrated survival function is computed once per delay.
  *
  * @param start First delay to compute, where
  * check_uniform_survival_delay() is 1
  * @param n Last delay to compute, and the length of the result
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  *
  * @return Vector whose element d is the log survival function at d, for d
  * in start:n. Elements before start are not computed.
  */
vector primarycensored_uniform_lccdf_vectorized(data int start, data int n,
                                                data int dist_id,
                                                array[] real params,
                                                data real pwindow) {
  vector[n] log_ccdfs;
  if (floor(pwindow) != pwindow) {
    for (d in start:n) {
      log_ccdfs[d] = primarycensored_uniform_lccdf(
        d | dist_id, params, pwindow
      );
    }
    return log_ccdfs;
  }
  int pw = to_int(pwindow);
  int first = start - pw;
  // log_k[t - first + 1] holds log K(t) at delay t
  vector[n - first + 1] log_k;
  for (t in first:n) {
    log_k[t - first + 1] = primarycensored_uniform_log_survival_integral(
      t, dist_id, params
    );
  }
  for (d in start:n) {
    log_ccdfs[d] = primarycensored_log_cdf_diff(
      log_k[d - pw - first + 1], log_k[d - first + 1]
    ) - log(pwindow);
  }
  return log_ccdfs;
}

/**
  * Check if there is a log survival function that keeps the upper tail
  * @ingroup analytical_solution_helpers
  *
  * @param dist_id Distribution identifier for the delay distribution
  * @param primary_id Distribution identifier for the primary distribution
  *
  * @return 1 where check_for_uniform_survival() or check_for_exptilt() is 1,
  * 0 otherwise
  */
int check_for_survival(int dist_id, int primary_id) {
  return check_for_uniform_survival(dist_id, primary_id)
         || check_for_exptilt(dist_id, primary_id);
}

/**
  * Check if the log survival function applies at a delay
  * @ingroup analytical_solution_helpers
  *
  * With an exponentially tilted primary the window must start past the lower
  * bound of the delay, where the survival function can be singular. With a uniform primary see check_uniform_survival_delay().
  * Only where check_for_survival() is 1.
  *
  * @param d Delay
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param primary_id Primary distribution identifier
  *
  * @return 1 if primarycensored_analytical_lccdf() can be used, 0 otherwise
  */
int check_survival_delay(data real d, data int dist_id, array[] real params,
                         data real pwindow, data int primary_id) {
  if (primary_id == 1) {
    return check_uniform_survival_delay(d, dist_id, params, pwindow);
  }
  return pwindow > 0
         && (d > pwindow || !dist_has_positive_support(dist_id));
}

/**
  * Compute the primary event censored log survival function at a delay
  * @ingroup primary_event_analytical_distributions
  *
  * Keeps its relative precision far in the upper tail, unlike one minus the
  * CDF. Only where check_for_survival() and check_survival_delay() are 1.
  *
  * @param d Delay
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Log of the primary event censored survival function at d, without
  * truncation
  */
real primarycensored_analytical_lccdf(data real d, data int dist_id,
                                      array[] real params,
                                      data real pwindow, data int primary_id,
                                      array[] real primary_params) {
  if (primary_id == 1) {
    return primarycensored_uniform_lccdf(d | dist_id, params, pwindow);
  }
  return primarycensored_exptilt_lccdf(
    d | dist_id, params, pwindow, primary_params[1]
  );
}

/**
  * Compute the primary event censored log survival function at integer delays
  * @ingroup primary_event_analytical_distributions
  *
  * As primarycensored_analytical_lccdf() at each delay.
  *
  * @param start First delay to compute, where check_survival_delay() is 1
  * @param n Last delay to compute, and the length of the result
  * @param dist_id Distribution identifier
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Vector whose element d is the log survival function at d, for d
  * in start:n. Elements before start are not computed.
  */
vector primarycensored_analytical_lccdf_vectorized(
  data int start, data int n, data int dist_id, array[] real params,
  data real pwindow, data int primary_id, array[] real primary_params
) {
  if (primary_id == 1) {
    return primarycensored_uniform_lccdf_vectorized(
      start, n, dist_id, params, pwindow
    );
  }
  vector[n] log_ccdfs;
  for (d in start:n) {
    log_ccdfs[d] = primarycensored_exptilt_lccdf(
      d | dist_id, params, pwindow, primary_params[1]
    );
  }
  return log_ccdfs;
}

/**
  * Upper tail log masses for the vectorised log PMF.
  *
  * The CDF is not needed there, so primarycensored_sone_lpmf_vectorized()
  * stops computing it at primarycensored_tail_start(). The mass of a day is
  * the integral of the delay density times the chance that the primary event
  * puts the delay in that day. Every term is positive, so nothing cancels.
  */

/**
  * Upper bound on the log survival function of a delay
  * @ingroup analytical_solution_helpers
  *
  * Exact for the Weibull (3), exponential (4), lognormal (1), normal (18) and
  * log-logistic (29). The gamma (2) and generalised gamma (5) use
  * x f(x) / (x - max(a - 1, 0)), with f the density of a unit rate gamma of
  * shape a. It is close to exact in the upper tail, and far cheaper than the
  * incomplete gamma function.
  *
  * @param t Time, positive for a delay with positive support
  * @param dist_id Distribution identifier, see check_for_survival()
  * @param params Array of distribution parameters
  *
  * @return Log of a value that is at least the survival function at t, or
  * -inf where the time over the scale to the power of the shape overflows
  */
real primarycensored_log_survival_bound(data real t, data int dist_id,
                                        array[] real params) {
  if (dist_id == 1) return std_normal_lcdf((params[1] - log(t)) / params[2] |);
  if (dist_id == 18) return std_normal_lcdf((params[1] - t) / params[2] |);
  if (dist_id == 4) return -params[1] * t;
  if (dist_id == 29) {
    return -log1p_exp(params[2] * (log(t) - log(params[1])));
  }
  real log_x = dist_id == 2 ? log(params[2]) + log(t)
                            : params[1] * (log(t) - log(params[2]));
  // An x that overflows would give a NaN gradient
  if (log_x > 700) return negative_infinity();
  real x = exp(log_x);
  if (dist_id == 3) return -x;
  real a = dist_id == 2 ? params[1] : params[3];
  if (x <= a) return 0;
  return (a - 1) * log_x - x - lgamma(a) - log1m(fmax(a - 1, 0) / x);
}

/**
  * First delay from which the vectorised log PMF does not need the CDF
  * @ingroup analytical_solution_helpers
  *
  * The survival function at d is at most that of the delay at d - pw. Once
  * the latter is below 1e-4, d is in the upper tail, see
  * primarycensored_in_upper_tail(). Found by bisection.
  *
  * @param start First delay to consider
  * @param n Last delay to consider
  * @param dist_id Distribution identifier, see check_for_survival()
  * @param params Array of distribution parameters
  * @param pw Primary event window, a positive integer
  * @param primary_id Primary distribution identifier
  *
  * @return The delay in start:n, or n if there is none
  */
int primarycensored_tail_start(data int start, data int n, data int dist_id,
                               array[] real params, data int pw,
                               data int primary_id) {
  int low = dist_has_positive_support(dist_id) ? max(start, pw + 1) : start;
  int high = n;
  // Not in the tail at n, or NaN from invalid parameters
  if (low >= n
      || !(primarycensored_log_survival_bound(n - pw, dist_id, params)
           < log(1e-4))) {
    return n;
  }
  while (low < high) {
    int mid = (low + high) %/% 2;
    if (primarycensored_log_survival_bound(mid - pw, dist_id, params)
        < log(1e-4)) {
      high = mid;
    } else {
      low = mid + 1;
    }
  }
  return check_survival_delay(high, dist_id, params, pw, primary_id)
         ? high : n;
}

/**
  * Points or weights of the Gauss-Legendre rule on [0, 1]
  * @ingroup analytical_solution_helpers
  *
  * @param m Number of points, 6 or 12
  * @param weights 1 for the weights, 0 for the points
  *
  * @return Vector of length m
  */
vector primarycensored_tail_rule(data int m, data int weights) {
  if (m == 6) {
    if (weights) {
      return [
        0.085662246189585178, 0.1803807865240693, 0.23395696728634552,
        0.23395696728634552, 0.1803807865240693, 0.085662246189585178
      ]';
    }
    return [
      0.033765242898423989, 0.16939530676686773, 0.38069040695840156,
      0.61930959304159849, 0.83060469323313224, 0.96623475710157603
    ]';
  }
  if (weights) {
    return [
      0.023587668193255914, 0.053469662997659213, 0.080039164271673111,
      0.10158371336153296, 0.1167462682691774, 0.12457352290670139,
      0.12457352290670139, 0.1167462682691774, 0.10158371336153296,
      0.080039164271673111, 0.053469662997659213, 0.023587668193255914
    ]';
  }
  return [
    0.0092196828766403748, 0.047941371814762573, 0.11504866290284765,
    0.20634102285669129, 0.31608425050090988, 0.43738329574426554,
    0.56261670425573451, 0.68391574949909006, 0.79365897714330869,
    0.88495133709715235, 0.95205862818523745, 0.99078031712335968
  ]';
}

/**
  * Functions of time that the log density of a delay is linear in
  * @ingroup analytical_solution_helpers
  *
  * They are data, so the log density at every point is one matrix product.
  *
  * @param first First day
  * @param n_days Number of days
  * @param m Number of points in a day, 6 or 12
  * @param dist_id Distribution identifier, see check_for_survival()
  *
  * @return Matrix with a row for each point, day by day, and columns 1,
  * log(t) and, for the gamma (2), t or, for the lognormal (1), log(t)^2.
  * For the normal (18) the columns are 1, t and t^2.
  */
matrix primarycensored_tail_basis(data int first, data int n_days,
                                  data int m, data int dist_id) {
  vector[m] nodes = primarycensored_tail_rule(m, 0);
  vector[m * n_days] t;
  for (i in 1:n_days) t[((i - 1) * m + 1):(i * m)] = first + i - 1 + nodes;
  matrix[m * n_days, 3] basis;
  basis[, 1] = rep_vector(1, m * n_days);
  basis[, 2] = dist_id == 18 ? t : log(t);
  basis[, 3] = dist_id == 2 ? t : square(basis[, 2]);
  return basis;
}

/**
  * Log density of a delay at several points
  * @ingroup analytical_solution_helpers
  *
  * @param basis Output of primarycensored_tail_basis()
  * @param dist_id Distribution identifier, see check_for_survival(), other
  * than the exponential (4)
  * @param params Array of distribution parameters
  *
  * @return Log density at each point
  */
vector primarycensored_tail_log_density(data matrix basis, data int dist_id,
                                        array[] real params) {
  if (dist_id == 1 || dist_id == 18) {
    // Lognormal and normal, the first with a factor of 1 / t
    real precision = inv_square(params[2]);
    return basis * [
      -0.5 * square(params[1]) * precision - log(params[2])
      - 0.5 * log(2 * pi()),
      params[1] * precision - (dist_id == 1), -0.5 * precision
    ]';
  }
  if (dist_id == 2) {
    return basis * [
      params[1] * log(params[2]) - lgamma(params[1]), params[1] - 1,
      -params[2]
    ]';
  }
  // Log-logistic (29), Weibull (3), and generalised gamma (5) with a gamma
  // of shape k
  real shape = params[dist_id == 29 ? 2 : 1];
  real log_scale = log(params[dist_id == 29 ? 1 : 2]);
  real k = dist_id == 5 ? params[3] : 1;
  vector[rows(basis)] log_x = basis[, 1:2] * [-shape * log_scale, shape]';
  vector[rows(basis)] log_f = basis[, 1:2] * [
    log(shape) - k * shape * log_scale - (dist_id == 5 ? lgamma(k) : 0),
    k * shape - 1
  ]';
  if (dist_id == 29) return log_f - 2 * log1p_exp(log_x);
  return log_f - exp(log_x);
}

/**
  * Chance that the primary event puts a delay in the day it is counted in
  * @ingroup analytical_solution_helpers
  *
  * With G the CDF of the primary event over its window, the mass of
  * [d, d + 1) is the integral of f(t) (G(d + 1 - t) - G(d - t)) over the
  * delay t. For t = d - i + s with s in [0, 1) the second factor depends on
  * i and s alone.
  *
  * @param m Number of points in a day, 6 or 12
  * @param pw Primary event window, a positive integer
  *
  * @return Matrix with the factor for i, times the quadrature weight, in row
  * i + 1 and each s in a column
  */
matrix primarycensored_tail_uniform_weights(data int m, data int pw) {
  matrix[pw + 1, m] factor = rep_matrix(inv(pw), pw + 1, m);
  factor[1] = (1 - primarycensored_tail_rule(m, 0))' / pw;
  factor[pw + 1] = primarycensored_tail_rule(m, 0)' / pw;
  return diag_post_multiply(factor, primarycensored_tail_rule(m, 1));
}

/**
  * As primarycensored_tail_uniform_weights() for an exponentially tilted
  * primary
  * @ingroup analytical_solution_helpers
  *
  * @param m Number of points in a day, 6 or 12
  * @param pw Primary event window, a positive integer
  * @param rho Tilt, not 0
  *
  * @return Matrix as from primarycensored_tail_uniform_weights()
  */
matrix primarycensored_tail_tilted_weights(data int m, data int pw,
                                           real rho) {
  matrix[pw + 1, m] factor;
  real total = expm1(rho * pw);
  factor[1] = expm1(rho * (1 - primarycensored_tail_rule(m, 0)))' / total;
  for (i in 2:pw) {
    factor[i] = exp(rho * (i - 1 - primarycensored_tail_rule(m, 0)))'
                * (expm1(rho) / total);
  }
  factor[pw + 1] = expm1(-rho * primarycensored_tail_rule(m, 0))'
                   * (-exp(rho * pw) / total);
  return diag_post_multiply(factor, primarycensored_tail_rule(m, 1));
}

/**
  * Compute the primary event censored log PMF at integer delays in the upper
  * tail
  * @ingroup primary_event_analytical_distributions
  *
  * Uses 6 points a day, or 12 where the log density is steeper, shared by the
  * pw + 1 masses each day adds to. From the first day that is too steep for
  * the rule, or where the density is close to underflow, masses are
  * differences of primarycensored_analytical_lccdf_vectorized(), as they are
  * for a growth rate too close to 0 to divide by, and where a term of the
  * density or the growth over the window overflows. So are those of a
  * lognormal delay with a uniform primary, where the survival function is as
  * cheap. The masses of an exponential delay fall by the same factor each
  * day.
  *
  * @param start First delay to compute, where check_survival_delay() is 1
  * @param n Last delay to compute, and the length of the result
  * @param dist_id Distribution identifier, see check_for_survival()
  * @param params Array of distribution parameters
  * @param pwindow Primary event window
  * @param primary_id Primary distribution identifier
  * @param primary_params Primary distribution parameters
  *
  * @return Vector whose element d is the log mass of [d, d + 1) without
  * truncation, for d in start:n. Elements before start are not computed.
  */
vector primarycensored_tail_lpmf_vectorized(
  data int start, data int n, data int dist_id, array[] real params,
  data real pwindow, data int primary_id, array[] real primary_params
) {
  vector[n] log_pmfs;
  if (dist_id == 4) {
    // The mean of exp(rate p) over the primary, times the delay mass at d
    real rate = params[1];
    real rho = primary_id == 1 ? 0 : primary_params[1];
    real log_first = 0.5 * rate * pwindow + log1m_exp(-rate)
      + primarycensored_log_mean_tilt((rate + rho) * pwindow)
      - primarycensored_log_mean_tilt(rho * pwindow);
    for (d in start:n) log_pmfs[d] = log_first - rate * d;
    return log_pmfs;
  }
  // Last delay whose mass comes from the density
  int last = start - 1;
  real tilt = primary_id == 1 ? 0 : abs(primary_params[1]);
  if (floor(pwindow) == pwindow
      && (primary_id == 1 ? dist_id != 1
          : tilt * pwindow > 1e-8 && tilt * pwindow < 700)
      && !is_inf(primarycensored_log_survival_bound(n + 1, dist_id, params))) {
    int pw = to_int(pwindow);
    int first = start - pw;
    int n_days = n - first + 1;
    // How much the log survival function falls over the first and last day
    real fall = fmax(
      primarycensored_log_survival_bound(first, dist_id, params)
      - primarycensored_log_survival_bound(first + 1, dist_id, params),
      primarycensored_log_survival_bound(n - 1, dist_id, params)
      - primarycensored_log_survival_bound(n, dist_id, params)
    );
    int m = fall + tilt < 2 ? 6 : 12;
    // Largest change of the log integrand in a day for a relative error
    // below about 1e-9
    real max_change = m == 6 ? 3 : 15;
    matrix[m, n_days] log_f = to_matrix(
      primarycensored_tail_log_density(
        primarycensored_tail_basis(first, n_days, m, dist_id), dist_id, params
      ), m, n_days
    );
    int n_ok = 0;
    while (n_ok < n_days) {
      real smallest = min(col(log_f, n_ok + 1));
      if (!(max(col(log_f, n_ok + 1)) - smallest + tilt < max_change
            && smallest > -650)) {
        break;
      }
      n_ok += 1;
    }
    last = max(last, first + n_ok - 1);
    if (last >= start) {
      matrix[m, n_ok] f = exp(log_f[, 1:n_ok]);
      // area[i + 1, j] is what day j adds to the mass of i days later
      matrix[pw + 1, n_ok] area;
      if (primary_id == 1) {
        area = primarycensored_tail_uniform_weights(m, pw) * f;
      } else {
        area = primarycensored_tail_tilted_weights(m, pw, primary_params[1])
               * f;
      }
      vector[last - start + 1] mass = area[1, (pw + 1):n_ok]';
      for (i in 1:pw) {
        mass += area[i + 1, (pw + 1 - i):(n_ok - i)]';
      }
      log_pmfs[start:last] = log(mass);
    }
  }
  if (last < n) {
    vector[n + 1] log_ccdfs = primarycensored_analytical_lccdf_vectorized(
      last + 1, n + 1, dist_id, params, pwindow, primary_id, primary_params
    );
    for (d in (last + 1):n) {
      log_pmfs[d] = primarycensored_log_cdf_diff(
        log_ccdfs[d], log_ccdfs[d + 1]
      );
    }
  }
  return log_pmfs;
}
