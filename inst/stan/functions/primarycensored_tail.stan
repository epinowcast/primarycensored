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
