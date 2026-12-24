#ifndef PRIMARYCENSORED_UNIFORM_LCDF_HPP
#define PRIMARYCENSORED_UNIFORM_LCDF_HPP

/**
 * C++ versions, with closed-form gradients, of the primarycensored Stan
 * functions primarycensored_uniform_lcdf() and
 * primarycensored_uniform_lcdf_vectorized(), for lognormal, gamma, Weibull,
 * exponential, generalised gamma, chi-square, inverse gamma, inverse
 * chi-square, scaled inverse chi-square, Pareto, normal and log-logistic
 * delays with a uniform primary.
 *
 * Their Stan bodies, in inst/stan/functions/primarycensored_analytical_cdf.stan
 * of the primarycensored package, are the reference. Values match the Stan
 * code.
 *
 * With G(t) = t F_T(t) - M(t) = E[(t - T)^+], where M is the partial
 * expectation, the censored CDF is (G(d) - G(q)) / pwindow with
 * q = max(d - pwindow, 0) (d - pwindow for the normal). Writing
 * T = T(theta, U) for a base variable U gives
 * dG/dtheta = -E[dT/dtheta 1{T < t}], so
 *   d lcdf / dtheta = (dG/dtheta(d) - dG/dtheta(q)) / (G(d) - G(q)).
 * Below, r = M / (t F_T), L_a = d log P(a, x) / da for the regularised
 * lower incomplete gamma P, and dG/dtheta is given divided by the first Stan
 * term, t F_T, which keeps it finite where t F_T underflows.
 * Lognormal (mu, sigma), z = (log t - mu) / sigma:
 *   dG/dmu = -r,  dG/dsigma = -sigma r + phi(z) / F_T.
 * Gamma (k, beta), y = beta t:
 *   dG/dbeta = r / beta,  dG/dk = L_k(y) - r (1 / k + L_{k + 1}(y)).
 * Weibull (k, lambda), x = (t / lambda)^k, a = 1 + 1 / k:
 *   dG/dlambda = -r / lambda,  dG/dk = r (L_a(x) + psi(a)) / k^2.
 * Exponential (rate), whose first Stan term is G and M = t F_T - G:
 *   dG/drate = M / (rate G).
 * Generalised gamma (shape, scale, k), x = (t / scale)^shape,
 * a = k + 1 / shape:
 *   dG/dshape = r (L_a(x) + psi(a)) / shape^2,  dG/dscale = -r / scale,
 *   dG/dk = L_k(x) - r (psi(a) - psi(k) + L_a(x)).
 * Inverse gamma (alpha, beta), x = beta / t, with N_a = d log Q(a, x) / da
 * for the regularised upper incomplete gamma Q:
 *   dG/dalpha = N_alpha - r (N_{alpha - 1} - 1 / (alpha - 1)),
 *   dG/dbeta = -r / beta.
 * The chi-square and inverse chi-square families follow by the chain rule.
 * Pareto (y_min, alpha), whose first Stan term is G, L = log(t / y_min):
 *   dG/dy_min = -(t F_T - G) / (y_min G),
 *   dG/dalpha = y_min int_0^L v exp(-(alpha - 1) v) dv / G.
 * Normal (mu, sigma), whose first Stan term is G, z = (t - mu) / sigma:
 *   dG/dmu = -Phi(z) / G,  dG/dsigma = phi(z) / G.
 * Log-logistic (lambda, k), A = (t / lambda)^k, M = t F_T r_{1/k}(A) with
 * the moment ratio series r of loglogistic_moment_ratio() in Stan:
 *   dG/dlambda = -r / lambda,
 *   dG/dk = d log(t F_T) / dk - r d log M / dk,
 * with the derivatives in k from one forward-mode pass over the series.
 * Each function is one autodiff node.
 *
 * The log-logistic solution is ill conditioned for some windows, where
 * Stan uses a numerical CDF. That switch is not done here. These functions
 * return the analytical solution only, as their Stan bodies do, and the
 * Stan functions primarycensored_loglogistic_uniform_lcdf() and
 * primarycensored_loglogistic_uniform_lcdf_vectorized() call them, check
 * each delay and use the numerical CDF where needed. The check only needs
 * log(t F_T(t)), which is cheap to recompute in Stan, so the numerical
 * path stays in Stan.
 *
 * The functions are put in stan::math. For var arguments argument-dependent
 * lookup also finds them, so they are used even if the Stan bodies are
 * compiled in alongside this header.
 *
 * dP/da uses Eigen's igamma_der_a when Eigen is 3.4 or later (the #if
 * below). Otherwise, or if PRIMARYCENSORED_STAN_DPDA is defined, it is found
 * by nested autodiff (see dP_da()).
 */

#include <stan/math.hpp>
#include <stan/math/fwd.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

#if !defined(PRIMARYCENSORED_STAN_DPDA) && \
    defined(EIGEN_VERSION_AT_LEAST) && EIGEN_VERSION_AT_LEAST(3, 4, 0)
#include <unsupported/Eigen/SpecialFunctions>
#define PRIMARYCENSORED_EIGEN_DPDA 1
#endif

namespace primarycensored {
namespace internal {

constexpr double neg_inf = -std::numeric_limits<double>::infinity();

/**
 * Largest number of delay parameters.
 */
constexpr std::size_t max_params = 3;

/**
 * Gradient with respect to the delay parameters. Unused elements are 0.
 */
using Grad = std::array<double, max_params>;

/**
 * Log CDF of a unit rate gamma from log(x), as gamma_lcdf_logx() in Stan.
 *
 * Sums the lower series below x = (a + 1) / 2 and calls gamma_lcdf()
 * elsewhere. The shape may be a var or fvar, which the gradients use.
 *
 * @param log_x Log of the argument.
 * @param a Shape, positive and finite.
 * @return log P(a, exp(log_x)).
 */
template <typename T>
inline T gamma_lcdf_logx(double log_x, const T& a) {
  const double a_val = stan::math::value_of(a);
  if (!(a_val > 0) || std::isinf(a_val)) {
    throw std::domain_error(
        "gamma_lcdf_logx: shape must be positive finite");
  }
  const double x = std::exp(log_x);
  if (!(x < 0.5 * (a_val + 1))) {
    return stan::math::gamma_lcdf(x, a, 1.0);
  }
  T term = 1;
  T total = 1;
  T n = a;
  while (term > 1e-16 * total) {
    n += 1;
    term *= x / n;
    total += term;
  }
  return a * log_x - x - stan::math::lgamma(a + 1) + stan::math::log(total);
}

/**
 * Derivative of the regularised lower incomplete gamma with respect to a.
 *
 * Uses Eigen's igamma_der_a where available. Otherwise it differentiates
 * gamma_lcdf_logx() with nested autodiff, as Stan's autodiff through the
 * Stan code does. Stan Math's grad_reg_lower_inc_gamma() is not used, as it
 * is badly wrong for large shapes (for example a = 50).
 *
 * @param a Shape.
 * @param x Argument, positive.
 * @return dP(a, x) / da.
 */
inline double dP_da(double a, double x) {
#ifdef PRIMARYCENSORED_EIGEN_DPDA
  return Eigen::internal::igamma_der_a_impl<double>::run(a, x);
#else
  stan::math::nested_rev_autodiff nested;
  stan::math::var a_v = a;
  stan::math::var log_P = gamma_lcdf_logx(std::log(x), a_v);
  log_P.grad();
  return std::exp(log_P.val()) * a_v.adj();
#endif
}

/**
 * Derivative of log P(a, x) with respect to a.
 *
 * Where gamma_lcdf_logx() sums its series this differentiates the series in
 * forward mode, which stays accurate however small P is. Elsewhere it is
 * dP_da() / P.
 *
 * @param a Shape.
 * @param log_x Log of the argument.
 * @param log_P log P(a, exp(log_x)).
 * @return d log P(a, x) / da.
 */
inline double dlogP_da(double a, double log_x, double log_P) {
  const double x = std::exp(log_x);
  if (x < 0.5 * (a + 1)) {
    return gamma_lcdf_logx(log_x, stan::math::fvar<double>(a, 1)).d_;
  }
  return dP_da(a, x) * std::exp(-log_P);
}

/**
 * Terms and gradient pieces at one delay.
 *
 * log_tF and log_M are the two Stan terms. dG is dG/dtheta divided by
 * exp(log_tF), and is not used where log_tF is -inf.
 */
struct Node {
  double log_tF = neg_inf;
  double log_M = neg_inf;
  Grad dG{};
};

/**
 * Log of the standard normal CDF, as primarycensored_log_std_normal_cdf()
 * in Stan.
 *
 * @param z Point.
 * @return log Phi(z).
 */
inline double log_std_normal_cdf(double z) {
  if (z >= 0) {
    return std::log(stan::math::Phi(z));
  }
  if (z > -37) {
    return std::log(0.5 * stan::math::erfc(-z / std::sqrt(2.0)));
  }
  const double inv_z2 = 1 / (z * z);
  // Nested as in the Stan code, so that the value matches
  double series = 1 - 13 * inv_z2;
  for (int j = 11; j >= 1; j -= 2) {
    series = 1 - j * inv_z2 * series;
  }
  return stan::math::std_normal_lpdf(z) - std::log(-z) + std::log(series);
}

/**
 * Lognormal terms at t, as primarycensored_lognormal_uniform_terms().
 *
 * The partial expectation is not small where its normal CDF underflows, as
 * exp(mu + sigma^2 / 2) is large there. Both terms are therefore kept on the
 * log scale, and dropped only together, where log F_T(t) is below -5e5.
 *
 * @param t Delay, an integer.
 * @param mu Location on the log scale, finite.
 * @param sigma Scale on the log scale, positive and finite.
 * @param grad Whether to compute dG.
 * @return The node at t.
 */
inline Node lognormal_node(double t, double mu, double sigma, bool grad) {
  Node nd;
  if (t <= 0) {
    return nd;
  }
  if (!std::isfinite(mu)) {
    throw std::domain_error("Lognormal meanlog must be finite");
  }
  if (!(sigma > 0) || std::isinf(sigma)) {
    throw std::domain_error("Lognormal sdlog must be positive finite");
  }
  const double log_t = std::log(t);
  const double s2 = sigma * sigma;
  const double z = (log_t - mu) / sigma;
  if (z < -1000) {
    return nd;
  }
  nd.log_tF = log_t + log_std_normal_cdf(z);
  nd.log_M = mu + 0.5 * s2 + log_std_normal_cdf(z - sigma);
  if (grad) {
    const double log_tphi = log_t - 0.5 * z * z - 0.5 * stan::math::LOG_TWO_PI;
    const double h = std::exp(log_tphi - nd.log_tF);  // phi(z) / F_T(t)
    const double x = sigma - z;
    if (x > 37) {
      // r = h Phi(-x) / phi(x) = h (1 - tail) / x from the asymptotic series,
      // as h - sigma r cancels at a large sigma
      const double inv_x2 = 1 / (x * x);
      double tail = 13 * inv_x2;
      for (int j = 11; j >= 1; j -= 2) {
        tail = j * inv_x2 * (1 - tail);
      }
      nd.dG[0] = -h * (1 - tail) / x;
      nd.dG[1] = h * (sigma * tail - z) / x;
    } else {
      const double r = std::exp(nd.log_M - nd.log_tF);
      nd.dG[0] = -r;
      nd.dG[1] = -sigma * r + h;
    }
  }
  return nd;
}

/**
 * Gamma terms at t, as primarycensored_gamma_uniform_terms().
 *
 * @param t Delay, an integer.
 * @param k Shape.
 * @param beta Rate, positive and finite.
 * @param grad Whether to compute dG.
 * @return The node at t.
 */
inline Node gamma_node(double t, double k, double beta, bool grad) {
  Node nd;
  if (t <= 0) {
    return nd;
  }
  if (!(beta > 0) || std::isinf(beta)) {
    throw std::domain_error("Gamma rate must be positive finite");
  }
  const double log_beta = std::log(beta);
  const double log_t = std::log(t);
  const double log_y = log_t + log_beta;
  const double log_P_k1 = gamma_lcdf_logx(log_y, k + 1);
  const double log_h = k * log_y - std::exp(log_y) - stan::math::lgamma(k + 1);
  const double log_P_k = stan::math::log_sum_exp(log_P_k1, log_h);
  nd.log_tF = log_t + log_P_k;
  nd.log_M = std::log(k) - log_beta + log_P_k1;
  if (grad) {
    // P(k, y) = P(k + 1, y) + h with dh/dk = h (log y - psi(k + 1))
    const double L_k1 = dlogP_da(k + 1, log_y, log_P_k1);
    const double L_k
        = std::exp(log_P_k1 - log_P_k) * L_k1
          + std::exp(log_h - log_P_k)
                * (log_y - stan::math::digamma(k + 1));
    const double r = std::exp(nd.log_M - nd.log_tF);
    nd.dG[0] = L_k - r * (1 / k + L_k1);
    nd.dG[1] = r / beta;
  }
  return nd;
}

/**
 * Weibull terms at t, as primarycensored_weibull_uniform_terms().
 *
 * @param t Delay, an integer.
 * @param k Shape.
 * @param lambda Scale.
 * @param grad Whether to compute dG.
 * @return The node at t.
 */
inline Node weibull_node(double t, double k, double lambda, bool grad) {
  Node nd;
  if (t <= 0) {
    return nd;
  }
  // As log_weibull_g() in Stan, so the values match exactly
  const double log_x = k * (std::log(t) - std::log(lambda));
  const double a = 1 + 1 / k;
  const double log_P_a = gamma_lcdf_logx(log_x, a);
  nd.log_tF = std::log(t) + stan::math::weibull_lcdf(t, k, lambda);
  nd.log_M = std::log(lambda) + (log_P_a + stan::math::lgamma(a));
  if (grad) {
    const double r = std::exp(nd.log_M - nd.log_tF);
    const double L_a = dlogP_da(a, log_x, log_P_a);
    nd.dG[0] = r * (L_a + stan::math::digamma(a)) / (k * k);
    nd.dG[1] = -r / lambda;
  }
  return nd;
}

/**
 * Exponential terms at t, as primarycensored_exponential_uniform_terms().
 * log_tF holds log G(t) and log_M is -inf.
 *
 * @param t Delay, an integer.
 * @param rate Rate.
 * @param grad Whether to compute dG.
 * @return The node at t.
 */
inline Node exponential_node(double t, double rate, bool grad) {
  Node nd;
  if (t <= 0) {
    return nd;
  }
  const double x = rate * t;
  double log_x_shortfall;
  if (x < 0.1) {
    // x - 1 + exp(-x) = x^2 / 2 * sum_k 2 (-x)^k / (k + 2)!
    double term = 1;
    double series = 1;
    for (int k = 1; k <= 10; ++k) {
      term *= -x / (k + 2);
      series += term;
    }
    log_x_shortfall
        = 2 * std::log(x) - stan::math::LOG_TWO + std::log(series);
  } else {
    log_x_shortfall = stan::math::log_diff_exp(std::log(x),
                                               stan::math::log1m_exp(-x));
  }
  nd.log_tF = log_x_shortfall - std::log(rate);
  if (grad) {
    // dG/drate = (t F_T - G) / rate
    const double log_tF = std::log(t) + stan::math::log1m_exp(-x);
    nd.dG[0] = std::expm1(log_tF - nd.log_tF) / rate;
  }
  return nd;
}

/**
 * Pareto terms at t, as primarycensored_pareto_uniform_terms(). The first
 * term is log G and the second is -inf.
 *
 * @param t Delay, an integer.
 * @param y_min Scale, the lower end of the support.
 * @param alpha Shape.
 * @param grad Whether to compute dG.
 * @return The node at t.
 */
inline Node pareto_node(double t, double y_min, double alpha, bool grad) {
  Node nd;
  if (t <= y_min) {
    return nd;
  }
  const double L = std::log(t) - std::log(y_min);
  const double e = alpha - 1;
  double log_G_over_y_min;
  if (L * std::max(1.0, std::abs(e)) < 0.1) {
    // sum_{n >= 2} L^n / n! * (1 + (-1)^n e^(n - 1))
    double power = L;
    double e_power = 1;
    double g = 0;
    for (int n = 2; n <= 14; ++n) {
      power *= L / n;
      e_power *= e;
      g += power * (1 + (n % 2 == 0 ? e_power : -e_power));
    }
    log_G_over_y_min = std::log(g);
  } else {
    const double u = -e * L;
    // expm1(u) / u, with a series near 0 as in Stan
    const double expm1_over_u
        = std::abs(u) < 1e-4 ? 1 + u * (0.5 + u * (1.0 / 6 + u * (1.0 / 24)))
                             : std::expm1(u) / u;
    log_G_over_y_min = std::log(std::expm1(L) - L * expm1_over_u);
  }
  nd.log_tF = std::log(y_min) + log_G_over_y_min;
  if (grad) {
    // dG/dy_min = -(t F_T - G) / y_min
    const double log_tF = std::log(t) + stan::math::log1m_exp(-alpha * L);
    nd.dG[0] = -std::expm1(log_tF - nd.log_tF) / y_min;
    // dG/dalpha = y_min int_0^L v exp(-e v) dv
    const double eL = e * L;
    double integral;
    if (std::abs(eL) < 0.1) {
      // L^2 sum_n (-e L)^n / (n! (n + 2))
      double term = 1;
      double sum = 0.5;
      for (int n = 1; n <= 15; ++n) {
        term *= -eL / n;
        sum += term / (n + 2);
      }
      integral = L * L * sum;
    } else {
      integral = (-std::expm1(-eL) - eL * std::exp(-eL)) / (e * e);
    }
    nd.dG[1] = integral * std::exp(-log_G_over_y_min);
  }
  return nd;
}

/**
 * Normal terms at t, as primarycensored_normal_uniform_terms(). The first
 * term is log G and the second is -inf.
 *
 * @param t Delay.
 * @param mu Mean.
 * @param sigma Standard deviation.
 * @param grad Whether to compute dG.
 * @return The node at t.
 */
inline Node normal_node(double t, double mu, double sigma, bool grad) {
  Node nd;
  const double z = (t - mu) / sigma;
  const double log_phi = stan::math::std_normal_lpdf(z);
  double log_g;
  if (z < -10) {
    // z * Phi(z) and phi(z) cancel, so use the asymptotic series
    const double y = 1 / (z * z);
    double term = 1;
    double series = 1;
    for (int k = 1; k <= 20; ++k) {
      term *= -(2 * k + 1) * y;
      series += term;
    }
    log_g = log_phi + std::log(y) + std::log(series);
  } else {
    log_g = std::log(std::exp(log_phi)
                     + z * 0.5 * std::erfc(-z / stan::math::SQRT_TWO));
  }
  nd.log_tF = std::log(sigma) + log_g;
  if (grad) {
    nd.dG[0] = -std::exp(stan::math::std_normal_lcdf(z) - nd.log_tF);
    nd.dG[1] = std::exp(log_phi - nd.log_tF);
  }
  return nd;
}

/**
 * Generalised gamma terms at t, as primarycensored_gengamma_uniform_terms().
 *
 * @param t Delay, an integer.
 * @param shape Shape.
 * @param scale Scale.
 * @param k Second shape.
 * @param grad Whether to compute dG.
 * @return The node at t.
 */
inline Node gengamma_node(double t, double shape, double scale, double k,
                          bool grad) {
  Node nd;
  if (t <= 0) {
    return nd;
  }
  // As gengamma_lcdf() in Stan, so the values match exactly
  const double log_x = shape * (std::log(t) - std::log(scale));
  const double a = k + 1 / shape;
  const double log_P_k = gamma_lcdf_logx(log_x, k);
  const double log_P_a = gamma_lcdf_logx(log_x, a);
  nd.log_tF = std::log(t) + log_P_k;
  nd.log_M = std::log(scale) + stan::math::lgamma(a) - stan::math::lgamma(k)
             + log_P_a;
  if (grad) {
    const double r = std::exp(nd.log_M - nd.log_tF);
    const double L_a = dlogP_da(a, log_x, log_P_a);
    const double psi_a = stan::math::digamma(a);
    nd.dG[0] = r * (L_a + psi_a) / (shape * shape);
    nd.dG[1] = -r / scale;
    nd.dG[2] = dlogP_da(k, log_x, log_P_k)
               - r * (psi_a - stan::math::digamma(k) + L_a);
  }
  return nd;
}

/**
 * Log CDF of an inverse gamma, as primarycensored_inv_gamma_lcdf() in Stan.
 *
 * The shape may be an fvar, which gives d log Q / dalpha for the
 * regularised upper incomplete gamma Q, accurate however small Q is.
 *
 * @param y Positive value at which the log CDF is evaluated.
 * @param alpha Shape.
 * @param beta Scale.
 * @return log Q(alpha, beta / y).
 */
template <typename T>
inline T inv_gamma_lcdf(double y, const T& alpha, double beta) {
  using stan::math::value_of;
  const double x = beta / y;
  const double a = value_of(alpha);
  // Both need about 9 sqrt(alpha) terms at worst, near x = alpha + 1
  double max_terms = 20 * std::sqrt(a) + 200;
  if (x > a + 1) {
    // Near an integer alpha the shape gradient converges after the value,
    // see the Stan code
    const bool near_int = std::abs(a - std::round(a)) < 1e-9;
    if (near_int) {
      max_terms += a + 50;
    }
    // Modified Lentz, with |c| and |d| floored at 1e-300
    T b = x + 1 - alpha;
    T c = 1e300;
    T d = 1 / b;
    T h = d;
    bool converged = false;
    int i = 0;
    while (!converged) {
      i += 1;
      if (i > max_terms) {
        throw std::domain_error(
            "primarycensored_inv_gamma_lcdf: continued fraction did not "
            "converge");
      }
      const T an = -i * (i - alpha);
      b += 2;
      d = an * d + b;
      d = 1 / (std::abs(value_of(d)) < 1e-300 ? T(1e-300) : d);
      c = b + an / c;
      c = std::abs(value_of(c)) < 1e-300 ? T(1e-300) : c;
      h *= d * c;
      converged = std::abs(value_of(d * c) - 1) < 1e-15
                  && (!near_int || i > a + 50);
    }
    return (alpha - 1) * std::log(x) - x - stan::math::lgamma(alpha)
           + std::log(x) + stan::math::log(h);
  }
  T term = 1;
  T series = 1;
  int n = 0;
  while (term >= 1e-17 * series) {
    n += 1;
    if (n > max_terms) {
      throw std::domain_error(
          "primarycensored_inv_gamma_lcdf: series did not converge");
    }
    term *= x / (alpha + n);
    series += term;
  }
  return stan::math::log1m_exp(alpha * std::log(x) - x
                               - stan::math::lgamma(alpha + 1)
                               + stan::math::log(series));
}

/**
 * Inverse gamma terms at t, as primarycensored_invgamma_uniform_terms().
 *
 * @param t Delay, an integer.
 * @param alpha Shape, above 1.
 * @param beta Scale.
 * @param grad Whether to compute dG.
 * @return The node at t.
 */
inline Node invgamma_node(double t, double alpha, double beta, bool grad) {
  Node nd;
  if (t <= 0) {
    return nd;
  }
  using stan::math::fvar;
  const double tangent = grad ? 1 : 0;
  const fvar<double> log_Q
      = inv_gamma_lcdf(t, fvar<double>(alpha, tangent), beta);
  const fvar<double> log_Q1
      = inv_gamma_lcdf(t, fvar<double>(alpha - 1, tangent), beta);
  nd.log_tF = std::log(t) + log_Q.val_;
  nd.log_M = std::log(beta) - std::log(alpha - 1) + log_Q1.val_;
  if (grad) {
    const double r = std::exp(nd.log_M - nd.log_tF);
    nd.dG[0] = log_Q.d_ + r * (1 / (alpha - 1) - log_Q1.d_);
    nd.dG[1] = -r / beta;
  }
  return nd;
}

/**
 * Chi-square terms at t, from the gamma with shape nu / 2 and rate 1 / 2.
 *
 * @param t Delay, an integer.
 * @param nu Degrees of freedom.
 * @param grad Whether to compute dG.
 * @return The node at t.
 */
inline Node chi_square_node(double t, double nu, bool grad) {
  Node nd = gamma_node(t, nu / 2, 0.5, grad);
  nd.dG = {nd.dG[0] / 2, 0, 0};
  return nd;
}

/**
 * Inverse chi-square terms at t, from the inverse gamma with shape nu / 2
 * and scale 1 / 2.
 *
 * @param t Delay, an integer.
 * @param nu Degrees of freedom, above 2.
 * @param grad Whether to compute dG.
 * @return The node at t.
 */
inline Node inv_chi_square_node(double t, double nu, bool grad) {
  Node nd = invgamma_node(t, nu / 2, 0.5, grad);
  nd.dG = {nd.dG[0] / 2, 0, 0};
  return nd;
}

/**
 * Scaled inverse chi-square terms at t, from the inverse gamma with shape
 * nu / 2 and scale nu s^2 / 2.
 *
 * @param t Delay, an integer.
 * @param nu Degrees of freedom, above 2.
 * @param s Scale.
 * @param grad Whether to compute dG.
 * @return The node at t.
 */
inline Node scaled_inv_chi_square_node(double t, double nu, double s,
                                       bool grad) {
  Node nd = invgamma_node(t, nu / 2, nu * (s * s) / 2, grad);
  const double d_alpha = nd.dG[0];
  const double d_beta = nd.dG[1];
  nd.dG = {d_alpha / 2 + d_beta * s * s / 2, d_beta * nu * s, 0};
  return nd;
}

/**
 * Moment ratio r_a(A) for A up to 1, as loglogistic_ratio_small() in Stan.
 * The power may be a double or an fvar, which the shape gradient uses.
 *
 * @param a Power, non-negative.
 * @param log_A Log of A, at most 0.
 * @param tol Relative tolerance of the series.
 * @return r_a(A).
 */
template <typename T>
inline T loglogistic_ratio_small(const T& a, const T& log_A, double tol) {
  using stan::math::value_of;
  const T A = stan::math::exp(log_A);
  const T B = A / (1 + A);
  T weight = stan::math::exp(-a * stan::math::log1p(A));
  T total = weight / (a + 1);
  for (int m = 0; m <= 5000; ++m) {
    weight *= B * (a + m) / (m + 1);
    const T term = weight / (a + m + 2);
    total += term;
    if (value_of(term) <= tol * value_of(total)) {
      break;
    }
  }
  return total;
}

/**
 * Partial moment M_a(1), as loglogistic_partial_at_one() in Stan.
 *
 * @param a Power, non-negative.
 * @return M_a(1).
 */
template <typename T>
inline T loglogistic_partial_at_one(const T& a) {
  if (stan::math::value_of(a) <= 0) {
    return T(0.5);
  }
  return 0.5
         * (a * (stan::math::digamma((a + 1) / 2) - stan::math::digamma(a / 2))
            - 1);
}

/**
 * Series of M_a(A) - M_a(1) in tau, as loglogistic_tau_integral() in Stan.
 *
 * @param a Power, non-negative.
 * @param tau Point, at most 1 / 2.
 * @param tol Relative tolerance of the series.
 * @return M_a(A) - M_a(1).
 */
template <typename T, typename U>
inline T loglogistic_tau_integral(const T& a, const U& tau, double tol) {
  using stan::math::value_of;
  const T shift = 2 * a * tau;
  const U tau_sq = tau * tau;
  T previous = 0;
  T current = 1;
  T total = 1;
  for (int j = 0; j <= 5000; ++j) {
    const T following = (shift * current + (j - 1) * tau_sq * previous)
                        / (j + 1);
    previous = current;
    current = following;
    total += current / (j + 2);
    if (value_of(current) <= tol * value_of(total)) {
      break;
    }
  }
  return 0.5 * tau * total;
}

/**
 * Term of the tail series, as loglogistic_tail_term() in Stan.
 *
 * @param a Power, non-negative.
 * @param m Term of the series in 1 / y.
 * @param log_A Log of the upper limit, above log(3).
 * @param shrink (3 / A)^a.
 * @return The term.
 */
template <typename T>
inline T loglogistic_tail_term(const T& a, int m, const T& log_A,
                               const T& shrink) {
  const T ell = log_A - std::log(3.0);
  const T x = a - m - 1;
  const T z = x * ell;
  const double abs_z = std::fabs(stan::math::value_of(z));
  if (abs_z < 1) {
    const T z2 = z * z;
    const T exprel
        = abs_z < 1e-2 ? T(1 - z / 2 + z2 / 6 - z * z2 / 24 + z2 * z2 / 120
                           - z * z2 * z2 / 720)
                       : T(-stan::math::expm1(-z) / z);
    return stan::math::exp(-(m + 1) * log_A) * ell * exprel;
  }
  return (stan::math::exp(-(m + 1) * log_A)
          - shrink * std::pow(3.0, static_cast<double>(-(m + 1))))
         / x;
}

/**
 * Moment ratio r_a(A) for A above 3, as loglogistic_ratio_large() in Stan.
 *
 * @param a Power, non-negative.
 * @param log_A Log of A, above log(3).
 * @param tol Relative tolerance of the series.
 * @return r_a(A).
 */
template <typename T>
inline T loglogistic_ratio_large(const T& a, const T& log_A, double tol) {
  using stan::math::value_of;
  const T at_start = (loglogistic_partial_at_one(a)
                      + loglogistic_tau_integral(a, 0.5, tol))
                     * stan::math::exp(-a * std::log(3.0));
  const T shrink = stan::math::exp(-a * (log_A - std::log(3.0)));
  T total = shrink * at_start;
  const double stop = tol * std::fmin(value_of(log_A) - std::log(3.0), 1.0);
  for (int m = 0; m <= 200; ++m) {
    const T term = (m + 1) * loglogistic_tail_term(a, m, log_A, shrink);
    total += m % 2 == 0 ? term : T(-term);
    if (std::fabs(value_of(term)) <= stop * std::fabs(value_of(total))) {
      break;
    }
  }
  return (1 + stan::math::exp(-log_A)) * total;
}

/**
 * Moment ratio r_a(A), as loglogistic_moment_ratio() in Stan.
 *
 * @param a Power, non-negative.
 * @param log_A Log of A.
 * @param tol Relative tolerance of the series.
 * @return r_a(A).
 */
template <typename T>
inline T loglogistic_moment_ratio(const T& a, const T& log_A, double tol) {
  const double log_A_val = stan::math::value_of(log_A);
  if (log_A_val <= 0) {
    return loglogistic_ratio_small(a, log_A, tol);
  }
  if (log_A_val > std::log(3.0)) {
    return loglogistic_ratio_large(a, log_A, tol);
  }
  const T A = stan::math::exp(log_A);
  const T tau = (A - 1) / (A + 1);
  return (loglogistic_partial_at_one(a) + loglogistic_tau_integral(a, tau, tol))
         * (1 + A) / A * stan::math::exp(-a * log_A);
}

/**
 * Log-logistic terms at t, as primarycensored_loglogistic_uniform_terms().
 *
 * The moment ratio series is evaluated once with the shape as an fvar of
 * unit tangent, which gives d log_tF / dk and d log_M / dk. Its values are
 * the same doubles as without the tangent, so this differentiates the same
 * series as Stan's autodiff does.
 *
 * @param t Delay, an integer.
 * @param scale Scale.
 * @param shape Shape.
 * @param grad Whether to compute dG.
 * @return The node at t.
 */
inline Node loglogistic_node(double t, double scale, double shape,
                             bool grad) {
  Node nd;
  if (t <= 0) {
    return nd;
  }
  using fvar = stan::math::fvar<double>;
  const double log_t = std::log(t);
  const double log_scale = std::log(scale);
  const fvar k(shape, grad ? 1.0 : 0.0);
  const fvar log_ratio = k * (log_t - log_scale);
  const fvar log_tF = log_t - stan::math::log1p_exp(-log_ratio);
  const fvar log_M = log_tF
                     + stan::math::log(
                         loglogistic_moment_ratio(1 / k, log_ratio, 1e-16));
  nd.log_tF = log_tF.val_;
  nd.log_M = log_M.val_;
  if (grad) {
    // dG/dscale = -M / scale and dG/dk = t F_T d log_tF / dk
    // - M d log_M / dk, each divided by t F_T
    const double r = std::exp(nd.log_M - nd.log_tF);
    nd.dG[0] = -r / scale;
    // Where M underflows, as with a subnormal scale, its log has no finite
    // tangent and adds nothing
    nd.dG[1] = log_tF.d_ - (r > 0 ? r * log_M.d_ : 0.0);
  }
  return nd;
}

/**
 * Number of delay parameters, or 0 for a delay without a C++ version.
 *
 * @param dist_id Delay distribution.
 * @return The number of parameters.
 */
inline std::size_t n_params(int dist_id) {
  switch (dist_id) {
    case 4:
    case 13:
    case 19:
      return 1;
    case 1:
    case 2:
    case 3:
    case 16:
    case 18:
    case 21:
    case 22:
    case 29:
      return 2;
    case 5:
      return 3;
    default:
      return 0;
  }
}

/**
 * Whether the delay has support on the positive reals only, as
 * dist_has_positive_support() in Stan. Otherwise q = d - pwindow is not
 * clipped at 0.
 *
 * @param dist_id Delay distribution.
 * @return Whether the support is positive.
 */
inline bool positive_support(int dist_id) { return dist_id != 18; }

/**
 * Node at t for the given delay distribution.
 *
 * @param dist_id Delay distribution, see n_params().
 * @param t Delay, an integer.
 * @param p The delay parameters.
 * @param grad Whether gradient pieces are needed.
 * @return The node at t.
 */
inline Node node(int dist_id, double t, const Grad& p,
                 bool grad) {
  switch (dist_id) {
    case 1:
      return lognormal_node(t, p[0], p[1], grad);
    case 2:
      return gamma_node(t, p[0], p[1], grad);
    case 3:
      return weibull_node(t, p[0], p[1], grad);
    case 4:
      return exponential_node(t, p[0], grad);
    case 5:
      return gengamma_node(t, p[0], p[1], p[2], grad);
    case 13:
      return chi_square_node(t, p[0], grad);
    case 16:
      return invgamma_node(t, p[0], p[1], grad);
    case 18:
      return normal_node(t, p[0], p[1], grad);
    case 19:
      return inv_chi_square_node(t, p[0], grad);
    case 21:
      return pareto_node(t, p[0], p[1], grad);
    case 29:
      return loglogistic_node(t, p[0], p[1], grad);
    default:
      return scaled_inv_chi_square_node(t, p[0], p[1], grad);
  }
}

/**
 * Add dG/dtheta at a node, divided by exp(log_den), to g. Nothing is added
 * where log_tF is -inf.
 *
 * @param nd The node.
 * @param log_den Log of the denominator.
 * @param sign 1 or -1.
 * @param g The gradient to add to.
 */
inline void add_scaled_dG(const Node& nd, double log_den, double sign,
                          Grad& g) {
  if (nd.log_tF == neg_inf) {
    return;
  }
  const double s = sign * std::exp(nd.log_tF - log_den);
  for (std::size_t j = 0; j < max_params; ++j) {
    g[j] += nd.dG[j] * s;
  }
}

/**
 * A log CDF (or log PMF) value and its gradient with respect to the delay
 * parameters.
 */
struct Point {
  double val = neg_inf;
  Grad g{};
};

/**
 * Combine the nodes at d and q into the log CDF at d, as
 * primarycensored_uniform_lcdf_from_terms() does in Stan.
 *
 * @param nd Node at d.
 * @param nq Node at q, see lcdf_at().
 * @param log_w log(pwindow).
 * @param grad Whether to compute the gradient.
 * @return The log CDF at d. Its gradient is 0 where it is -inf or clamped
 * to 0, as in Stan.
 */
inline Point combine(const Node& nd, const Node& nq, double log_w,
                     bool grad) {
  Point pt;
  const double log_A = stan::math::log_sum_exp(nd.log_tF, nq.log_M);
  const double log_B = stan::math::log_sum_exp(nq.log_tF, nd.log_M);
  if (log_A == neg_inf && log_B == neg_inf) {
    return pt;
  }
  const double log_den = stan::math::log_diff_exp(log_A, log_B);
  const double log_cdf = log_den - log_w;
  if (log_cdf > 0) {
    pt.val = 0;
    return pt;
  }
  pt.val = log_cdf;
  if (grad && std::isfinite(log_den)) {
    add_scaled_dG(nd, log_den, 1, pt.g);
    add_scaled_dG(nq, log_den, -1, pt.g);
  }
  return pt;
}

/**
 * Log CDF at a single delay d, with q = max(d - pwindow, 0), or
 * q = d - pwindow for a delay on the reals.
 *
 * @param dist_id Delay distribution.
 * @param d Delay.
 * @param pwindow Primary event window.
 * @param p The delay parameters.
 * @param grad Whether to compute the gradient.
 * @return The log CDF at d.
 */
inline Point lcdf_at(int dist_id, double d, double pwindow,
                     const Grad& p, bool grad) {
  const double q = positive_support(dist_id) ? std::max(d - pwindow, 0.0)
                                             : d - pwindow;
  return combine(node(dist_id, d, p, grad), node(dist_id, q, p, grad),
                 std::log(pwindow), grad);
}

/**
 * Log CDFs at the integer delays start to n, with the nodes shared between
 * d and q. Elements before start are NaN, as are all of them if start > n.
 *
 * @param start First delay.
 * @param n Last delay.
 * @param dist_id Delay distribution.
 * @param pw Primary event window, a positive integer.
 * @param p The delay parameters.
 * @param grad Whether to compute the gradient.
 * @return Vector of n points; element d - 1 is the log CDF at d.
 */
inline std::vector<Point> lcdf_at_integers(int start, int n, int dist_id,
                                           int pw,
                                           const Grad& p,
                                           bool grad) {
  Point nan_pt;
  nan_pt.val = std::numeric_limits<double>::quiet_NaN();
  std::vector<Point> out(n, nan_pt);
  if (start > n) {
    return out;
  }
  const double log_w = std::log(static_cast<double>(pw));
  const bool positive = positive_support(dist_id);
  const int first = positive ? std::max(start - pw, 0) : start - pw;
  std::vector<Node> nodes(n - first + 1);
  for (int t = first; t <= n; ++t) {
    nodes[t - first] = node(dist_id, t, p, grad);
  }
  for (int d = start; d <= n; ++d) {
    const int q = positive ? std::max(d - pw, 0) : d - pw;
    out[d - 1] = combine(nodes[d - first], nodes[q - first], log_w, grad);
  }
  return out;
}

/**
 * Check the delay and its number of parameters.
 *
 * @param fn Function name for error messages.
 * @param dist_id Delay distribution.
 * @param n Number of parameters given.
 */
inline void check_dist(const char* fn, int dist_id, std::size_t n) {
  const std::size_t expected = n_params(dist_id);
  if (expected == 0) {
    throw std::domain_error(std::string(fn)
                            + ": dist_id has no C++ version");
  }
  if (n != expected) {
    throw std::domain_error(std::string(fn) + ": params must have length "
                            + std::to_string(expected));
  }
}

/**
 * Check that pwindow is a positive integer and return it as an int.
 *
 * @param fn Function name for error messages.
 * @param pwindow Primary event window.
 * @return pwindow as an int.
 */
inline int check_integer_pwindow(const char* fn, double pwindow) {
  if (!(pwindow >= 1) || std::floor(pwindow) != pwindow) {
    throw std::domain_error(std::string(fn)
                            + ": pwindow must be a positive integer");
  }
  return static_cast<int>(pwindow);
}

/**
 * Values of the delay parameters, as checked by check_dist().
 *
 * @param params The delay parameters.
 * @return Their values. Unused elements are 0.
 */
template <typename T>
inline Grad values_of(const std::vector<T>& params) {
  Grad p{};
  for (std::size_t j = 0; j < params.size(); ++j) {
    p[j] = stan::math::value_of(params[j]);
  }
  return p;
}

/**
 * Return a point as a T. For var parameters this is one autodiff node whose
 * reverse pass adds its adjoint times the stored gradient.
 *
 * @param pt The point.
 * @param params The delay parameters.
 * @return The value.
 */
template <typename T>
inline T to_stan_scalar(const Point& pt, const std::vector<T>& params) {
  if constexpr (!stan::is_var<T>::value) {
    return pt.val;
  } else {
    stan::arena_t<std::vector<stan::math::var>> p_v(params.begin(),
                                                    params.end());
    const Grad g = pt.g;
    return stan::math::make_callback_var(
        pt.val, [p_v, g](auto& vi) mutable {
          for (std::size_t j = 0; j < p_v.size(); ++j) {
            p_v[j].adj() += vi.adj() * g[j];
          }
        });
  }
}

/**
 * Return points as a vector of T. For var parameters this is one autodiff
 * node whose reverse pass adds the dot products of the adjoints with the
 * stored gradients.
 *
 * @param pts The points.
 * @param params The delay parameters.
 * @return The values as a vector.
 */
template <typename T>
inline Eigen::Matrix<T, -1, 1> to_stan_vector(const std::vector<Point>& pts,
                                              const std::vector<T>& params) {
  const int n = pts.size();
  Eigen::VectorXd val(n);
  for (int i = 0; i < n; ++i) {
    val(i) = pts[i].val;
  }
  if constexpr (!stan::is_var<T>::value) {
    return val;
  } else {
    using stan::math::var;
    const int n_p = params.size();
    stan::arena_t<Eigen::MatrixXd> g(n, n_p);
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n_p; ++j) {
        g(i, j) = pts[i].g[j];
      }
    }
    stan::arena_t<Eigen::Matrix<var, -1, 1>> res = val.template cast<var>();
    stan::arena_t<std::vector<var>> p_v(params.begin(), params.end());
    stan::math::reverse_pass_callback([res, g, p_v]() mutable {
      for (std::size_t j = 0; j < p_v.size(); ++j) {
        p_v[j].adj() += res.adj().dot(g.col(j));
      }
    });
    return res;
  }
}

}  // namespace internal

/**
 * Uniform primary censored log CDFs at integer delays start to n.
 *
 * The last argument is the output stream of the Stan calling convention,
 * which is not used.
 *
 * @param start First delay to compute, at least 1.
 * @param n Last delay to compute, and the length of the result.
 * @param dist_id Delay distribution, see n_params().
 * @param params The delay parameters (var or double).
 * @param pwindow Primary event window, a positive integer.
 * @return Vector whose element d is the log CDF at d, for d in start:n.
 * Elements before start are NaN.
 */
template <typename T, stan::require_stan_scalar_t<T>* = nullptr>
inline Eigen::Matrix<T, -1, 1> primarycensored_uniform_lcdf_vectorized(
    const int& start, const int& n, const int& dist_id,
    const std::vector<T>& params, const double& pwindow,
    std::ostream* /* pstream__ */) {
  constexpr const char* fn = "primarycensored_uniform_lcdf_vectorized";
  internal::check_dist(fn, dist_id, params.size());
  const int pw = internal::check_integer_pwindow(fn, pwindow);
  if (start < 1 || n < start) {
    throw std::domain_error(std::string(fn) + ": need 1 <= start <= n");
  }
  return internal::to_stan_vector(
      internal::lcdf_at_integers(start, n, dist_id, pw,
                                 internal::values_of(params),
                                 stan::is_var<T>::value),
      params);
}

/**
 * Uniform primary censored log CDF at a single delay.
 *
 * @param d Delay.
 * @param dist_id Delay distribution, see n_params().
 * @param params The delay parameters (var or double).
 * @param pwindow Primary event window, positive.
 * @return The log CDF at d.
 */
template <typename T, stan::require_stan_scalar_t<T>* = nullptr>
inline T primarycensored_uniform_lcdf(const double& d, const int& dist_id,
                                      const std::vector<T>& params,
                                      const double& pwindow,
                                      std::ostream* /* pstream__ */) {
  internal::check_dist("primarycensored_uniform_lcdf", dist_id, params.size());
  const internal::Point pt = internal::lcdf_at(
      dist_id, d, pwindow, internal::values_of(params),
      stan::is_var<T>::value);
  return internal::to_stan_scalar(pt, params);
}

// Non-template overloads win over the templates stanc generates for the
// Stan bodies, which rstan otherwise finds ambiguous with the ones above.
inline stan::math::var primarycensored_uniform_lcdf(
    const double& d, const int& dist_id,
    const std::vector<stan::math::var>& params, const double& pwindow,
    std::ostream* pstream__) {
  return primarycensored_uniform_lcdf<stan::math::var>(d, dist_id, params,
                                                       pwindow, pstream__);
}

inline Eigen::Matrix<stan::math::var, -1, 1>
primarycensored_uniform_lcdf_vectorized(
    const int& start, const int& n, const int& dist_id,
    const std::vector<stan::math::var>& params, const double& pwindow,
    std::ostream* pstream__) {
  return primarycensored_uniform_lcdf_vectorized<stan::math::var>(
      start, n, dist_id, params, pwindow, pstream__);
}

}  // namespace primarycensored

namespace stan {
namespace math {
using ::primarycensored::primarycensored_uniform_lcdf;
using ::primarycensored::primarycensored_uniform_lcdf_vectorized;
}  // namespace math
}  // namespace stan

#endif
