#ifndef PRIMARYCENSORED_GAMMA_LCDF_HPP
#define PRIMARYCENSORED_GAMMA_LCDF_HPP

/**
 * C++ versions, with closed-form gradients, of the primarycensored Stan
 * functions gamma_lcdf_logx() and gamma_lcdf_lccdf_logx(): the log CDF, and
 * the log CDF and log CCDF, of a unit rate gamma from log(x).
 *
 * Their Stan bodies, in primarycensored_ode.stan and
 * primarycensored_exptilt.stan of inst/stan/functions, are the reference.
 * Values match the Stan code.
 *
 * With f the unit rate gamma density, the partials in log x of log P and
 * log Q are x f(x) / P and -x f(x) / Q. The partials in the shape come from
 * gamma_lcdf_lccdf_logx() of exptilt.hpp. Each call is one autodiff node.
 *
 * The functions are put in stan::math, as in uniform_lcdf.hpp.
 */

#include "exptilt.hpp"
#include "uniform_lcdf.hpp"
#include <stan/math.hpp>
#include <array>
#include <cmath>
#include <ostream>
#include <stdexcept>

namespace primarycensored {
namespace internal {

/// Add to the adjoint of an argument, which does nothing for data.
inline void add_adjoint(const stan::math::var& x, double adj) {
  x.adj() += adj;
}
inline void add_adjoint(double /* x */, double /* adj */) {}

/**
 * Log of x f(x), with f the unit rate gamma density.
 *
 * @param log_x Log of the argument.
 * @param a Shape.
 * @return log(x f(x)), -inf where x overflows.
 */
inline double gamma_log_xf(double log_x, double a) {
  const double x = std::exp(log_x);
  return std::isinf(x) ? neg_inf : a * log_x - x - stan::math::lgamma(a);
}

/**
 * d log P(a, x) / d log x, which tends to a as x falls to 0.
 *
 * @param log_x Log of the argument.
 * @param a Shape.
 * @param log_p log P(a, x).
 * @return The derivative.
 */
inline double dlogP_dlogx(double log_x, double a, double log_p) {
  return log_p == neg_inf ? a : std::exp(gamma_log_xf(log_x, a) - log_p);
}

/**
 * gamma_lcdf_logx() for arguments of which at least one is a var.
 *
 * @param log_x Log of the argument (var or double).
 * @param a Shape (var or double).
 * @return log P(a, exp(log_x)).
 */
template <typename T_x, typename T_a>
inline stan::math::var gamma_lcdf_logx_var(const T_x& log_x, const T_a& a) {
  const double lx = stan::math::value_of(log_x);
  const double av = stan::math::value_of(a);
  std::array<double, 2> da_pq{{0, 0}};
  double log_p = 0;
  if (stan::is_var<T_a>::value) {
    log_p = gamma_lcdf_lccdf_logx(lx, av, &da_pq)[0];
  }
  // As the Stan body, which does not use the continued fraction
  if (!stan::is_var<T_a>::value || std::exp(lx) >= av + 1) {
    log_p = gamma_lcdf_logx(lx, av);
  }
  const double dx = dlogP_dlogx(lx, av, log_p);
  const double da = da_pq[0];
  return stan::math::make_callback_var(
      log_p, [log_x, a, dx, da](auto& vi) mutable {
        add_adjoint(log_x, vi.adj() * dx);
        add_adjoint(a, vi.adj() * da);
      });
}

/**
 * gamma_lcdf_lccdf_logx() for arguments of which at least one is a var.
 *
 * @param log_x Log of the argument (var or double).
 * @param a Shape (var or double).
 * @return [log P(a, x), log Q(a, x)].
 */
template <typename T_x, typename T_a>
inline Eigen::Matrix<stan::math::var, -1, 1> gamma_lcdf_lccdf_logx_var(
    const T_x& log_x, const T_a& a) {
  const double lx = stan::math::value_of(log_x);
  const double av = stan::math::value_of(a);
  std::array<double, 2> da{{0, 0}};
  const std::array<double, 2> pq
      = gamma_lcdf_lccdf_logx(lx, av,
                              stan::is_var<T_a>::value ? &da : nullptr);
  const std::array<double, 2> dx{
      {dlogP_dlogx(lx, av, pq[0]),
       pq[1] == neg_inf ? 0 : -std::exp(gamma_log_xf(lx, av) - pq[1])}};
  Eigen::VectorXd val(2);
  val << pq[0], pq[1];
  stan::arena_t<Eigen::Matrix<stan::math::var, -1, 1>> res
      = val.template cast<stan::math::var>();
  stan::math::reverse_pass_callback([res, log_x, a, dx, da]() mutable {
    for (int i = 0; i < 2; ++i) {
      const double adj = res(i).adj();
      if (adj != 0) {
        add_adjoint(log_x, adj * dx[i]);
        add_adjoint(a, adj * da[i]);
      }
    }
  });
  return res;
}

}  // namespace internal

/**
 * Log CDF of a unit rate gamma from log(x).
 *
 * The last argument is the output stream of the Stan calling convention,
 * which is not used. The overloads below take a var for either argument.
 *
 * @param log_x Log of the argument.
 * @param a Shape, positive and finite. As a var, at most 1e8.
 * @return log P(a, exp(log_x)).
 */
inline double gamma_lcdf_logx(const double& log_x, const double& a,
                              std::ostream* /* pstream__ */) {
  return internal::gamma_lcdf_logx(log_x, a);
}

/**
 * Log CDF and log CCDF of a unit rate gamma from log(x).
 *
 * @param log_x Log of the argument.
 * @param a Shape, positive and finite. As a var, at most 1e8.
 * @return [log P(a, x), log Q(a, x)].
 */
inline Eigen::VectorXd gamma_lcdf_lccdf_logx(const double& log_x,
                                             const double& a,
                                             std::ostream* /* pstream__ */) {
  const std::array<double, 2> pq
      = internal::gamma_lcdf_lccdf_logx(log_x, a, nullptr);
  Eigen::VectorXd out(2);
  out << pq[0], pq[1];
  return out;
}

// Non-template overloads win over the templates stanc generates for the
// Stan bodies.
#define PRIMARYCENSORED_GAMMA_LCDF(T_X, T_A)                              \
  inline stan::math::var gamma_lcdf_logx(const T_X& log_x, const T_A& a,  \
                                         std::ostream* /* pstream__ */) { \
    return internal::gamma_lcdf_logx_var(log_x, a);                       \
  }                                                                       \
  inline Eigen::Matrix<stan::math::var, -1, 1> gamma_lcdf_lccdf_logx(     \
      const T_X& log_x, const T_A& a, std::ostream* /* pstream__ */) {    \
    return internal::gamma_lcdf_lccdf_logx_var(log_x, a);                 \
  }
PRIMARYCENSORED_GAMMA_LCDF(stan::math::var, stan::math::var)
PRIMARYCENSORED_GAMMA_LCDF(stan::math::var, double)
PRIMARYCENSORED_GAMMA_LCDF(double, stan::math::var)
#undef PRIMARYCENSORED_GAMMA_LCDF

}  // namespace primarycensored

namespace stan {
namespace math {
using ::primarycensored::gamma_lcdf_lccdf_logx;
using ::primarycensored::gamma_lcdf_logx;
}  // namespace math
}  // namespace stan

#endif
