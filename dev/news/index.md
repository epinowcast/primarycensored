# Changelog

## primarycensored (development version)

### Breaking changes

- [`pcd_load_stan_functions()`](https://primarycensored.epinowcast.org/dev/reference/pcd_load_stan_functions.md)
  now declares the functions that have a C++ version without a body,
  through its new `cpp` argument. Code that uses them must be compiled
  with the header from
  [`pcd_stan_header()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_header.md),
  which is copied next to `output_file` when writing to a file. Use
  `cpp = FALSE` for Stan code that compiles on its own. See
  [\#362](https://github.com/epinowcast/primarycensored/issues/362).
- The Stan function `primarycensored_analytical_lcdf_vectorized()` now
  takes `primary_id` and `primary_params` as its last two arguments.
  Stan models that include the function files one by one need
  `#include primarycensored_exptilt.stan`. See
  [\#367](https://github.com/epinowcast/primarycensored/issues/367).
- Stan models that include the function files one by one no longer
  compile without `#include primarycensored_tlogis.stan`,
  `#include tlogis.stan`, `#include primarycensored_gumbel.stan` and
  `#include tgumbel.stan`, because the shared log CDFs now call the
  truncated logistic and truncated Gumbel solutions. Models that load
  the functions with
  [`pcd_load_stan_functions()`](https://primarycensored.epinowcast.org/dev/reference/pcd_load_stan_functions.md)
  are not affected. See
  [\#370](https://github.com/epinowcast/primarycensored/issues/370),
  [\#371](https://github.com/epinowcast/primarycensored/issues/371) and
  [\#414](https://github.com/epinowcast/primarycensored/issues/414).

### New features

- [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  no longer needs `start` for parametric distributions. Without it,
  gamma, lognormal, exponential, normal and logistic delays start from
  moment matching on the interval midpoints, Weibull delays from their
  coefficient of variation, and other distributions from
  [`fitdistrplus::mledist()`](https://lbbe-software.github.io/fitdistrplus/reference/mledist.html).
  Parameters fixed with `fix.arg` are left out, and the others keep
  their unconstrained starting values. See
  [\#352](https://github.com/epinowcast/primarycensored/issues/352).
- [`pcd_stan_compile_args()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_compile_args.md)
  gives the arguments rstan or cmdstanr need to compile Stan code that
  uses the C++ functions, for packages that build their own models, for
  example with brms. It works whether the code keeps the Stan bodies of
  these functions or declares them without a body. See
  [\#451](https://github.com/epinowcast/primarycensored/issues/451) and
  [\#454](https://github.com/epinowcast/primarycensored/issues/454).
- [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  and
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md)
  accept vectors for `pwindow`, `L` and `D`, as
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  already did for `swindow`. Each must have length 1 or the length of
  `x` or `q`. The CDF is evaluated once per unique point for each
  `pwindow`, so data with mixed settings need only one call.
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  uses the same code. See
  [\#376](https://github.com/epinowcast/primarycensored/issues/376) and
  [\#390](https://github.com/epinowcast/primarycensored/issues/390).
- Added analytical solutions for an exponentially tilted primary event
  window
  ([`dexpgrowth()`](https://primarycensored.epinowcast.org/dev/reference/expgrowth.md))
  with exponential, gamma, normal, Weibull, generalised gamma, lognormal
  and log-logistic delays, in R and Stan, following the transform-based
  approach of Jamieson et al. (in press), see
  [`?pcens_cdf_exptilt`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf_exptilt.md).
  In Stan they use C++ versions with closed-form gradients, except for
  lognormal delays with `r > 0`. See
  [\#367](https://github.com/epinowcast/primarycensored/issues/367),
  [\#368](https://github.com/epinowcast/primarycensored/issues/368) and
  [\#369](https://github.com/epinowcast/primarycensored/issues/369).
- Added the log-logistic delay, Stan `dist_id` 29 with parameters
  `[scale, shape]` and `"loglogistic"` in `pcd_distributions`. There is
  an analytical solution for the uniform primary in R and Stan, with the
  numerical path used where it is ill conditioned, see
  [`?pcens_cdf_loglogistic`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf_loglogistic.md).
  The Stan solution has a C++ version with a closed-form gradient. See
  [\#372](https://github.com/epinowcast/primarycensored/issues/372),
  [\#104](https://github.com/epinowcast/primarycensored/issues/104) and
  [\#321](https://github.com/epinowcast/primarycensored/issues/321).
- Added a truncated logistic primary event distribution
  ([`dtlogis()`](https://primarycensored.epinowcast.org/dev/reference/tlogis.md),
  [`ptlogis()`](https://primarycensored.epinowcast.org/dev/reference/tlogis.md),
  [`rtlogis()`](https://primarycensored.epinowcast.org/dev/reference/tlogis.md),
  Stan `primary_id` 3), with analytical solutions for exponential, gamma
  and normal delays in R and Stan. The numerical path is used where the
  analytical solutions do not apply.
  [`pcens_cdf.default()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.default.md)
  splits its integral around a narrow truncated logistic window so it
  does not miss the mass. See
  [\#370](https://github.com/epinowcast/primarycensored/issues/370) and
  [\#414](https://github.com/epinowcast/primarycensored/issues/414).
- [`pcd_stan_functions()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_functions.md)
  and
  [`pcd_load_stan_functions()`](https://primarycensored.epinowcast.org/dev/reference/pcd_load_stan_functions.md)
  now also find Stan functions that return arrays. See
  [\#414](https://github.com/epinowcast/primarycensored/issues/414).
- Added a truncated Gumbel primary event distribution
  ([`dtgumbel()`](https://primarycensored.epinowcast.org/dev/reference/tgumbel.md),
  [`ptgumbel()`](https://primarycensored.epinowcast.org/dev/reference/tgumbel.md)
  and
  [`rtgumbel()`](https://primarycensored.epinowcast.org/dev/reference/tgumbel.md),
  Stan primary distribution 4). Normal delays, and exponential and gamma
  delays whose rate exceeds the largest tilt of the series, have a
  series solution in R and Stan, see
  [`?pcens_cdf_gumbel`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf_gumbel.md).
  Other delays use a numerical path that resolves a narrow window
  density. For Weibull, generalised gamma and lognormal delays the
  series is slower than this numerical path, so it is not used. In Stan
  the series gives a log CDF of 0 where it is within 1e-300 of 0, as the
  numerical path does, so the log PMF far in the upper tail is `-inf`
  rather than a very small value. See
  [\#371](https://github.com/epinowcast/primarycensored/issues/371) and
  [\#414](https://github.com/epinowcast/primarycensored/issues/414).
- In Stan the truncated logistic and truncated Gumbel series use the C++
  tilt transforms when compiled with the header from
  [`pcd_stan_header()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_header.md).
  See [\#414](https://github.com/epinowcast/primarycensored/issues/414).
- Stan has uniform primary analytical solutions for exponential, normal,
  beta, chi-square and Pareto delays.
  [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
  has them for exponential, normal, chi-square and beta delays. It also
  has the Pareto solution for
  [`extraDistr::ppareto()`](https://rdrr.io/pkg/extraDistr/man/Pareto.html),
  which needs the suggested extraDistr package. See
  [\#377](https://github.com/epinowcast/primarycensored/issues/377).
- Stan has uniform primary analytical solutions for inverse gamma,
  inverse chi-square and scaled inverse chi-square delays.
  [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
  has them for
  [`extraDistr::pinvgamma()`](https://rdrr.io/pkg/extraDistr/man/InvGamma.html)
  and
  [`extraDistr::pinvchisq()`](https://rdrr.io/pkg/extraDistr/man/InvChiSq.html),
  which need the suggested extraDistr package. They need a finite mean
  and otherwise use the numerical path. See
  [\#377](https://github.com/epinowcast/primarycensored/issues/377).

### Bug fixes

- The Stan and C++ log CDFs of a lognormal delay with a uniform primary
  were wrong for `sdlog` above about 38, where the partial expectation
  was dropped although it is not small. The C++ gradient was also far
  too large there, so a chain that reached such a value in warm-up could
  stay there. The two terms are now both kept on the log scale. Values
  are also exact, and no longer off by a few units, just before the
  lower tail of the log CDF underflows. The Stan log PMF of a lognormal
  delay was also wrong or `-inf` more than 38 log standard deviations
  above the median, where one or both terms of the survival function
  were dropped. See
  [\#411](https://github.com/epinowcast/primarycensored/issues/411) and
  [\#488](https://github.com/epinowcast/primarycensored/issues/488).
- [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  and the Stan log PMFs now also keep upper tail masses with an
  exponentially growing or declining primary, for every delay with an
  analytical solution. The Stan log PMFs also do so for exponential and
  generalised gamma delays with a uniform primary. Before, these masses
  were 0 or rounding noise. In
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  and the Stan log PMFs, truncation at an `L` in the upper tail now uses
  the same method, where it gave `NaN`, `Inf` or rounding noise. The PMF
  is 0 where no mass is left between `L` and `D`.
  `primarycensored_sone_lpmf_vectorized()` and the model used by
  [`pcd_cmdstan_model()`](https://primarycensored.epinowcast.org/dev/reference/pcd_cmdstan_model.md)
  no longer compute the CDF in the upper tail, so most of their
  gradients over 40 days are about twice as fast in Stan.
  `primarycensored_sone_lpmf_vectorized()` is a little slower in C++ for
  a generalised gamma delay with a uniform primary. See
  [\#498](https://github.com/epinowcast/primarycensored/issues/498).
- The Stan and C++ gradients in the shape of gamma, Weibull and
  generalised gamma delays are now right for large shapes, also with an
  exponentially growing primary, and far in the upper tail. Before, they
  were `NaN` or the proposal was rejected. They are right for gamma
  shapes up to about 1e10, and their cost no longer grows with the
  shape. See
  [\#496](https://github.com/epinowcast/primarycensored/issues/496) and
  [\#501](https://github.com/epinowcast/primarycensored/issues/501).
- [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md)
  and
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  no longer return `NaN` for a lognormal delay with a uniform primary
  and an `sdlog` above about 38. See
  [\#495](https://github.com/epinowcast/primarycensored/issues/495).
- [`new_pcens()`](https://primarycensored.epinowcast.org/dev/reference/new_pcens.md)
  and [`update()`](https://rdrr.io/r/stats/update.html) now give an
  error for a delay with `log.p = TRUE` or `log.p = 1`, which gave wrong
  values from
  [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md).
  See [\#494](https://github.com/epinowcast/primarycensored/issues/494).
- The Stan inverse gamma log CDF, which also gives the upper tail of
  gamma and Weibull delays, now stops once it has converged for a whole
  number shape. Before, it took as many steps as the shape, so one
  gradient at a very large shape could use all of the memory and lose
  the chain. Near a very large shape it now takes a fixed number of
  steps. See
  [\#499](https://github.com/epinowcast/primarycensored/issues/499).
- The Stan uniform primary solutions for Weibull, generalised gamma,
  beta and inverse gamma delays now reject a bad proposal rather than
  crash the sampler. An error raised while building their return vector
  aborted CmdStan. See
  [\#432](https://github.com/epinowcast/primarycensored/issues/432).
- [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  and the Stan log PMFs now keep upper tail masses below about 1e-16,
  which were lost as a difference of two CDFs close to 1. Where the
  survival function is below 1e-4, the mass is taken as a difference of
  survival functions from the integrated delay survival function. In R
  this covers the uniform primary analytical solutions, and in Stan
  lognormal, gamma and Weibull delays with a uniform primary. The Stan
  analytical log CDF for these delays uses the same form far past the
  delay mean, where it was wrong by up to 5e-3 or `-inf`. See
  [\#436](https://github.com/epinowcast/primarycensored/issues/436),
  [\#437](https://github.com/epinowcast/primarycensored/issues/437) and
  [\#392](https://github.com/epinowcast/primarycensored/issues/392).
- The gamma, lognormal, Weibull and generalised gamma
  [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
  methods now use the numerical path for delay arguments they do not
  handle, such as `lower.tail`, as the other analytical methods do.
  Before, they ignored these arguments and returned wrong values. See
  [\#412](https://github.com/epinowcast/primarycensored/issues/412).
- [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
  no longer returns NaN for a
  [`flexsurv::pgengamma()`](https://chjackson.github.io/flexsurv/reference/GenGamma.html)
  delay with a uniform primary and a small `Q`, such as `Q = 1e-3`. The
  analytical solution now works with the log of the generalised gamma
  scale, which underflows to 0 for small `Q`. See
  [\#415](https://github.com/epinowcast/primarycensored/issues/415).
- [`check_pdist()`](https://primarycensored.epinowcast.org/dev/reference/check_pdist.md),
  and the functions that call it with `check = TRUE`, no longer draw
  random numbers, so they leave the random number stream unchanged. See
  [\#477](https://github.com/epinowcast/primarycensored/issues/477).
- The Stan functions now use the exact solution for step and discrete
  hazard delays with a truncated Gumbel primary, as
  [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
  does, in place of numerical integration.
- [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
  now errors for a Gamma delay given both `rate` and `scale` on the
  analytical paths, as
  [`pgamma()`](https://rdrr.io/r/stats/GammaDist.html) and the numerical
  path do, and warns where the two agree. Before, an object built with
  both, or updated with
  [`update()`](https://rdrr.io/r/stats/update.html) to have both, gave a
  value from the analytical path and an error from the numerical one.
  See [\#382](https://github.com/epinowcast/primarycensored/issues/382).
- The numerical path of
  [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
  no longer errors with “roundoff error is detected in the extrapolation
  table” when a delay falls within rounding of a break point of a narrow
  truncated logistic primary. Break points that differ only by rounding
  are now merged. See
  [\#416](https://github.com/epinowcast/primarycensored/issues/416).
- The Stan gradient of the uniform primary log CDF with respect to the
  Weibull shape is now accurate for small shapes such as 0.05. The C++
  path was already accurate
  ([\#393](https://github.com/epinowcast/primarycensored/issues/393)).
- [`pcd_as_stan_data()`](https://primarycensored.epinowcast.org/dev/reference/pcd_as_stan_data.md)
  now gives the discrete hazard models the same default prior on
  `log_sigma` as
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md),
  normal with mean `log(0.5)`, in place of mean 0.
- [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  and
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md)
  again take delay and primary distribution parameters given per row,
  with one value for each element of `x` or `q`. Since the vector
  settings were added they reused the first value for every row
  ([\#439](https://github.com/epinowcast/primarycensored/issues/439)).
- The numerical paths of
  [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
  and the Stan functions no longer return 0 or an error for delays that
  are small relative to the primary window. See
  [\#367](https://github.com/epinowcast/primarycensored/issues/367).
- A bug was fixed where Stan gradients for a Weibull delay with a
  uniform primary event were wrong far in the upper tail. Reverse-mode
  `gamma_p()` in Stan drops its gradients there, so `log_weibull_g()`
  now uses `gamma_lcdf()`, which gives the same values. See
  [\#364](https://github.com/epinowcast/primarycensored/issues/364).
- The analytical Stan log CDF for gamma, lognormal, Weibull and
  generalised gamma delays is now at most 0. The Stan log PMF is `-Inf`
  rather than NaN for an interval far in the upper tail. A beta delay no
  longer errors in the Stan numerical path for delays above 1. See
  [\#377](https://github.com/epinowcast/primarycensored/issues/377).
- The Stan log CDFs of Gamma and generalised gamma delays no longer
  return `-Inf` in the lower tail, and their shape gradients there are
  now correct. This affects `dist_lcdf()`, `gengamma_lcdf()` and the
  analytical solutions with a uniform primary. A Gamma rate that is not
  positive and finite is now rejected, as is a negative `y` in
  `gengamma_lcdf()`. See
  [\#363](https://github.com/epinowcast/primarycensored/issues/363) and
  [\#395](https://github.com/epinowcast/primarycensored/issues/395).

### Performance

- [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md),
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md)
  and
  [`qprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md)
  reuse the object they built on the previous call when only the delay
  parameters change, as in a fit. Only the last object is kept, and it
  is reused only when the distribution functions and `primary_args` are
  identical, so results never change.
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  now calls
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  and
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md)
  directly rather than keeping its own copy, with the same speed. See
  [\#428](https://github.com/epinowcast/primarycensored/issues/428).
- The uniform primary log CDFs for lognormal, gamma and Weibull delays
  have C++ versions with closed-form gradients, used by
  `primarycensored_lpmf()`, `primarycensored_lcdf()` and
  `primarycensored_sone_pmf_vectorized()`.
  [`pcd_cmdstan_model()`](https://primarycensored.epinowcast.org/dev/reference/pcd_cmdstan_model.md)
  uses them by default, and the new
  [`pcd_stan_header()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_header.md)
  gives the header to compile other models with. See
  [\#362](https://github.com/epinowcast/primarycensored/issues/362).
- Exponential, generalised gamma, chi-square, inverse gamma, inverse
  chi-square, scaled inverse chi-square, normal and Pareto delays with a
  uniform primary also have C++ versions of their log CDFs. A gradient
  in
  [`pcd_cmdstan_model()`](https://primarycensored.epinowcast.org/dev/reference/pcd_cmdstan_model.md)
  is 1.6 times faster for exponential, normal and Pareto delays and 3.2
  to 5.7 times faster for the others. See
  [\#431](https://github.com/epinowcast/primarycensored/issues/431).
- The C++ gradients in the shape of gamma, Weibull and generalised gamma
  delays with a uniform primary are accurate for gamma shapes up to
  about 1e10. See
  [\#500](https://github.com/epinowcast/primarycensored/issues/500).
- The Stan functions `gamma_lcdf_logx()` and `gamma_lcdf_lccdf_logx()`
  have C++ versions with closed-form gradients. Models that call these
  functions, or `gengamma_lcdf()`, use them when compiled with the
  header from
  [`pcd_stan_header()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_header.md).
- The analytical
  [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
  methods for gamma, lognormal, Weibull and generalised gamma delays
  with a uniform primary are faster. They cost less per call and, for 64
  or more points on a lattice such as the one used by
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  and
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md),
  evaluate the delay terms once per distinct point. They also return 1
  for `q = Inf`, where they returned `NaN`, and are accurate far in the
  upper tail and for windows much narrower than the delay. They error
  for missing `q` or invalid `pwindow`, recycle `q`, `pwindow` and
  vector delay parameters element-wise with a warning for uneven
  lengths, and give the delay CDF for zero-width windows. Vector delay
  parameters were previously misaligned when some `q` were not positive.
  See [\#366](https://github.com/epinowcast/primarycensored/issues/366),
  [\#378](https://github.com/epinowcast/primarycensored/issues/378) and
  [\#380](https://github.com/epinowcast/primarycensored/issues/380).
- [`update()`](https://rdrr.io/r/stats/update.html) for `pcens` objects
  has a new `check` argument. `check = FALSE` skips validating the
  parameter names, and
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  uses it for its likelihood evaluations. See
  [\#379](https://github.com/epinowcast/primarycensored/issues/379).
- [`pcd_cmdstan_model()`](https://primarycensored.epinowcast.org/dev/reference/pcd_cmdstan_model.md)
  fits are faster when rows share `pwindow` and truncation points, with
  or without `use_reduce_sum`.
  [`pcd_as_stan_data()`](https://primarycensored.epinowcast.org/dev/reference/pcd_as_stan_data.md)
  groups these rows, and the model computes the CDF once per unique
  delay interval end point in each group. A new overload of the Stan
  function `primarycensored_lpmf()`, taking an array of counts, gives
  the summed log PMF of such a group.
  [`pcd_load_stan_functions()`](https://primarycensored.epinowcast.org/dev/reference/pcd_load_stan_functions.md)
  has a new `overloads` argument to choose which definitions of
  overloaded Stan functions to keep. By default it keeps the first, so
  the functions can be exposed to R with cmdstanr. With
  `dependencies = TRUE` it now also includes functions passed as
  arguments, such as ODE right-hand sides. See
  [\#378](https://github.com/epinowcast/primarycensored/issues/378) and
  [\#421](https://github.com/epinowcast/primarycensored/issues/421).
- `pcd_load_stan_functions(dependencies = TRUE)` and
  [`pcd_stan_function_deps()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_function_deps.md)
  take about 0.1 seconds rather than several, with the same output.
  Packages that build their Stan code with them, such as `epidist`, paid
  this on every call.

### Documentation

- The help for `D` says that it truncates the delay before secondary
  censoring, so the largest recorded delay is below it. See
  [\#236](https://github.com/epinowcast/primarycensored/issues/236).
- A new vignette,
  [`vignette("analytical-gradients")`](https://primarycensored.epinowcast.org/dev/articles/analytical-gradients.md),
  explains with schematics how the C++ versions compute the gradients of
  the analytical solutions, how they are tested, how much faster they
  are, and how to use them in your own Stan code.
- The “Analytic solutions” vignette now covers every primary event
  window and delay with an analytic solution, written as sums of
  transforms of the delay density. See
  [\#375](https://github.com/epinowcast/primarycensored/issues/375).

## primarycensored 1.6.0

CRAN release: 2026-09-25

This release makes
[`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md),
[`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md),
[`new_pcens()`](https://primarycensored.epinowcast.org/dev/reference/new_pcens.md)
and
[`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
substantially faster. The vectorised Stan PMF is also faster for common
delays with a uniform primary. It adds support for zero-width primary
and secondary censoring windows, so exact, single interval censored and
doubly interval censored data can be fitted together, and adds
[`update()`](https://rdrr.io/r/stats/update.html) and
[`pcens_pmf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_pmf.md)
for `pcens` objects. The one breaking change is that
[`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
and
[`pcens_pmf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_pmf.md)
with `swindow = 0` now return a density rather than 0.

### Performance

- [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md),
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md)
  and
  [`new_pcens()`](https://primarycensored.epinowcast.org/dev/reference/new_pcens.md)
  have much lower per-call overhead, with unchanged results. These
  functions and
  [`qprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md)
  look up distribution names once per call. Base R functions listed in
  `pcd_distributions` or `pcd_primary_distributions` are identified by
  comparing them with the registry functions, without deparsing their
  bodies. See
  [\#347](https://github.com/epinowcast/primarycensored/issues/347).
- [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  fits are several times faster, with the same estimates. Each fit
  builds one `pcens` object and updates its parameters with
  [`update()`](https://rdrr.io/r/stats/update.html) for each likelihood
  evaluation. Observations are grouped by their censoring and truncation
  settings once per fit, and the fitted CDF is evaluated per group
  rather than per observation. See
  [\#347](https://github.com/epinowcast/primarycensored/issues/347).
- [`update()`](https://rdrr.io/r/stats/update.html) followed by
  [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
  or
  [`pcens_pmf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_pmf.md)
  is a fast path for evaluating one distribution over many parameter
  sets, such as posterior draws. See
  [\#348](https://github.com/epinowcast/primarycensored/issues/348).
- The vectorised Stan PMF functions
  `primarycensored_sone_lpmf_vectorized()` and
  `primarycensored_sone_pmf_vectorized()` are faster for lognormal,
  gamma, Weibull and generalised gamma delays with a uniform primary and
  an integer `pwindow`. The analytical CDF terms at each integer delay
  are now computed once and shared between neighbouring windows. Values
  are unchanged and gradients match to rounding. See
  [\#101](https://github.com/epinowcast/primarycensored/issues/101) and
  [\#356](https://github.com/epinowcast/primarycensored/issues/356).

### Breaking changes

- [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  and
  [`pcens_pmf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_pmf.md)
  with `swindow = 0` now return the primary event censored density. They
  previously returned 0 without a warning. Code that relied on a zero
  result for `swindow = 0` should drop those rows or use a positive
  `swindow`. See
  [\#345](https://github.com/epinowcast/primarycensored/issues/345).

### New features

- Zero-width censoring windows are now supported. With `pwindow = 0` the
  primary event time is exact and
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md),
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  and
  [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
  use the delay CDF directly, for all delay distributions. With
  `swindow = 0` the secondary event time is exact and
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  and
  [`pcens_pmf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_pmf.md)
  return the primary event censored density rather than a probability.
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  accepts rows with `pwindow = 0` and rows with `left == right`, and
  these can be mixed with interval censored rows in one fit. This
  matches the exact, single interval censored and doubly interval
  censored data used by `coarseDataTools::dic.fit()`. See
  [\#345](https://github.com/epinowcast/primarycensored/issues/345).
- Added an [`update()`](https://rdrr.io/r/stats/update.html) method for
  `pcens` objects. It replaces the delay distribution parameters, and
  optionally `primary_args`, without looking up distributions by name or
  rebuilding the object. This makes it cheaper to evaluate one
  distribution for many parameter sets, such as posterior draws. See
  [\#348](https://github.com/epinowcast/primarycensored/issues/348).
- Added
  [`pcens_pmf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_pmf.md),
  an S3 generic for the primary event censored PMF of a `pcens` object.
  The default method differences
  [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
  and handles `swindow`, `L` and `D` in the same way as
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md).
  See [\#348](https://github.com/epinowcast/primarycensored/issues/348).

### Documentation

- Documented the fields of a `pcens` object in
  [`new_pcens()`](https://primarycensored.epinowcast.org/dev/reference/new_pcens.md).

### Bug fixes

- [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  again accepts parameters held fixed through `fix.arg`, given either as
  a list or as a function of the data. These had failed because fixed
  parameters were missing from the synthetic density’s arguments. Tests
  now also cover fitting gamma with `start = list(shape = , scale = )`.
  See [\#301](https://github.com/epinowcast/primarycensored/issues/301).
- [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md)
  no longer errors when `q` contains `Inf` and the delay has an
  analytical solution. It now returns 1 there. See
  [\#348](https://github.com/epinowcast/primarycensored/issues/348).
- [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md),
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md)
  and
  [`qprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md)
  no longer error for a `dprimary` named by a registry alias, such as
  `add_name_attribute(fn, "uniform")`. They now use the registry primary
  CDF, as
  [`new_pcens()`](https://primarycensored.epinowcast.org/dev/reference/new_pcens.md)
  already did. The check that `dprimary` and `pprimary` refer to the
  same distribution also accepts registry aliases. See
  [\#347](https://github.com/epinowcast/primarycensored/issues/347).

## primarycensored 1.5.2

CRAN release: 2026-09-11

This version adds non-parametric delay distributions, both a direct PMF
over fixed bins (step CDF) and a discrete-time hazard parameterisation,
with support for fitting them via
[`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
and
[`pcd_cmdstan_model()`](https://primarycensored.epinowcast.org/dev/reference/pcd_cmdstan_model.md).

### New features

- Added analytical primary censored CDFs for the generalised gamma delay
  distribution with a uniform primary event, in R and Stan. In R,
  [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
  gains methods for
  [`flexsurv::pgengamma.orig()`](https://chjackson.github.io/flexsurv/reference/GenGamma.orig.html)
  (Stacy parameterisation, always analytical) and
  [`flexsurv::pgengamma()`](https://chjackson.github.io/flexsurv/reference/GenGamma.html)
  (Prentice parameterisation, analytical for `Q > 0` and numeric
  otherwise).
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md)
  and related functions already worked with any `pdist`, including
  these, via numeric integration. In Stan, `dist_lcdf()` now supports
  `dist_id = 5` (generalised gamma, parameters `[shape, scale, k]`)
  through a new `gengamma_lcdf()` function and
  `primarycensored_gengamma_uniform_lcdf()` provides the analytical
  solution used by `primarycensored_lpmf()` and related functions,
  including in
  [`pcd_cmdstan_model()`](https://primarycensored.epinowcast.org/dev/reference/pcd_cmdstan_model.md).
  `flexsurv` has been added to `Suggests`.
- Functions exported by other packages (for example
  [`flexsurv::pgengamma.orig()`](https://chjackson.github.io/flexsurv/reference/GenGamma.orig.html))
  are now identified by name when passed as `pdist` or `dprimary`, so
  analytical solutions are used without needing
  [`add_name_attribute()`](https://primarycensored.epinowcast.org/dev/reference/add_name_attribute.md).
- Added a non-parametric step CDF family.
  [`pdiscretestep()`](https://primarycensored.epinowcast.org/dev/reference/pdiscretestep.md),
  [`ddiscretestep()`](https://primarycensored.epinowcast.org/dev/reference/ddiscretestep.md),
  and
  [`rdiscretestep()`](https://primarycensored.epinowcast.org/dev/reference/rdiscretestep.md)
  represent a delay via a direct PMF over fixed bins, and the
  discrete-time hazard variant
  [`pdiscretehazard()`](https://primarycensored.epinowcast.org/dev/reference/pdiscretehazard.md),
  [`ddiscretehazard()`](https://primarycensored.epinowcast.org/dev/reference/ddiscretehazard.md),
  and
  [`rdiscretehazard()`](https://primarycensored.epinowcast.org/dev/reference/rdiscretehazard.md)
  parameterises the same family via per-bin hazards, with conversion
  utilities
  [`hazards_to_pmf()`](https://primarycensored.epinowcast.org/dev/reference/hazards_to_pmf.md)
  and
  [`pmf_to_hazards()`](https://primarycensored.epinowcast.org/dev/reference/pmf_to_hazards.md).
  See [\#218](https://github.com/epinowcast/primarycensored/issues/218).
- [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  accepts `distr = "discretestep"` and `distr = "discretehazard"`
  through the same code path as parametric distributions, with `K` (the
  number of bins) inferred from `start`. Hazard priors are user-settable
  via `prior = list(...)`.
- Added a second discrete-hazard parameterisation alongside the logit
  random walk. In
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  the `hazard_model` argument picks between `"rw"` (random walk on the
  logit hazards, the default) and `"re"` (IID logit random effects
  around a mean intercept, `logit(h_i) = alpha + sigma * eps_i` with
  `eps_i ~ N(0, 1)`).
- Added
  [`discretehazard_start()`](https://primarycensored.epinowcast.org/dev/reference/discretehazard_start.md)
  for building the named start-value list expected by
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  with `distr = "discretehazard"`.
- Added Stan support for the non-parametric families. `dist_id = 26` is
  the step CDF with the PMF supplied in `params` and `dist_id = 27` the
  step CDF with the hazards supplied in `params`. Both take
  `params = c(boundaries, weights)` of length `2 * K + 1`, so
  `dist_lcdf()` and `primarycensored_lpmf()` evaluate them from `params`
  alone. `dist_id = 28` shares the likelihood of `27` and only differs
  in the prior used by the package model. The primary event censored CDF
  is analytic for the uniform and exponential growth primaries, for any
  bin widths and for boundaries that start below zero.
- The Stan model returned by
  [`pcd_cmdstan_model()`](https://primarycensored.epinowcast.org/dev/reference/pcd_cmdstan_model.md)
  fits the non-parametric families directly: `26` with a Dirichlet prior
  on the PMF, `27` with a Gaussian random walk on the logit hazards and
  `28` with IID logit random effects on the hazards.
  [`pcd_as_stan_data()`](https://primarycensored.epinowcast.org/dev/reference/pcd_as_stan_data.md)
  accepts `dist_options = list(K = ..., boundaries = ...)` to carry the
  bin shape, and the existing `priors` argument carries the prior:
  `priors$scale` is the length-`K` Dirichlet concentration for
  `dist_id = 26`, and `priors$location` / `priors$scale` are length-`2`
  `(mean, sd)` for `alpha` and `log_sigma` for `dist_id = 27` and `28`.
- The `pdist` argument of
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md),
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md),
  and
  [`qprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md)
  now accepts a character string, looked up via the `pcd_distributions`
  registry; passing a function still works as before.
- `pprimary` is now a user-facing argument on
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md),
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md),
  [`qprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md),
  and
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md).
  It accepts either a function or a character string naming a primary
  distribution in `pcd_primary_distributions`. When omitted, the primary
  CDF is looked up automatically from the registry using the `"name"`
  attribute of `dprimary`. Supplying both `dprimary` and `pprimary` with
  inconsistent names (e.g. `dunif` + `pexpgrowth`) now errors clearly.
- Soft-deprecated `dprimary_args` in favour of `primary_args` on
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md),
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md),
  [`qprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md),
  [`new_pcens()`](https://primarycensored.epinowcast.org/dev/reference/new_pcens.md),
  and
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md).
  The new name reflects that the arguments are passed to both `dprimary`
  and the matching primary CDF. The deprecation uses
  [`lifecycle::deprecate_soft()`](https://lifecycle.r-lib.org/reference/deprecate_soft.html),
  so a warning is shown for direct use and during package tests, and
  calls from other packages keep working quietly.
- Primary censored CDF dispatch now follows a two-layer S3 chain on
  `pcens` objects: a specific method for a (delay, primary) pair is
  tried first, then a delay-only general method, then a numerical
  default. The analytic primary convolution path now works for any
  primary with a known CDF, with the primary CDF plumbed through
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md),
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md),
  and
  [`qprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md)
  via the `pprimary` argument.
- [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  and
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  now accept observations whose secondary censoring interval straddles
  `D` (`left < D <= right`). The upper endpoint is internally clipped to
  `D` and the likelihood becomes
  `P(X in [left, min(right, D)] | L <= X <= D)`. This is a no-op when
  `right <= D` and removes the need to pad `D` when fitting
  non-parametric delays whose support reaches `D`. Observations with
  `left >= D` are still rejected because under truncation at `D` no
  event with latent value `>= D` is observable. See
  [\#312](https://github.com/epinowcast/primarycensored/issues/312).
- Added vignette `fitting-nonparametric-delays` demonstrating end-to-end
  non-parametric delay estimation.
- [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md),
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  and
  [`qprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md)
  gain a `check` argument. It defaults to `TRUE`, which keeps the
  existing validation of `pdist` via
  [`check_pdist()`](https://primarycensored.epinowcast.org/dev/reference/check_pdist.md)
  and `dprimary` via
  [`check_dprimary()`](https://primarycensored.epinowcast.org/dev/reference/check_dprimary.md).
  Setting `check = FALSE` skips both, for callers that have already
  validated their functions. Because
  [`check_pdist()`](https://primarycensored.epinowcast.org/dev/reference/check_pdist.md)
  evaluates `pdist` at four points drawn with
  [`runif()`](https://rdrr.io/r/stats/Uniform.html), skipping it also
  leaves the random number stream untouched, so seeded code no longer
  depends on how many times these functions were called. `check` follows
  `...` so it must be given by its full name and cannot capture an
  argument intended for `pdist`. See
  [\#330](https://github.com/epinowcast/primarycensored/issues/330).
- [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  gains a matching `check` argument.

### Documentation

- Added the generalised gamma derivation to the “Analytic solutions”
  vignette. The gamma and Weibull solutions are recovered as special
  cases.

### Bug fixes

- Fixed a `NaN` gradient in the Stan `primarycensored_lcdf()` deep in
  the lower tail of a narrow lognormal delay. `lognormal_lcdf()`
  underflows to `-inf` once the standardised value falls below about
  -38.6, and its autodiff partial is then `0 / 0`. Stan’s reverse pass
  chains that `NaN` into `mu` and `sigma` even where the term carries
  zero weight, so the log density came back finite while the gradient
  did not. Models that evaluate the delay on a grid starting at zero
  reached this as soon as a proposal was narrow, and saw only
  `Gradient evaluated at the initial value is not finite`. Affected
  terms are now dropped before the underflowing call, in both the
  analytic uniform primary solution and the ODE path. Where the density
  really is zero the result is reported as `log(0)`. See
  [\#333](https://github.com/epinowcast/primarycensored/issues/333).
- Validation no longer runs more than once per call.
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  validated four times, once directly and once inside each of its three
  internal
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md)
  calls. Inside
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  validation ran once per observation per likelihood evaluation, so a
  100 row fit validated several hundred times. It now runs once per fit.

## primarycensored 1.5.1

CRAN release: 2026-06-15

This patch release fixes a performance regression introduced in 1.5.0
that slowed the Stan likelihood for positive-support delays.

### Bug fixes

- Fixed a performance regression in the Stan `primarycensored_lpmf` and
  `primarycensored_lcdf` functions for positive-support delays. After
  the lower-truncation guard was relaxed in 1.5.0 to support negative
  `L`, every likelihood evaluation for positive-support delays entered a
  truncation-normalisation block that cancels to a no-op but still adds
  gradient calculations (an `exp`/`log_diff_exp` per call), giving a
  roughly 30% slowdown on the likelihood block. The guard now skips this
  block unless there is a finite `D`, a strictly positive `L`, or a
  finite `L` on a real-support distribution, restoring 1.4.0 performance
  without changing results or losing the negative-support behaviour.
  Thanks to [@sbfnk](https://github.com/sbfnk) for reporting
  ([\#323](https://github.com/epinowcast/primarycensored/issues/323)).

## primarycensored 1.5.0

CRAN release: 2026-06-04

This minor release extends the `L` (lower truncation) parameter to
accept negative and `-Inf` values in both the R and Stan code, letting
delay distributions with support below zero (e.g. normal, logistic,
Cauchy, Gumbel) be used with primary censoring and fitted via
[`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
and
[`pcd_cmdstan_model()`](https://primarycensored.epinowcast.org/dev/reference/pcd_cmdstan_model.md).
The default value of `L` has changed from `0` to `-Inf`, which leaves
results unchanged for distributions with non-negative support
(e.g. lognormal, gamma, Weibull). It also fixes a normalisation bug in
the exponential growth primary distribution and rewrites the analytical
CDFs in a CDF-direct form, dropping the `pracma` dependency.

### Breaking changes

- The default value of `L` in
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md),
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md),
  [`qprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md),
  [`rprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/rprimarycensored.md),
  and
  [`pcens_quantile()`](https://primarycensored.epinowcast.org/dev/reference/pcens_quantile.md)
  has changed from `0` to `-Inf`.
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  now treats a missing `L` column as `L = -Inf` to match. For delay
  distributions with support on the non-negative reals (e.g. lognormal,
  gamma, Weibull) `F_cens(0) = 0`, so the new default leaves results
  unchanged. Callers that relied on the implicit left truncation at `0`
  (for example to truncate signed-support delays such as `pnorm`) must
  now pass `L = 0` explicitly (or add an `L` column in
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)).
  ([\#267](https://github.com/epinowcast/primarycensored/issues/267))

### New features

- `L` may now be negative or `-Inf` in
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md),
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md),
  [`qprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md),
  and
  [`rprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/rprimarycensored.md).
  This lets delay distributions with support below zero (e.g. normal,
  logistic, Cauchy) be used with primary censoring. `L = -Inf` is the
  sentinel for “no left truncation”; any finite `L` left-truncates the
  distribution at `L`.
  ([\#267](https://github.com/epinowcast/primarycensored/issues/267))
- The Stan functions and
  [`pcd_as_stan_data()`](https://primarycensored.epinowcast.org/dev/reference/pcd_as_stan_data.md)
  mirror the R-side handling of `L`: negative and `-Inf` values are
  accepted, and a missing `start_relative_obs_time` column defaults to
  `-Inf`.
  [`pcd_cmdstan_model()`](https://primarycensored.epinowcast.org/dev/reference/pcd_cmdstan_model.md)
  now accepts negative observed delays and fully-negative truncation
  windows, letting distributions with support on the reals
  (e.g. logistic, Cauchy, Gumbel) be fitted.
  ([\#313](https://github.com/epinowcast/primarycensored/issues/313))
- The `dist_id` upper bound in `pcens_model.stan` has been raised from
  `17` to `25`, exposing every delay distribution that `dist_lcdf`
  already dispatches (Normal, Double Exponential, Pareto, scaled inverse
  chi-square, Student’s t, Uniform, von Mises) through
  [`pcd_cmdstan_model()`](https://primarycensored.epinowcast.org/dev/reference/pcd_cmdstan_model.md).
  ([\#314](https://github.com/epinowcast/primarycensored/issues/314))

### Documentation

- Added a CDF-direct form of the primary-censored analytic solutions to
  the “Why it works” and “Analytic solutions” vignettes alongside the
  existing survival-function form.
- Added a “Fitting delay distributions with negative support” vignette
  that walks through estimating a logistic-distributed serial interval
  with both
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  and
  [`pcd_cmdstan_model()`](https://primarycensored.epinowcast.org/dev/reference/pcd_cmdstan_model.md)
  from doubly-censored, right-truncated samples that include negative
  observed delays.

### Bug fixes

- Fixed incorrect normalisation in
  [`dexpgrowth()`](https://primarycensored.epinowcast.org/dev/reference/expgrowth.md),
  [`pexpgrowth()`](https://primarycensored.epinowcast.org/dev/reference/expgrowth.md),
  and their Stan equivalents (`expgrowth_pdf`, `expgrowth_lpdf`,
  `expgrowth_cdf`, `expgrowth_rng`) when `min` is non-zero. The PDF and
  CDF formulas contained a stray `exp(-r * min)` factor from using
  `exp(r * (x - min))` instead of `exp(r * x)`. The Stan RNG had a
  compensating `xmin +` offset. The bug did not affect results when
  `min = 0` (the default and only value used within the package’s
  primary censoring functions). Thanks to
  [@TimTaylor](https://github.com/TimTaylor) for reporting
  ([\#290](https://github.com/epinowcast/primarycensored/issues/290)).

### Internal

- Rewrote the analytical primary-censored CDFs (Gamma, Log-Normal,
  Weibull with uniform primary) in R and Stan to use a CDF-direct
  algebraic form, \\F\_{S\_+}(d) = \[d F_T(d) - q F_T(q) - E(\tilde
  F(d) - \tilde F(q))\]/w_P\\. In Stan this unifies the `q = 0` and
  `q > 0` code paths (single algebraic expression, better for NUTS), the
  outer `log_diff_exp` ordering is now mathematically guaranteed, and
  the Gamma case uses the incomplete-gamma recursion \\P(k{+}1, y) =
  P(k, y) - y^k e^{-y}/\Gamma(k{+}1)\\ to halve `gamma_lcdf`
  evaluations. Behaviour and tests are unchanged.
- Replaced `pracma::gammainc` with
  [`stats::pgamma`](https://rdrr.io/r/stats/GammaDist.html) in the
  Weibull `g()` helper, dropping the `pracma` dependency. The previous
  `pwindow > 3` fallback to numeric integration (and the internal
  overflow guard) is no longer needed — the base R implementation is
  stable across the full parameter range. Closes
  [\#127](https://github.com/epinowcast/primarycensored/issues/127).

## primarycensored 1.4.0

CRAN release: 2026-03-06

This major release adds left-truncation support via the `L` parameter,
enabling distributions to be truncated over `[L, D]` rather than just
`[0, D]`. It also removes deprecated functionality that was
soft-deprecated in version 1.1.0 and removes the `lifecycle` and `rlang`
packages from dependencies.

### Breaking changes

- Removed deprecated `pdist_name` and `dprimary_name` arguments from
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md),
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md),
  [`new_pcens()`](https://primarycensored.epinowcast.org/dev/reference/new_pcens.md),
  and
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md).
  Use
  [`add_name_attribute()`](https://primarycensored.epinowcast.org/dev/reference/add_name_attribute.md)
  on the `pdist` and `dprimary` functions instead to enable analytical
  solutions.
- Removed deprecated support for passing numeric values to the `pwindow`
  and `D` arguments in
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md).
  These must now be column names in `censdata`.
- Removed `lifecycle` and `rlang` packages from dependencies.
- R functions now include an `L` parameter before `D` in their
  signatures. If you were using positional arguments for `D` (e.g.,
  `pprimarycensored(x, pdist, pwindow, 10)`), you must now use named
  arguments (e.g., `pprimarycensored(x, pdist, pwindow, D = 10)`). The
  affected functions are
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md),
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md),
  [`rprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/rprimarycensored.md),
  and
  [`qprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md).
  ([\#63](https://github.com/epinowcast/primarycensored/issues/63))
- Stan functions now include an `L` parameter for lower truncation,
  placed before `D`. This affects `primarycensored_lpmf`,
  `primarycensored_lcdf`, `primarycensored_cdf`, `primarycensored_pmf`,
  and all vectorized variants. Update your Stan code to include the new
  parameter:
  `primarycensored_lpmf(d | dist_id, params, pwindow, d_upper, L, D, primary_id, primary_params)`.
  ([\#63](https://github.com/epinowcast/primarycensored/issues/63))

### New features

- Added `dependencies` argument to
  [`pcd_load_stan_functions()`](https://primarycensored.epinowcast.org/dev/reference/pcd_load_stan_functions.md)
  that automatically resolves and includes all functions that the
  requested functions depend on. When `TRUE`, dependencies are included
  in topological order (dependencies before functions that use them).
  ([\#171](https://github.com/epinowcast/primarycensored/issues/171))
- Added
  [`pcd_stan_function_deps()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_function_deps.md)
  to query the dependency graph of Stan functions, returning all
  dependencies for a given function in topological order.
  ([\#171](https://github.com/epinowcast/primarycensored/issues/171))
- Added 8 distributions to `pcd_distributions` that were previously only
  available in Stan: normal, inverse chi-square, double exponential,
  pareto, scaled inverse chi-square, student t, uniform, and von Mises
  (IDs 18–25). These are now accessible via
  [`pcd_stan_dist_id()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_dist_id.md).
  ([\#277](https://github.com/epinowcast/primarycensored/issues/277))
- Added left-truncation support via the `L` parameter to all primary
  censored distribution functions
  ([`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md),
  [`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md),
  [`rprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/rprimarycensored.md),
  [`qprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md))
  and Stan functions. The `L` parameter specifies the minimum delay
  (lower truncation point), enabling distributions to be truncated over
  `[L, D]` rather than just `[0, D]`. This is useful for generation
  intervals and other settings where delays below a threshold cannot
  occur. Defaults to `L = 0` for backward compatibility.
  ([\#63](https://github.com/epinowcast/primarycensored/issues/63))

### Bug fixes

- Fixed `expgrowth_lpdf` Stan function to support negative growth rates.
  Previously, `log(r)` returned NaN for `r < 0`. Now uses `log(abs(r))`
  and `log(abs(...))` for the denominator.
  ([\#276](https://github.com/epinowcast/primarycensored/issues/276))
- Fixed Stan `dist_lcdf` distribution ID mapping to match R’s
  `pcd_distributions` table. Previously, most distribution IDs were
  mismatched between R and Stan (e.g. `pcd_stan_dist_id("weibull")`
  returned 3 but Stan’s `dist_lcdf` used ID 3 for the Normal
  distribution). Only lognormal (1), gamma (2), and exponential (4) were
  correct. This affected the ODE numerical integration path for all
  mismatched distributions.
  ([\#277](https://github.com/epinowcast/primarycensored/issues/277))
- Renamed `min` and `max` parameters to `xmin` and `xmax` in Stan
  functions (`expgrowth_pdf`, `expgrowth_lpdf`, `expgrowth_cdf`,
  `expgrowth_lcdf`, `expgrowth_rng`, `primary_lpdf`) to avoid conflicts
  with Stan built-in functions. CmdStan 2.38.0 now strictly enforces
  reserved keyword restrictions when exposing Stan functions to R.
  ([\#258](https://github.com/epinowcast/primarycensored/issues/258))

### Documentation

- Updated vignette titles and section headers to use sentence case
  consistently.
  ([\#273](https://github.com/epinowcast/primarycensored/issues/273))

## primarycensored 1.3.0

CRAN release: 2025-12-01

This minor release improves documentation for
[`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
and adds learning objective sections to vignettes. It also fixes
floating-point precision issues in
[`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
and adds bounds checking to CDF methods.

### Documentation

- Improved documentation for
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md):
  - Expanded function description to explain primary censoring,
    secondary censoring, and truncation.
  - Added detailed `@details` sections explaining how distribution names
    are resolved (e.g., `"gamma"` uses
    [`dgamma()`](https://rdrr.io/r/stats/GammaDist.html) and
    [`pgamma()`](https://rdrr.io/r/stats/GammaDist.html)), and what the
    function does internally.
  - Enhanced `distr` parameter documentation with examples and guidance
    on custom distributions.
- Added “What you will learn” and “How you might adapt this vignette”
  sections to both the fitdistrplus and Stan fitting vignettes to help
  users understand learning objectives and adapt the examples for their
  own data.

### Package

- Added tests to verify that
  [`pcd_as_stan_data()`](https://primarycensored.epinowcast.org/dev/reference/pcd_as_stan_data.md)
  and
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  correctly handle data frames with additional columns beyond those
  required.
  ([\#213](https://github.com/epinowcast/primarycensored/issues/213))

### Bug fixes

- Fixed an issue where
  [`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md)
  could return very small negative values (e.g., -2.2e-16) due to
  floating-point precision when computing PMF as CDF differences. PMF
  values are now clamped to be non-negative.
  ([\#238](https://github.com/epinowcast/primarycensored/issues/238))
- Added bounds checking to all
  [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
  methods to ensure CDF values are always in \[0, 1\], complementing the
  existing upper bound check with a lower bound check.

## primarycensored 1.2.0

CRAN release: 2025-06-09

This minor release adds quantile functions for primary censored
distributions and enhances the
[`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
function to support varying primary censoring windows and truncation
times. The release also improves documentation, particularly the Stan
reference, making it easier for users to navigate and work with the Stan
code.

### Package

- Added new functions to compute quantiles of the primary censored
  distribution:
  - [`pcens_quantile()`](https://primarycensored.epinowcast.org/dev/reference/pcens_quantile.md):
    Core implementation using numerical optimisation to find quantiles
    by inverting the CDF. The implementation allows for analytical
    solutions to be added in future versions using the same interface as
    [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md).
  - [`qpcens()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md)
    and
    [`qprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md):
    Convenient wrapper functions that provide alternative interfaces to
    [`pcens_quantile()`](https://primarycensored.epinowcast.org/dev/reference/pcens_quantile.md).
- Added support to
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  to allow for varying primary censoring windows and truncation times.
  As part of this refactor the interface has also been improved to allow
  for more flexible data input.

### Documentation

- Removed authorship from vignettes.
- Updated the `fitdistrplus` vignette to use more complex data where the
  relative observation time is not constant. Also removed the note that
  the
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  function is limited to a single primary censoring windows and
  truncation time as this is no longer the case.
- The [Stan Reference](https://primarycensored.epinowcast.org/stan/) has
  been enhanced to make it easier to navigate the Stan code.

## primarycensored 1.1.0

CRAN release: 2025-02-10

This minor release improves the documentation and the internal system
used to automatically discover analytical solutions. It also adds
lookups for supported supported distributions and tooling for working
with these lookups. This makes it easier for package developers using
`primarycensored` and also makes it easier to work with the Stan
likelihood functions by improving the discoverability of the
distribution functions. Minor bugs were also fixed.

### Package

- Updated the CI so that stan code is also tested on Windows and Mac.
  This is to ensure that the stan code is compatible with these
  platforms and in response to a CI bug in `epidist`.
- Revised approach to automatic discovery of distribution functions.
  This soft deprecates the `pdist_name` and `dprimary_name` arguments
  throughout. Users wishing to pass distribution names (i.e. to
  potentially leverage analytical solutions) are advised to use the
  newly introduced
  [`add_name_attribute()`](https://primarycensored.epinowcast.org/dev/reference/add_name_attribute.md)
  function. Adds transient dependency on `lifecycle` and `rlang`
  packages. See
  [\#188](https://github.com/epinowcast/primarycensored/issues/188) by
  [@pearsonca](https://github.com/pearsonca).
- Added
  [`pcd_stan_dist_id()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_dist_id.md)
  to allow for discovery of distribution IDs for Stan models.
- Added
  [`pcd_dist_name()`](https://primarycensored.epinowcast.org/dev/reference/pcd_dist_name.md)
  to allow for discovery of distribution names for R functions as needed
  for
  [`add_name_attribute()`](https://primarycensored.epinowcast.org/dev/reference/add_name_attribute.md).
- Added documentation to suggest the use of `methods(pcens_cdf)` to find
  analytical solutions.
- Added new data sets `pcd_distributions` and
  `pcd_primary_distributions` to document the distributions supported by
  `primarycensored`.

### Documentation

- Added a CRAN downloads badge to the README.
- Corrected how to specify an empty array in the docs of
  `primarycensored_lcdf()`.
- All documentation was reviewed and updated to enhance readability and
  clarity.

### Bug fixes

- Added a missing `@family` tag to the `pcens` functions. This omission
  resulted in the Weibull analytical solution not being visible in the
  package documentation.
- Added precalculation of vector sizes to the `primarycensored_cdf()`
  stan function, avoiding errors on some platforms due to narrowing
  conversions in aggregate initialisation.
- Changed `D` to be of type real in `pcens_model.stan` in order to
  support infinite `relative_obs_time`.
- Switched to using `num_elements()` over `size()` in all stan code to
  resolve compilation issues on some platforms as reported by
  [@sbfnk](https://github.com/sbfnk).

## primarycensored 1.0.0

CRAN release: 2024-10-28

This is the first major release of `primarycensored` and has been
submitted to CRAN.

### Package

- Fix internal package misspelling of `primary_lpdf`.
- Move to “stable” lifecycle status.
- Added `rhub` checks to the `Github Actions` workflow.
- Added `dependencies: "hard"` to the `R-CMD-check` workflow to ensure
  checks pass without optional dependencies.
- Improved handling of examples that use optional dependencies.
- Check all URLs for redirects.
- Ensure that all functions have documented return values.

## primarycensored 0.6.0

This release renames the package to `primarycensored` from
`primarycensoredist` and also renames many of the functions to remove
the `dist` in their name. This was done to make the package name and the
functions more consistent and to remove the need to use the `dist`
suffix. It also aligns it with the new `PrimaryCensored.jl` package in
our [Julia ecosystem](https://github.com/Epiaware).

Aside from name changes, this release also adds an analytical solution
for the weibull distribution with uniform primary censoring, removes the
need to assign functions to the global environment for
[`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
by using `withr`, and adds a
[`check_truncation()`](https://primarycensored.epinowcast.org/dev/reference/check_truncation.md)
function to check if the truncation time is larger than the maximum
observed delay. This is used in
[`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
and
[`pcd_as_stan_data()`](https://primarycensored.epinowcast.org/dev/reference/pcd_as_stan_data.md)
to ensure that the truncation time is appropriate to maximise
computational efficiency.

### Package

- Removed the need to assign functions to the global environment for
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  by using `withr`.
- Added a
  [`check_truncation()`](https://primarycensored.epinowcast.org/dev/reference/check_truncation.md)
  function to check if the truncation time is larger than the maximum
  observed delay. This is used in
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  and
  [`pcd_as_stan_data()`](https://primarycensored.epinowcast.org/dev/reference/pcd_as_stan_data.md)
  to ensure that the truncation time is appropriate to maximise
  computational efficiency.
- `pcd_as_cmdstan_data()` has been renamed to
  [`pcd_as_stan_data()`](https://primarycensored.epinowcast.org/dev/reference/pcd_as_stan_data.md)
  to better reflect that it is used for `Stan` models in general rather
  than just the `CmdStan` models.
- The stan code has been refactored into a folder of functions within
  the current `stan` folder and the `stan` model has been moved into the
  `stan` folder. All paths to the stan code have been updated to reflect
  this.
- Added R and stan implementations of the primary censored cdf for the
  weibull distribution with uniform primary censoring.
- The package has been renamed to `primarycensored` as have all
  functions that use “dist” in their name.

### Documentation

- Simplified the “Analytic solutions” vignette by removing verbose
  derivation details.
- Added links between vignettes to make it easier to navigate the
  documentation.
- Added explicit usage of `pdist`, `dprimary`, `rdist`, and `rprimary`
  arguments in the getting started vignette to make it easier to link to
  mathematical details.
- Fixed error in “Analytic solutions” vignette where the Weibull density
  was not being treated as zero for negative delays.
- Split “Why it works” vignette into two separate vignettes, “Why it
  works” and “Analytic solutions for censored delay distributions”.

## primarycensored 0.5.0

This release adds a new `{touchstone}` based benchmark suite to the
package. It also adds a new “How it works” vignette which aims to give
the reader more details into how the primary censored distributions
work.

As part of the “How it works” we
([@SamuelBrand1](https://github.com/SamuelBrand1)) found analytical
solutions for the gamma, lognormal, and weibull distributions with
uniform primary censoring. These are now implemented for the lognormal
and gamma distributions in the `R` and `stan` code providing significant
speedups to the fitting process (~10-20 times faster). The Weibull will
be added in the next release.

### Package

- Add `{touchstone}` based benchmarks for benchmarking R utility
  functions, and fitting the `stan` and `fitdistplus` models.
- Added a “How it works” vignette.
- Added R infrastructure for analytical solutions via the
  `primarycensored` S3 class.
- Added Weibull analytical solution to “How it works” vignette.
- Added analytical solutions for the gamma and lognormal distributions
  with uniform primary censoring to both the `R` and `stan` code.
- Added numerical protection to ensure that CDFs for delays greater than
  the maximum truncation are exactly 1.

## primarycensored 0.4.0

In this release, we have added a new package `stan` model for fitting
distributions using the `cmdstanr` package. We have also added a new
function
[`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
to allow for fitting of double censored and truncated data using the
`fitdistrplus` package. As well as these functionality improvements this
release focuses on improving the stability of the `stan` model and
improving the speed of the `primarycensored_ode` function.

### Package

- Added a new function
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md)
  to allow for fitting of double censored and truncated data using the
  `fitdistrplus` package.
- Added low level tests for the Stan `primarycensored_ode` function.
- Rephrased the stan code to use a ODE solver rather than a numerical
  integration method. This allows for much faster and more stable
  computation of the likelihood
- Added a `CmdStan` model for fitting distributions using the `cmdstanr`
  package.
- Added helpers functions for working with the new `CmdStan` model and
  added an example to the vignette.
- Added parameter recovery tests for the new `CmdStan` model which tests
  the `primarycensored_lpmf` function when used with NUTS based fitting.

## primarycensored 0.3.0

This release fixes and improves truncation handling across the code
base. It also adds a new vignette showcasing how to use the
`primarycensored` and `fitdistrplus` packages together to fit
distributions.

### Package

- Updated the approach to truncation to be outside the primary censored
  distribution integral.
- Improved tests that compare random sampling and probability
  mass/density functions between R and Stan.
- Improved cross-testing between R and Stan implementations of the
  primary censored distributions.
- Worked on improving the stability of the `primarycensored_lpmf` when
  used for NUTS based fitting (i.e. in Stan).

### Documentation

- @athowes improved the getting started vignette by catching a few
  grammar errors and simplifying language.
- Added a new vignette showcasing how to use the `primarycensored` and
  `fitdistrplus` packages together to fit distributions.

## primarycensored 0.2.0

This release puts in place initial documentation and vignettes. It also
includes a new primary censored distribution interface to allow for
non-secondary event censored distributions. Development of this release
as identified some numerical issues in the gradient evaluations for the
primary censored distributions which may lead to breaking interface
changes in `0.3.0` for the Stan code.

### Package

- Added support for `swindow = 0` to `rprimarycensored` to allow for
  non-secondary event censored distributions.
- Adapted `rprimarycensored` so that truncation is based on the primary
  censored distribution before secondary events are censored. This
  better matches the generative process.
- Added a new Stan interface tool to enable finding which files
  functions are implemented in the Stan code.

### Documentation

- Added a getting started vignette.
- Added a vignette showcasing how to use the package Stan code with
  `cmdstanr`.
- Added a vignette showcasing how to fit distributions using the
  `cmdstanr` package.

## primarycensored 0.1.0

This is the initial `primarycensored` release and includes R and stan
tools for dealing with potentially truncated primary event censored
delay distributions. We expect all current features to work but the UI
may change as the package matures over the next few versions.

### Package

- Added package skeleton.
- Added checking input functions.
- Added stan functions for primary censored and truncated distributions.
- Added R functions for primary censored and truncated distributions.
- Add R function to facilitate working with the Stan code.
- Added tests for primary censored and truncated distributions.
- Added tests to compare R and Stan implementations.
- Added tests for the R functions that facilitate working with the Stan
  code.
- Resolved R CMD check errors, warnings and notes.
- Added a hexsticker.
- Added vignette skeletons in preparation for `0.2.0` release.
