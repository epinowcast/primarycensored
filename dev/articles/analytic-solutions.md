# Analytic solutions for censored delay distributions

## 1 Introduction

### 1.1 What are we going to do in this vignette

In this vignette, we’ll derive the analytic solutions for primary event
censored delay distributions for a range of commonly used windows and
delays.

1.  Set out the notation.
2.  Show how each solution reduces to truncated exponential-moment
    transforms of the delay density.
3.  Derive the result for the exponentially tilted, uniform, truncated
    logistic and truncated Gumbel windows.
4.  Give the transform for each delay family.
5.  List which pairs of window and delay the package solves
    analytically.

### 1.2 Background

For a non-uniform primary event window each analytic solution for a
continuous delay in the package writes the primary event censored
distribution function as a weighted sum of truncated exponential-moment
transforms of the delay density, as set out in the transform
paper^(\[[1](#ref-TransformInPress)\]). The uniform window is the limit
of this sum as the tilt goes to zero, and needs only the delay CDF and
its partial moment. Where no tractable form applies the package
integrates numerically. In R it uses
[`pcens_cdf.default()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.default.md)
and in Stan an ODE solver, or for some pairs a numerical method specific
to the pair.

[`vignette("why-it-works")`](https://primarycensored.epinowcast.org/dev/articles/why-it-works.md)
derives the uniform window case directly from the censored delay model.
The double interval censored model is in Brand et
al.^(\[[2](#ref-BrandInPrepPrimaryCensored)\]).

## 2 Notation

| Symbol | Meaning | In the package |
|:---|:---|:---|
| \\F\_{\mathrm{IP}}\\, \\f\_{\mathrm{IP}}\\ | CDF and density of the delay | `pdist` and its arguments |
| \\w\\, \\w_P\\ | width of the primary event window | `pwindow` |
| \\z \in \[0, w\]\\ | primary event time, measured from the window start |  |
| \\q\\ | evaluation time, measured from the window start | `q` of [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md) |
| \\f\_{\mathrm{win}}(z; w)\\ | density of the primary event time in the window | `dprimary` and `primary_args` |
| \\H_w(z)\\ | CDF of the primary event time in the window | `pprimary` |
| \\F\_{\mathrm{cens}}(q; w)\\ | primary event censored CDF | [`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md) |
| \\\rho\\ | exponential tilt of the window | `r` of [`dexpgrowth()`](https://primarycensored.epinowcast.org/dev/reference/expgrowth.md) |

The general results write the width as \\w\\ and the window sections
write it as \\w_P\\. The window sections add the window parameters to
\\f\_{\mathrm{win}}\\, for example \\f\_{\mathrm{win}}(z; w_P, \rho)\\.
The subscript IP stands for incubation period. \\F\_{\mathrm{IP}}\\ may
be any delay. A delay on the non-negative reals has
\\F\_{\mathrm{IP}}(x) = f\_{\mathrm{IP}}(x) = 0\\ for \\x \< 0\\. The
normal delay has support on the reals. For the normal delay the
integrals over the delay \\u\\ in equations [(3.3)](#eq:kernel),
[(3.4)](#eq:transform), [(3.7)](#eq:partial-moment) and [(3.8)](#eq:kn)
have lower limit \\-\infty\\ instead of 0. \\F\_{\mathrm{IP}}(q - w)\\
is then not zero for \\q \< w\\.

## 3 The transform reduction

The primary event censored CDF is

\\ F\_{\mathrm{cens}}(q; w) = \int_0^w F\_{\mathrm{IP}}(q - z)
f\_{\mathrm{win}}(z; w)\\dz. \tag{3.1} \\

Let

\\ H_w(z) = \int_0^z f\_{\mathrm{win}}(s; w)\\ds, \tag{3.2} \\

with \\H_w(z) = 0\\ for \\z \leq 0\\ and \\H_w(z) = 1\\ for \\z \geq
w\\. Exchanging the order of integration in equation [(3.1)](#eq:cens)
gives

\\ F\_{\mathrm{cens}}(q; w) = \int_0^q H_w(q - u)
f\_{\mathrm{IP}}(u)\\du. \tag{3.3} \\

The truncated exponential-moment transform of the delay density is

\\ T_f(\xi; \tau) = \int_0^\tau e^{\xi u} f\_{\mathrm{IP}}(u)\\du,
\tag{3.4} \\

with \\T_f(\xi; \tau) = 0\\ for \\\tau \leq 0\\ when the delay is
non-negative. The delay CDF is \\F\_{\mathrm{IP}}(\tau) = T_f(0;
\tau)\\. Suppose the reversed kernel \\H_w(q - u)\\ has the expansion

\\ H_w(q - u) = \sum_k a_k(q, w) e^{\xi_k u} \tag{3.5} \\

for every \\u\\ in the support of the delay up to \\q\\. Substituting it
into equation [(3.3)](#eq:kernel) gives

\\ F\_{\mathrm{cens}}(q; w) = \sum_k a_k(q, w) T_f(\xi_k; q). \tag{3.6}
\\

The window fixes the coefficients \\a_k(q, w)\\ and the tilts \\\xi_k\\.
The delay fixes whether \\T_f\\ is tractable at those tilts.

The reversed kernel is 1 for \\u \leq q - w\\. This saturated part
contributes \\F\_{\mathrm{IP}}(q - w)\\. The expansion is then needed
only on \\\[q - w, q\]\\, and it may differ between parts of that
interval. Each result below for the exponentially tilted, logistic and
Gumbel windows has the form \\F\_{\mathrm{IP}}(q - w)\\ plus weighted
differences \\T_f(\xi_k; \tau^+) - T_f(\xi_k; \tau^-)\\. The endpoints
\\\tau^\pm\\ are \\q\\ and \\q - w\\, and for the logistic window also a
split point \\u^\star\\.

The uniform window uses the partial moment

\\ M(\tau) = \left. \frac{\partial T_f(\xi; \tau)}{\partial \xi}
\right\|\_{\xi = 0} = \int_0^\tau u f\_{\mathrm{IP}}(u)\\du \tag{3.7} \\

and, for \\n \geq 1\\,

\\ K_n(t) = \int_0^t (t - u)^n f\_{\mathrm{IP}}(u)\\du. \tag{3.8} \\

\\K_1(t)\\ is the integral of \\F\_{\mathrm{IP}}\\ up to \\t\\, and

\\ K_1(t) = t\\T_f(0; t) - M(t). \tag{3.9} \\

## 4 Primary event windows

| Window | R primary | Stan primary id | \\f\_{\mathrm{win}}\\ | Tilts \\\xi_k\\ | Result |
|:---|:---|:---|:---|:---|:---|
| Uniform | `dunif` | 1 | \\1 / w_P\\ | none, uses \\M\\ | [(4.2)](#eq:uniform) |
| Exponential tilt | [`dexpgrowth()`](https://primarycensored.epinowcast.org/dev/reference/expgrowth.md), `r` \\= \rho\\ | 2 | \\\rho e^{\rho z} / (e^{\rho w_P} - 1)\\ | \\0\\ and \\-\rho\\ | [(4.1)](#eq:exptilt) |
| Truncated logistic | [`dtlogis()`](https://primarycensored.epinowcast.org/dev/reference/tlogis.md), `location` \\= m\\, `scale` \\= s\\ | 3 | \\L'(z) / D_L\\ | \\n / s\\ for \\n \geq 0\\, \\-n / s\\ for \\n \geq 1\\ | [(4.3)](#eq:logistic-left) to [(4.5)](#eq:logistic-split) |
| Truncated Gumbel | [`dtgumbel()`](https://primarycensored.epinowcast.org/dev/reference/tgumbel.md), `mu` \\= \mu_G\\, `beta` \\= \beta\\ | 4 | \\G'(z) / D_G\\ | \\n / \beta\\ for \\n \geq 0\\ | [(4.6)](#eq:gumbel) |

### 4.1 Exponentially tilted window

The window density is \\f\_{\mathrm{win}}(z; w_P, \rho) = \rho e^{\rho
z} / (e^{\rho w_P} - 1)\\ and the window CDF is

\\ H\_{\rho, w_P}(z) = \frac{e^{\rho z} - 1}{e^{\rho w_P} - 1}, \qquad 0
\leq z \leq w_P. \\

A tilt \\\rho \> 0\\ places more mass late in the window, as for a
growing primary event
process^(\[[3](#ref-Park2024),[4](#ref-Zhao2021BETS)\]). A tilt \\\rho
\< 0\\ places more mass early in the window. Let \\J\_\rho(x) =
T_f(-\rho; x)\\. The CDF is

\\ F\_\rho(q; w_P) = F\_{\mathrm{IP}}(q - w_P) + \frac{e^{\rho q}
\\J\_\rho(q) - J\_\rho(q - w_P)\\ - \\F\_{\mathrm{IP}}(q) -
F\_{\mathrm{IP}}(q - w_P)\\}{e^{\rho w_P} - 1}. \tag{4.1} \\

Collecting the \\F\_{\mathrm{IP}}(q - w_P)\\ terms into one fraction
gives a shorter form, but its numerator loses precision through
cancellation. Equation [(4.1)](#eq:exptilt) keeps \\F\_{\mathrm{IP}}(q -
w_P)\\ out of the numerator, and the package evaluates it on the log
scale. Writing \\e^{\rho q} = e^{\rho w_P} e^{\rho (q - w_P)}\\ makes
each term a function of \\q\\ or of \\q - w_P\\ alone. For an integer
`pwindow` of at least 1, \\q - w_P\\ is an integer delay too.
`primarycensored_exptilt_lcdf_vectorized()` in Stan therefore computes
the terms once per integer delay \\t\\ and uses them for the CDF at
\\t\\ and at \\t + w_P\\.

### 4.2 Uniform window as the limit \\\rho \to 0\\

As \\\rho \to 0\\ the window density tends to \\1 / w_P\\ and equation
[(4.1)](#eq:exptilt) tends to

\\ F_0(q; w_P) = F\_{\mathrm{IP}}(q - w_P) + \frac{1}{w_P} \int\_{q -
w_P}^q (q - u) f\_{\mathrm{IP}}(u)\\du = \frac{K_1(q) - K_1(q -
w_P)}{w_P}. \tag{4.2} \\

By equation [(3.9)](#eq:k1) this needs only \\F\_{\mathrm{IP}}\\ and the
partial moment \\M\\. It is closed form whenever \\M\\ is. More families
have a closed form \\M\\ than a closed form tilted transform, for
example the lognormal. Brand et al. give \\M\\ for the gamma, lognormal
and Weibull delays^(\[[2](#ref-BrandInPrepPrimaryCensored)\]). For a
gamma delay with daily windows the resulting probability mass function
matches that of Cori et al.^(\[[5](#ref-cori2013new)\]).

### 4.3 Truncated logistic window

With midpoint \\m\\ and scale \\s \> 0\\ let

\\ L(z) = \frac{1}{1 + e^{-(z - m) / s}}, \qquad D_L = L(w_P) - L(0),
\qquad A(q) = e^{-(q - m) / s}, \qquad u^\star = q - m. \\

The window density is \\f\_{\mathrm{win}}(z; w_P, m, s) = L'(z) / D_L\\
and the window CDF is \\H\_{L, w_P}(z) = \\L(z) - L(0)\\ / D_L\\. The
reversed function \\L(q - u) = 1 / \\1 + A(q) e^{u / s}\\\\ is a
geometric series in \\e^{u / s}\\ for \\u \< u^\star\\ and in \\e^{-u /
s}\\ for \\u \> u^\star\\. For \\m \< 0\\,

\\ F_L(q; w_P) = F\_{\mathrm{IP}}(q - w_P) + \frac{1}{D_L} \Big\[
\sum\_{n = 0}^\infty (-1)^n A(q)^n \\T_f(n / s; q) - T_f(n / s; q -
w_P)\\ - L(0) \\F\_{\mathrm{IP}}(q) - F\_{\mathrm{IP}}(q - w_P)\\
\Big\]. \tag{4.3} \\

For \\m \geq w_P\\,

\\ F_L(q; w_P) = F\_{\mathrm{IP}}(q - w_P) + \frac{1}{D_L} \Big\[
\sum\_{n = 1}^\infty (-1)^{n - 1} A(q)^{-n} \\T_f(-n / s; q) - T_f(-n /
s; q - w_P)\\ - L(0) \\F\_{\mathrm{IP}}(q) - F\_{\mathrm{IP}}(q - w_P)\\
\Big\]. \tag{4.4} \\

For \\0 \leq m \< w_P\\ the integral is split at \\u^\star\\,

\\ \begin{aligned} F_L(q; w_P) = F\_{\mathrm{IP}}(q - w_P) +
\frac{1}{D_L} \Big\[ &\sum\_{n = 0}^\infty (-1)^n A(q)^n \\T_f(n / s;
u^\star) - T_f(n / s; q - w_P)\\ \\ + &\sum\_{n = 1}^\infty (-1)^{n - 1}
A(q)^{-n} \\T_f(-n / s; q) - T_f(-n / s; u^\star)\\ - L(0)
\\F\_{\mathrm{IP}}(q) - F\_{\mathrm{IP}}(q - w_P)\\ \Big\].
\end{aligned} \tag{4.5} \\

### 4.4 Truncated Gumbel window

With location \\\mu_G\\ and scale \\\beta \> 0\\ let

\\ G(z) = \exp\left\[-e^{-(z - \mu_G) / \beta}\right\], \qquad D_G =
G(w_P) - G(0), \qquad c(q) = e^{-(q - \mu_G) / \beta}. \\

The window density is \\f\_{\mathrm{win}}(z; w_P, \mu_G, \beta) = G'(z)
/ D_G\\ and the window CDF is \\H\_{G, w_P}(z) = \\G(z) - G(0)\\ /
D_G\\. The reversed function \\G(q - u) = \exp\\-c(q) e^{u / \beta}\\\\
is a power series in \\e^{u / \beta}\\, which gives

\\ F_G(q; w_P) = F\_{\mathrm{IP}}(q - w_P) + \frac{1}{D_G} \Big\[
\sum\_{n = 0}^\infty \frac{\\-c(q)\\^n}{n!} \\T_f(n / \beta; q) - T_f(n
/ \beta; q - w_P)\\ - G(0) \\F\_{\mathrm{IP}}(q) - F\_{\mathrm{IP}}(q -
w_P)\\ \Big\]. \tag{4.6} \\

The series converges for every \\q\\ and needs no split.

## 5 Delay transforms

The table gives \\T_f\\ and \\M\\ for each delay family with a transform
in the package. \\\gamma(\alpha, x)\\ is the lower incomplete gamma
function and \\P(\alpha, x) = \gamma(\alpha, x) / \Gamma(\alpha)\\.
\\\Phi\\ and \\\phi\\ are the standard normal CDF and density. A
transform is analytic if it is a closed form in elementary or standard
functions such as \\P\\ and \\\Phi\\, semi-analytic if it needs a
convergent series of special functions, and numerical if it needs
quadrature. The numerical class is distinct from the numerical method,
which integrates equation [(3.1)](#eq:cens) directly.

| Family (R; Stan id) | \\T_f(\xi; \tau)\\ | \\M(\tau)\\ | Class | Transform used when |
|:---|:---|:---|:---|:---|
| Exponential, rate \\\lambda\\ (`pexp`; 4) | \\\frac{\lambda}{\lambda - \xi} \\1 - e^{-(\lambda - \xi) \tau}\\\\ | \\P(2, \lambda \tau) / \lambda\\ | analytic | \\\xi \< \lambda\\ |
| Gamma, shape \\\alpha\\, rate \\\lambda\\ (`pgamma`; 2) | \\\left(\frac{\lambda}{\lambda - \xi}\right)^\alpha P(\alpha, (\lambda - \xi) \tau)\\ | \\\frac{\alpha}{\lambda} P(\alpha + 1, \lambda \tau)\\ | analytic | \\\xi \< \lambda\\ |
| Normal, mean \\\mu\\, standard deviation \\\sigma\\ (`pnorm`; 18) | \\e^{\xi \mu + \xi^2 \sigma^2 / 2}\\ \Phi\left(\frac{\tau - \mu - \xi \sigma^2}{\sigma}\right)\\ | \\\mu \Phi(z\_\tau) - \sigma \phi(z\_\tau)\\, \\z\_\tau = \frac{\tau - \mu}{\sigma}\\ | analytic | always |
| Weibull, shape \\k\\, scale \\\lambda\\ (`pweibull`; 3) | \\\sum\_{n \geq 0} \frac{(\xi \lambda)^n}{n!} \gamma\left(1 + \frac{n}{k}, (\tau / \lambda)^k\right)\\ | \\\lambda \gamma\left(1 + \frac{1}{k}, (\tau / \lambda)^k\right)\\ | semi-analytic | its series converges without large cancellation |
| Generalised gamma, \\(a, b, c)\\ (`pgengamma.orig`; 5, and `pgengamma` in R) | \\\sum\_{n \geq 0} \frac{\xi^n}{n!} b^{-n / c} \frac{\gamma(a + n / c, b \tau^c)}{\Gamma(a)}\\ | \\b^{-1 / c} \frac{\gamma(a + 1 / c, b \tau^c)}{\Gamma(a)}\\ | semi-analytic | its series converges without large cancellation |
| Log-logistic, shape \\k\\, scale \\\lambda\\ (`pllogis`; 29) | \\F\_{\mathrm{IP}}(\tau) \sum\_{n \geq 0} \frac{(\xi \tau)^n}{n!} r\_{n / k}(A\_\tau)\\, \\A\_\tau = (\tau / \lambda)^k\\ | \\\tau F\_{\mathrm{IP}}(\tau) r\_{1 / k}(A\_\tau)\\ | semi-analytic | \\k \geq 0.01\\ and its series converges without large cancellation |
| Lognormal, \\\mu\\, \\\sigma\\ (`plnorm`; 1) | \\\int\_{-\infty}^{\log \tau} e^{\xi e^x} \frac{1}{\sigma} \phi\left(\frac{x - \mu}{\sigma}\right) dx\\ | \\e^{\mu + \sigma^2 / 2}\\ \Phi\left(\frac{\log \tau - \mu}{\sigma} - \sigma\right)\\ | numerical for \\\xi \< 0\\, semi-analytic for \\\xi \> 0\\ | \\\xi \< 0\\ where the quadrature does not overflow, or \\\xi \> 0\\ where the series below is used |

The generalised gamma row uses the density \\c b^a u^{a c - 1} e^{-b
u^c} / \Gamma(a)\\ of the transform paper. The Stacy form of
[`flexsurv::pgengamma.orig()`](https://chjackson.github.io/flexsurv/reference/GenGamma.orig.html)^(\[[6](#ref-stacy1962generalization)\])
has `shape` \\= c\\, `scale` \\= b^{-1 / c}\\ and `k` \\= a\\. The
Weibull is the case \\a = 1\\. The Prentice form of
[`flexsurv::pgengamma()`](https://chjackson.github.io/flexsurv/reference/GenGamma.html)
with \\Q \> 0\\ is mapped in R to the Stacy form with `shape` \\= Q /
\sigma\\, `scale` \\= e^\mu Q^{2 \sigma / Q}\\ and `k` \\= Q^{-2}\\. For
\\Q \leq 0\\ the numerical method is used.

The gamma and generalised gamma entries follow by absorbing the extra
factor into a density of the same family. For the gamma, \\e^{\xi u}
f\_{\mathrm{IP}}(u; \alpha, \lambda) = \\\lambda / (\lambda -
\xi)\\^\alpha f\_{\mathrm{IP}}(u; \alpha, \lambda - \xi)\\ for \\\xi \<
\lambda\\, which gives \\T_f\\. Similarly \\u f\_{\mathrm{IP}}(u;
\alpha, \lambda) = (\alpha / \lambda) f\_{\mathrm{IP}}(u; \alpha + 1,
\lambda)\\, which gives \\M\\. For the generalised gamma, \\u^n
f\_{\mathrm{IP}}(u; a, b, c)\\ is \\b^{-n / c} \Gamma(a + n / c) /
\Gamma(a)\\ times the density with \\a + n / c\\ in place of \\a\\.
Expanding \\e^{\xi u}\\ as a power series and integrating term by term
gives \\T_f\\, and the term \\n = 1\\ gives \\M\\.

The lognormal transform has no closed form. The package uses
Gauss-Legendre quadrature for \\\xi \< 0\\. For \\\xi \> 0\\ it uses the
series \\\sum\_{j \geq 0} \xi^j e^{j \mu + j^2 \sigma^2 / 2}
\Phi\left(\frac{\log \tau - \mu}{\sigma} - j \sigma\right) / j!\\ of
positive terms. It is used where \\\xi \tau\\ is small enough for the
series to converge in a bounded number of terms, or where the window is
wide relative to \\1 / \xi\\. The cut-off for \\\xi \tau\\ is lower in
Stan than in R. Elsewhere the numerical method is used for that \\q\\.

Some families have a closed form \\M\\ or \\K_1\\ but no tilted
transform in the package. They have analytic solutions for the uniform
window only. Here \\I_x(\cdot, \cdot)\\ is the regularised incomplete
beta function, \\A\_\tau = (\tau / \lambda)^k\\ and \\r_a\\ is defined
below.

| Family (Stan id) | \\M(\tau)\\ or \\K_1(t)\\ | Needs | Available in |
|:---|:---|:---|:---|
| Log-logistic, shape \\k\\, scale \\\lambda\\ (29) | \\M(\tau) = \tau F\_{\mathrm{IP}}(\tau) r\_{1 / k}(A\_\tau)\\ | \\k \geq 0.01\\ | R and Stan |
| Beta, shapes \\\alpha_1\\, \\\alpha_2\\ (9) | \\M(\tau) = \frac{\alpha_1}{\alpha_1 + \alpha_2} I\_{\min(\tau, 1)}(\alpha_1 + 1, \alpha_2)\\ | non-centrality 0 | R and Stan |
| Chi-square, \\\nu\\ degrees of freedom (13) | the gamma with \\\alpha = \nu / 2\\ and \\\lambda = 1 / 2\\ | non-centrality 0 | R and Stan |
| Inverse gamma, shape \\\alpha\\, scale \\\theta\\ (16) | \\M(\tau) = \frac{\theta}{\alpha - 1} \\1 - P(\alpha - 1, \theta / \tau)\\\\ | \\\alpha \> 1\\ | R (extraDistr) and Stan |
| Inverse chi-square, \\\nu\\ (19) | the inverse gamma with \\\alpha = \nu / 2\\ and \\\theta = 1 / 2\\ | \\\nu \> 2\\ | R (extraDistr) and Stan |
| Scaled inverse chi-square, \\\nu\\ and scale \\\varsigma\\ (22) | the inverse gamma with \\\alpha = \nu / 2\\ and \\\theta = \nu \varsigma^2 / 2\\ | \\\nu \> 2\\ | R (extraDistr) and Stan |
| Pareto, shape \\\alpha\\, minimum \\y_m\\ (21) | \\K_1(t) = y_m \left\\e^{\ell} - 1 + \frac{e^{-(\alpha - 1) \ell} - 1}{\alpha - 1}\right\\\\, \\\ell = \log(t / y_m)\\, for \\t \geq y_m\\ |  | R (extraDistr) and Stan |

For the Pareto with \\\alpha = 1\\ the second term takes its limit
\\-\ell\\. The non-central beta and chi-square use the numerical method.

The log-logistic ratio is

\\ r_a(A\_\tau) = \frac{1 + A\_\tau}{A\_\tau^{a + 1}} \int_0^{A\_\tau}
\frac{y^a}{(1 + y)^2}\\dy. \\

For a delay \\U\\ with CDF \\F\_{\mathrm{IP}}\\ it is \\E\[(U / \tau)^{a
k} \mid U \leq \tau\]\\. So the partial moments are \\\tau^n
F\_{\mathrm{IP}}(\tau) r\_{n / k}(A\_\tau)\\, which gives the transform
in the table. As \\r_a\\ falls from \\r_0 = 1\\ as \\a\\ grows, its
terms are bounded by those of \\e^{\xi \tau}\\. The integral is a Gauss
hypergeometric function, which base R does not have, so the package
evaluates \\r_a\\ by one of three series in \\A\_\tau\\. In Stan the
log-logistic parameters are ordered `[scale, shape]`.

The step and hazard delays of
[`pdiscretestep()`](https://primarycensored.epinowcast.org/dev/reference/pdiscretestep.md)
and
[`pdiscretehazard()`](https://primarycensored.epinowcast.org/dev/reference/pdiscretehazard.md)
(Stan ids 26, 27 and 28) do not use a transform. Their CDF is piecewise
constant, so equation [(3.1)](#eq:cens) is a finite sum of differences
of the window CDF. In R
[`pcens_cdf.pcens_pdiscretestep()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pdiscretestep.md)
and
[`pcens_cdf.pcens_pdiscretehazard()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pdiscretehazard.md)
compute this exactly for any window with a `pprimary` function.

## 6 Coverage by window and delay

The table lists the pairs of window and delay that the package solves.
Each entry is the class of the quantities the window needs, “exact” for
a finite sum, or “numerical method”. The uniform window needs \\M\\ or
\\K_1\\, and the other windows need \\T_f\\. The log-logistic \\M\\ is
semi-analytic because it is evaluated by series in \\A\_\tau\\. The
logistic and Gumbel windows add a truncated series over the tilts. The R
method for a pair is `pcens_cdf.pcens_p<delay>_d<primary>`, for example
[`pcens_cdf.pcens_pgamma_dexpgrowth()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf_exptilt.md).

| Delay | Uniform | Exponential tilt | Truncated logistic | Truncated Gumbel |
|:---|:---|:---|:---|:---|
| Exponential | analytic | analytic if \\\lambda \> -\rho\\ | analytic if \\m \geq w_P\\ or \\\lambda\\ exceeds the largest tilt | analytic if \\\lambda\\ exceeds the largest tilt |
| Gamma | analytic | analytic if \\\lambda \> -\rho\\ | analytic if \\m \geq w_P\\ or \\\lambda\\ exceeds the largest tilt | analytic if \\\lambda\\ exceeds the largest tilt |
| Normal | analytic | analytic | analytic | analytic |
| Weibull | analytic | semi-analytic | numerical method | numerical method |
| Generalised gamma | analytic | semi-analytic | numerical method | numerical method |
| Lognormal | analytic | numerical for \\\rho \> 0\\, semi-analytic for \\\rho \< 0\\ | numerical method | numerical method |
| Log-logistic | semi-analytic | semi-analytic | numerical method | numerical method |
| Beta, chi-square | analytic | numerical method | numerical method | numerical method |
| Inverse gamma, inverse chi-square, scaled inverse chi-square, Pareto | analytic, needing extraDistr in R | numerical method | numerical method | numerical method |
| Step and hazard | exact | exact | exact | exact |

The logistic window needs the tilts \\n / s\\ and \\-n / s\\ up to the
number of series terms. For \\m \geq w_P\\ it needs no positive tilt.
The Gumbel window needs the tilts \\n / \beta\\ for \\n = 0, \ldots,
N\\, with \\N\\ at least 2. The normal delay has a transform at every
tilt. The exponential and gamma delays have one where the rate
\\\lambda\\ exceeds \\N / \beta\\. The Weibull, generalised gamma and
lognormal delays have transforms at these tilts, but their Gumbel series
is slower than the numerical method in R and in Stan, so the package
uses the numerical method for them. The log-logistic delay also has a
transform, but no method pairs it with the Gumbel window. No method
pairs these four delays with the logistic window.

## 7 Departures from the transform paper

The package differs from the transform paper in two ways.

1.  The exponential and gamma transforms are finite for every \\\xi\\,
    but the package has no stable form for \\\xi \geq \lambda\\.
2.  The lognormal transform is semi-analytic for \\\xi \> 0\\, where the
    transform paper evaluates it by quadrature.

## 8 Learning more

- For more mathematical background on the analytic solutions see the
  [`vignette("why-it-works")`](https://primarycensored.epinowcast.org/dev/articles/why-it-works.md).
- For a more introductory explanation of the primary event censored
  distribution see the
  [`vignette("primarycensored")`](https://primarycensored.epinowcast.org/dev/articles/primarycensored.md).

## References

1\.

Jamieson, N. et al. (2026). *A transform-based marginalisation approach
for non-uniform primary-censored epidemiological delays* \[Unpublished
manuscript\].

2\.

Brand, S. P. C., Nemcova, B., Pearson, C. A. B., Jamieson, N., Charniga,
K., Azam, J. M., Howes, A., Ward, T., Meyers, L. A., Funk, S., Overton,
C. E., Park, S. W., & Abbott, S. (2026). *A scalable marginalisation
approach for double interval censored epidemiological delays*.

3\.

Park, S. W., Akhmetzhanov, A. R., Charniga, K., Cori, A., Davies, N. G.,
Dushoff, J., Funk, S., Gostic, K., Grenfell, B., Linton, N. M.,
Lipsitch, M., Lison, A., Overton, C. E., Ward, T., & Abbott, S. (2024).
Estimating epidemiological delay distributions for infectious diseases.
*bioRxiv*. <https://doi.org/10.1101/2024.01.12.24301247>

4\.

Zhao, Q., Ju, N., Bacallado, S., & Shah, R. D. (2021). BETS: The dangers
of selection bias in early analyses of the coronavirus disease
(COVID-19) pandemic. *The Annals of Applied Statistics*, *15*(1),
363–390. <https://doi.org/10.1214/20-AOAS1401>

5\.

Cori, A., Ferguson, N. M., Fraser, C., & Cauchemez, S. (2013). A new
framework and software to estimate time-varying reproduction numbers
during epidemics. *American Journal of Epidemiology*, *178*(9),
1505–1512.

6\.

Stacy, E. W. (1962). A generalization of the gamma distribution. *Ann.
Math. Stat.*, *33*(3), 1187–1192.
<https://doi.org/10.1214/aoms/1177704481>
