# Analytic solutions for censored delay distributions

## 1 Introduction

### 1.1 What are we going to do in this vignette

In this vignette, we’ll derive the analytic solutions for the primary
censored delay distributions for a range of commonly used distributions.

1.  Examine the case of exponentially tilted primary event times
2.  Analyse the uniform primary event time case (\\r=0\\)
3.  Explore general partial expectation and its role in solving equation
    [(3.1)](#eq:unifprim)
4.  Provide specific analytic solutions for distributions where the
    partial expectation can be reduced to an analytic expression
5.  Derive transform based solutions for the exponentially tilted
    primary event time with exponential, gamma, normal, Weibull and
    generalised gamma delays, and with the lognormal delay by quadrature
    or series

## 2 Analytic solutions for exponentially tilted primary event times

In epidemiological analysis, it is common for primary events to occur at
exponentially increasing or decreasing rates, for example, incidence of
new infections in an epidemic. In this case, the distribution of the
primary event time within its censoring window is biased by the
exponential growth or decay^(\[[1](#ref-Park2024)\]) (i.e. for
exponential growth, the event time will more likely to be closer to the
end of the censoring window and vice versa for decay). If we assume a
reference uniform distribution within a primary censoring window \\\[k,
k + w_P)\\ then the distribution of the primary event time within the
censoring window is the [exponential
tilted](https://en.wikipedia.org/wiki/Exponential_tilting) uniform
distribution:

\\ f_P(t) \propto \exp(r t) \mathbb{1}\_{\[k, k + w_P\]}(t). \\

In this case, the distribution function for \\C_P\\, that is the length
of time left in the primary censor window *after* the primary event
time, is given by:

\\ F\_{C_P}(p; r) = { 1 - \exp(-r p) \over 1 - \exp(-r w_P)}, \qquad p
\in \[0, w_P\]. \tag{2.1} \\ Note that taking the limit \\\lim_r
\rightarrow 0\\ in equation [(2.1)](#eq:fcp) gives the uniform
distribution function \\F\_{C_P}(p, 0) = p / w_P\\.

In the following, it is convenient to use a (linear) difference operator
defined as:

\\ \Delta\_{w}f(t) = f(t + w) - f(t). \\

## 3 Uniform primary event time (\\r=0\\)

Applying a uniform primary event time distribution to equation 3.1 from
[“Why it
works”](https://primarycensored.epinowcast.org/dev/articles/why-it-works.md)
gives:

\\ Q\_{S\_+}(t) = Q_T(t + w_P) + { 1 \over w_P} \int_0^{w_P} f_T(t+p) p~
dp. \\

This is analytically solvable whenever the upper distribution function
of \\T\\ is known and the mean of \\T\\ is analytically solvable from
its integral definition.

In each case considered below it is easier to change the integration
variable:

\\ \begin{aligned} Q\_{S\_+}(t) &= Q_T(t + w_P) + { 1 \over w_P}
\int_t^{t+w_P} f_T(z) (z-t)~ dz \\ &= Q_T(t + w_P) + { 1 \over w_P}
\Big\[ \int_t^{t+w_P} f_T(z) z~ dz - t \Delta\_{w_P}F_T(t) \Big\].
\end{aligned} \tag{3.1} \\

### 3.1 General partial expectation

Note that for any distribution with an analytically available
distribution function \\F_T\\ equation [(3.1)](#eq:unifprim) can be
solved so long as the *partial expectation*

\\ \int_t^{t+w_P} f_T(z) z~ dz \tag{3.2} \\

can be reduced to an analytic expression.

The insight here is that this will be possible for any distribution
where the average of the distribution can be calculated analytically,
which includes commonly used non-negative distributions such as the
Gamma, Log-Normal and Weibull distributions.

### 3.2 General discrete censored delay distribution

First, we note that equation 3.3 from [“Why it
works”](https://primarycensored.epinowcast.org/dev/articles/why-it-works.md)
can be written using the difference operator: \\f_n = -\Delta_1
Q\_{S\_+}(n-1)\\. We can insert this expression into equation
[(3.1)](#eq:unifprim) to give the discrete censored delay distribution
for uniformly distributed primary event times:

\\ \begin{aligned} f_n &= \Delta_1\Big\[(n-1) \Delta_1F_T(n-1)\Big\] -
\Delta_1Q_T(n) - \Delta_1\Big\[ \int\_{n-1}^n f_T(z) z ~dz \Big\] \\ &=
(n+1)F_T(n+1) + (n-1)F_T(n-1) - 2nF_T(n) - \Delta_1\Big\[ \int\_{n-1}^n
f_T(z) z ~dz \Big\]. \end{aligned} \tag{3.3} \\

We now consider some specific delay distributions.

### 3.3 Gamma distributed delay times

The Gamma distribution has the density function:

\\ f_T(z;k, \theta) = {1 \over \Gamma(k) \theta^k} z^{k-1}
\exp(-z/\theta). \\ Where \\\Gamma\\ is the Gamma function.

The Gamma distribution has the distribution function:

\\ \begin{aligned} F_T(z;k, \theta) &= {\gamma(k, z/\theta) \over
\Gamma(k)}, \qquad z\geq 0,\\ F_T(z;k, \theta) &= 0, \qquad z \< 0.
\end{aligned} \\ Where \\\gamma\\ is the lower incomplete gamma
function.

#### 3.3.1 Gamma partial expectation

We know that the full expectation of the Gamma distribution is
\\\mathbb{E}\[T\] = k\theta\\, which can be calculated as a standard
integral. Doing the same integral for the partial expectation gives:

\\ \begin{aligned} \int_t^{t+w_P} f_T(z) z~ dz &= {1 \over \Gamma(k)
\theta^k} \int_t^{t+w_P} \mathbb{1}(z \geq 0) z z^{k-1}
\exp(-z/\theta)~dz \\ &= {\Gamma(k+1) \theta^{k+1} \over \Gamma(k)
\theta^k} {1 \over \Gamma(k+1) \theta^{k+1}} \int_t^{t+w_P} \mathbb{1}(z
\geq 0) z^{k} \exp(-z/\theta)~dz\\ &= k\theta \Delta\_{w_P} F_T(t; k +
1, \theta). \end{aligned} \tag{3.4} \\

#### 3.3.2 Survival function of \\S\_{+}\\ for Gamma distribution

By substituting equation [(3.4)](#eq:gammapartexp) into equation
[(3.3)](#eq:disccensunifprim) we can solve for the survival function of
\\S\_+\\ in terms of analytically available functions:

\\ Q\_{S\_+}(t; k, \theta) = Q_T(t + w_P; k, \theta) + { 1 \over w_P}
\big\[ k \theta \Delta\_{w_P}F_T(t; k+1, \theta) - t \Delta\_{w_P}F_T(t;
k, \theta) \big\]. \tag{3.5} \\

#### 3.3.3 CDF form of \\S\_{+}\\ for Gamma distribution

Rearranging equation [(3.5)](#eq:survgammaunifprim) via \\F\_{S\_+} =
1 - Q\_{S\_+}\\ gives the equivalent CDF-direct form

\\ F\_{S\_+}(d; k, \theta) = \frac{1}{w_P}\Big\[ d\\ F_T(d; k, \theta) -
q\\ F_T(q; k, \theta) - k\theta\big( F_T(d; k{+}1, \theta) - F_T(q;
k{+}1, \theta) \big) \Big\], \\

where \\q = \max(d - w_P, 0)\\.

#### 3.3.4 Gamma discrete censored delay distribution

By substituting [(3.5)](#eq:survgammaunifprim) into
[(3.3)](#eq:disccensunifprim) we get the discrete censored delay
distribution in terms of analytically available functions: \\
\begin{aligned} f_n &= (n+1) F_T(n+1; k, \theta) + (n-1) F_T(n-1; k,
\theta) - 2 n F_T(n; k, \theta) - k \theta \Delta_1^{(2)}F_T(n-1; k+1,
\theta)\\ &= (n+1) F_T(n+1; k, \theta) + (n-1) F_T(n-1; k, \theta) - 2 n
F_T(n; k, \theta) \\ &+ k \theta \Big( 2 F_T(n; k+1, \theta) - F_T(n-1;
k+1, \theta) - F_T(n+1; k+1,\theta) \Big) \qquad n = 0, 1, \dots.
\end{aligned} \\

Which was also found by Cori *et al*^(\[[2](#ref-cori2013new)\]).

### 3.4 Log-Normal distribution

The Log-Normal distribution has the density function:

\\ \begin{aligned} f_T(z;\mu, \sigma) &= {1 \over z \sigma \sqrt{2\pi}}
\exp\left( - {(\log(z) - \mu)^2 \over 2 \sigma^2} \right)\\ F_T(z;\mu,
\sigma) &= 0, \qquad z \< 0. \end{aligned} \\ And distribution function:

\\ F_T(z;\mu, \sigma) = \Phi\left( {\log(z) - \mu \over \sigma} \right).
\\ Where \\\Phi\\ is the standard normal distribution function.

#### 3.4.1 Log-Normal partial expectation

We know that the full expectation of the Log-Normal distribution is
\\\mathbb{E}\[T\] = e^{\mu + \frac{1}{2} \sigma^2}\\, which can be
calculated by integration with the integration substitution \\y = (\ln
z - \mu) / \sigma\\. This has transformation Jacobian:

\\ \frac{dz}{dy} = \sigma e^{\sigma y + \mu}. \\

Doing the same integral for the partial expectation, and using the same
integration substitution gives:

\\ \begin{aligned} \int_t^{t+w_P} z~ f_T(z; \mu, \sigma) dz &= {1 \over
\sigma \sqrt{2\pi}} \int_t^{t+w_P} \mathbb{1}(z \geq 0) \exp\left( -
{(\log(z) - \mu)^2 \over 2 \sigma^2} \right) dz \\ &= {1 \over
\sqrt{2\pi}} \int\_{(\ln t - \mu)/\sigma}^{(\ln(t+w_P) - \mu)/\sigma}
e^{\sigma y + \mu} e^{-y^2/2} dy\\ &= {e^{\mu + \frac{1}{2} \sigma^2}
\over \sqrt{2 \pi} } \int\_{(\ln t - \mu)/\sigma}^{(\ln(t+w_P) -
\mu)/\sigma} e^{-(y- \sigma)^2/2} dy \\ &= e^{\mu + \frac{1}{2}
\sigma^2} \Big\[\Phi\Big({\ln(t+w_P) - \mu \over \sigma} - \sigma\Big) -
\Phi\Big({\ln(t) - \mu \over \sigma} - \sigma\Big) \Big\]\\ &= e^{\mu +
\frac{1}{2} \sigma^2} \Delta\_{w_P}F_T(t; \mu + \sigma^2, \sigma).
\end{aligned} \tag{3.6} \\

#### 3.4.2 Survival function of \\S\_{+}\\ for Log-Normal distribution

By substituting equation [(3.6)](#eq:lognormpartexp) into equation
[(3.3)](#eq:disccensunifprim) we can solve for the survival function of
\\S\_+\\ in terms of analytically available functions:

\\ Q\_{S+}(t ;\mu, \sigma) = Q_T(t + w_P;\mu, \sigma) + { 1 \over w_P}
\Big\[ e^{\mu + \frac{1}{2} \sigma^2} \Delta\_{w_P}F_T(t; \mu +
\sigma^2, \sigma) - t\Delta\_{w_P}F_T(t; \mu, \sigma) \Big\] \\

#### 3.4.3 CDF form of \\S\_{+}\\ for Log-Normal distribution

Applying \\F\_{S\_+} = 1 - Q\_{S\_+}\\ to the preceding survival form
gives the equivalent CDF-direct form

\\ F\_{S\_+}(d; \mu, \sigma) = \frac{1}{w_P}\Big\[ d\\ F_T(d; \mu,
\sigma) - q\\ F_T(q; \mu, \sigma) - e^{\mu + \sigma^2/2}\big( F_T(d;
\mu{+}\sigma^2, \sigma) - F_T(q; \mu{+}\sigma^2, \sigma) \big) \Big\],
\\

where \\q = \max(d - w_P, 0)\\.

#### 3.4.4 Log-Normal discrete censored delay distribution

By substituting [(3.6)](#eq:lognormpartexp) into
[(3.3)](#eq:disccensunifprim) we get the discrete censored delay
distribution in terms of analytically available functions:

\\ \begin{aligned} f_n &= (n+1) F_T(n+1; \mu, \sigma) + (n-1) F_T(n-1;
\mu, \sigma) - 2 n F_T(n; \mu, \sigma) \\ &- e^{\mu + \frac{1}{2}
\sigma^2} \Delta_1^{(2)}F_T(n-1;\mu + \sigma^2, \sigma) \\ &= (n+1)
F_T(n+1; \mu, \sigma) + (n-1) F_T(n-1; \mu, \sigma) - 2 n F_T(n; \mu,
\sigma) \\ &+ e^{\mu + \frac{1}{2} \sigma^2} \Big( 2 F_T(n; \mu +
\sigma^2, \sigma) - F_T(n+1; \mu + \sigma^2, \sigma) - F_T(n-1; \mu +
\sigma^2, \sigma) \Big)\qquad n = 0, 1, \dots. \end{aligned} \\

### 3.5 Weibull distribution

The Weibull distribution has the density function:

\\ f_T(z;\lambda,k) = \begin{cases}
\frac{k}{\lambda}\left(\frac{z}{\lambda}\right)^{k-1}e^{-(z/\lambda)^{k}},
& z\geq0 ,\\ 0, & z\<0, \end{cases} \\ And distribution function:

\\ F_T(z;\lambda,k))=\begin{cases}1 - e^{-(z/\lambda)^k}, & z\geq0,\\ 0,
& z\<0.\end{cases} \\ Where \\\Phi\\ is the standard normal distribution
function.

#### 3.5.1 Weibull partial expectation

We know that the full expectation of the Weibull distribution is
\\\mathbb{E}\[T\] = \lambda \Gamma(1 + 1/k)\\, which can be calculated
by integration using the integration substitution \\y = (z /
\lambda)^k\\, which has transformation Jacobian:

\\ \frac{dz}{dy} = \frac{\lambda}{k}y^{1/k - 1}. \\

Doing the same integral for the partial expectation, and using the same
integration substitution gives:

\\ \begin{aligned} \int\_{t}^{t+w_P} z~ f_T(z; \lambda,k) dz &=
\int_t^{t+w_P} \mathbb{1}(z \geq 0)
\frac{kz}{\lambda}\left(\frac{z}{\lambda}\right)^{k-1}e^{-(z/\lambda)^{k}}
dz \\ &= k\int_t^{t+w_P} \mathbb{1}(z \geq 0)
\left(\frac{z}{\lambda}\right)^{k}e^{-(z/\lambda)^{k}} dz \\ &= \lambda
k \int\_{(t / \lambda)^k}^{((t + w_P) / \lambda)^k} \mathbb{1}(y \geq 0)
y y^{1/k - 1} e^{-y} dy \\ &= \lambda\int\_{(t / \lambda)^k}^{((t + w_P)
/ \lambda)^k} \mathbb{1}(y \geq 0) y^{1/k} e^{-y} dy\\ &= \lambda
\Delta\_{w_P} g(t; \lambda,k) \end{aligned} \tag{3.7} \\

Where

\\ g(t; \lambda, k) = \gamma\left(1 + 1/k, \left({t\vee 0 \over
\lambda}\right)^k\right) = \frac{1}{k}\gamma\left(1/k, \left({t\vee 0
\over \lambda}\right)^k\right) -
\frac{t}{\lambda}\exp\left(-\left({t\vee 0 \over
\lambda}\right)^k\right) \\ is a reparametrisation of the lower
incomplete gamma function. Note that the \\\vee\\ operator \\t \vee 0 =
\text{max}(0, t)\\ comes into the expression due to \\\mathbb{1}(y \geq
0)\\ term in the integrand.

### 3.6 Survival function of \\S\_{+}\\ for Weibull distribution

By substituting equation [(3.7)](#eq:weibullpartexp) into equation
[(3.3)](#eq:disccensunifprim) we can solve for the survival function of
\\S\_+\\ in terms of analytically available functions:

\\ Q\_{S+}(t ;\lambda,k) = Q_T(t + w_P; \lambda,k) + { 1 \over w_P}
\Big\[ \lambda \Delta\_{w_P} g(t; \lambda,k) - t\Delta\_{w_P}F_T(t;
\lambda,k)\Big\]. \\

#### 3.6.1 CDF form of \\S\_{+}\\ for Weibull distribution

Applying \\F\_{S\_+} = 1 - Q\_{S\_+}\\ to the preceding survival form
gives the equivalent CDF-direct form

\\ F\_{S\_+}(d; \lambda, k) = \frac{1}{w_P}\Big\[ d\\ F_T(d; \lambda,
k) - q\\ F_T(q; \lambda, k) - \lambda\big( g(d; \lambda, k) - g(q;
\lambda, k) \big) \Big\], \\

where \\q = \max(d - w_P, 0)\\ and \\g\\ is as defined in equation
[(3.7)](#eq:weibullpartexp).

#### 3.6.2 Weibull discrete censored delay distribution

By substituting [(3.7)](#eq:weibullpartexp) into
[(3.3)](#eq:disccensunifprim) we get the discrete censored delay
distribution in terms of analytically available functions:

\\ \begin{aligned} f_n &= (n+1)F_T(n+1) + (n-1)F_T(n-1) - 2nF_T(n) -
\Delta_1\Big\[ \int\_{n-1}^n f_T(z) z ~dz \Big\] \\ &= (n+1)F_T(n+1) +
(n-1)F_T(n-1) - 2nF_T(n) - \lambda \Delta_1^{(2)} g(n-1; \lambda,k) \\
&= (n+1)F_T(n+1) + (n-1)F_T(n-1) - 2nF_T(n) \\ &+ \lambda \[2 g(n;
\lambda,k) - g(n+1; \lambda,k) - g(n-1; \lambda,k)\] \qquad n = 0, 1,
\dots. \end{aligned} \\

Which was also found by Cori *et al*^(\[[2](#ref-cori2013new)\]).

### 3.7 Generalised gamma distribution

The generalised gamma distribution, in the parameterisation of
Stacy^(\[[3](#ref-stacy1962generalization)\]) as implemented by
[`flexsurv::pgengamma.orig()`](https://chjackson.github.io/flexsurv/reference/GenGamma.orig.html),
has the density function:

\\ f_T(z; a, \theta, k) = \begin{cases}
\frac{a}{\Gamma(k)\theta}\left(\frac{z}{\theta}\right)^{a
k-1}e^{-(z/\theta)^{a}}, & z\geq0 ,\\ 0, & z\<0, \end{cases} \\ And
distribution function:

\\ F_T(z; a, \theta, k) =\begin{cases} {\gamma\left(k,
(z/\theta)^a\right) \over \Gamma(k)}, & z\geq0,\\ 0, & z\<0.\end{cases}
\\ Where \\\gamma\\ is the lower incomplete gamma function. The Gamma
distribution is the special case \\a = 1\\ and the Weibull distribution
is the special case \\k = 1\\.

#### 3.7.1 Generalised gamma partial expectation

Using the integration substitution \\y = (z / \theta)^a\\ as for the
Weibull distribution, the full expectation is \\\mathbb{E}\[T\] = \theta
\Gamma(k + 1/a) / \Gamma(k)\\. Doing the same integral for the partial
expectation gives:

\\ \begin{aligned} \int\_{t}^{t+w_P} z~ f_T(z; a, \theta, k) dz &=
\frac{\theta}{\Gamma(k)} \int\_{(t / \theta)^a}^{((t + w_P) / \theta)^a}
\mathbb{1}(y \geq 0) y^{k + 1/a - 1} e^{-y} dy\\ &= \theta
\frac{\Gamma(k + 1/a)}{\Gamma(k)} \Delta\_{w_P} F_T(t; a, \theta, k +
1/a). \end{aligned} \tag{3.8} \\

That is, the partial expectation distribution is the generalised gamma
distribution with \\k\\ replaced by \\k + 1/a\\. For \\a = 1\\ this
recovers equation [(3.4)](#eq:gammapartexp) and for \\k = 1\\ it
recovers equation [(3.7)](#eq:weibullpartexp).

#### 3.7.2 Survival function of \\S\_{+}\\ for generalised gamma distribution

By substituting equation [(3.8)](#eq:gengammapartexp) into equation
[(3.1)](#eq:unifprim) we can solve for the survival function of \\S\_+\\
in terms of analytically available functions:

\\ Q\_{S\_+}(t; a, \theta, k) = Q_T(t + w_P; a, \theta, k) + { 1 \over
w_P} \Big\[ \theta \frac{\Gamma(k + 1/a)}{\Gamma(k)} \Delta\_{w_P}F_T(t;
a, \theta, k + 1/a) - t \Delta\_{w_P}F_T(t; a, \theta, k) \Big\].
\tag{3.9} \\

#### 3.7.3 CDF form of \\S\_{+}\\ for generalised gamma distribution

Rearranging equation [(3.9)](#eq:survgengammaunifprim) via \\F\_{S\_+} =
1 - Q\_{S\_+}\\ gives the equivalent CDF-direct form

\\ F\_{S\_+}(d; a, \theta, k) = \frac{1}{w_P}\Big\[ d\\ F_T(d; a,
\theta, k) - q\\ F_T(q; a, \theta, k) - \theta \frac{\Gamma(k +
1/a)}{\Gamma(k)} \big( F_T(d; a, \theta, k + 1/a) - F_T(q; a, \theta,
k + 1/a) \big) \Big\], \\

where \\q = \max(d - w_P, 0)\\. This is the form implemented in
[`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
and in the Stan function `primarycensored_gengamma_uniform_lcdf()`. The
discrete censored delay distribution follows from equation
[(3.3)](#eq:disccensunifprim) exactly as for the Gamma distribution,
with \\k\theta F_T(\cdot; k + 1, \theta)\\ replaced by \\\theta
\frac{\Gamma(k + 1/a)}{\Gamma(k)} F_T(\cdot; a, \theta, k + 1/a)\\.

### 3.8 Antiderivative form

Equation [(3.1)](#eq:unifprim) is the integral of the delay CDF over the
primary event window. For a uniform primary event time \\F\_{S\_+}(d) =
\frac{1}{w_P} \int_q^d F_T(u)~ du\\, with \\q = \max(d - w_P, 0)\\ for
delays with non-negative support and \\q = d - w_P\\ for delays with
support on the reals. So for any antiderivative \\G\\ of \\F_T\\

\\ F\_{S\_+}(d) = \frac{G(d) - G(q)}{w_P}. \tag{3.10} \\

Integrating by parts gives \\G(t) = t F_T(t) - \int\_{-\infty}^t z
f_T(z)~ dz\\, which is the form used for the Gamma, Log-Normal, Weibull
and generalised gamma distributions above. Each of these needs only the
delay CDF and the lower partial expectation at \\d\\ and at \\q\\. The
two terms of \\G\\ are each evaluated once per endpoint, so the Stan
functions `primarycensored_uniform_terms()` and
`primarycensored_uniform_lcdf_from_terms()` reuse them across
neighbouring delays. Where \\G\\ has a simple positive closed form it is
used directly, which avoids differences of terms that can be negative.
The difference \\G(d) - G(q)\\ loses precision when \\d\\ is much larger
than \\w_P\\, with a relative error of about \\10^{-16} d / (w_P
F\_{S\_+}(d))\\.

### 3.9 Exponential distribution

The exponential distribution with rate \\\lambda\\ has \\F_T(t) = 1 -
e^{-\lambda t}\\ for \\t \geq 0\\. An antiderivative that is zero at \\t
= 0\\ is

\\ G(t) = t - \frac{1}{\lambda} + \frac{e^{-\lambda t}}{\lambda}, \qquad
t \geq 0, \\

with \\G(t) = 0\\ for \\t \< 0\\. Equation
[(3.10)](#eq:antiderivunifprim) then gives, for \\d \geq w_P\\,

\\ F\_{S\_+}(d; \lambda) = 1 - \frac{e^{-\lambda (d - w_P)} \left(1 -
e^{-\lambda w_P}\right)}{\lambda w_P}. \\

This is the Gamma solution with shape 1. It is implemented directly so
that it does not need the incomplete gamma function.

### 3.10 Normal distribution

The normal distribution has support on the reals, so the primary event
window \\\[d - w_P, d\]\\ is not clipped at zero. With \\z = (t - \mu) /
\sigma\\, the partial expectation is \\\int\_{-\infty}^t z' f_T(z')~ dz'
= \mu \Phi(z) - \sigma \phi(z)\\. This can be negative, so a log scale
evaluation cannot hold it as a single term. Substituting it into \\G(t)
= t F_T(t) - \int\_{-\infty}^t z' f_T(z')~ dz'\\ gives the positive
antiderivative

\\ G(t; \mu, \sigma) = \sigma \left( z \Phi(z) + \phi(z) \right) =
\mathbb{E}\left\[ (t - T)^+ \right\]. \\

In the lower tail \\z \Phi(z)\\ and \\\phi(z)\\ nearly cancel. For \\z
\< -10\\ the asymptotic series \\\sigma \phi(z) z^{-2} \sum\_{n \geq 0}
(-1)^n (2n + 1)!! z^{-2n}\\ is used instead, with 20 terms.

### 3.11 Chi-square and beta distributions

The chi-square distribution with \\\nu\\ degrees of freedom is the Gamma
distribution with shape \\\nu / 2\\ and scale 2, so it uses the Gamma
solution.

The beta distribution has support on \\\[0, 1\]\\ and mean \\a / (a +
b)\\. The partial expectation is \\\int_0^t z f_T(z)~ dz = \frac{a}{a +
b} F_T(t; a + 1, b)\\ for \\t \leq 1\\, and the full mean for \\t \geq
1\\ where \\F_T = 1\\. So the terms \\t F_T(t; a, b)\\ and
\\\frac{a}{a + b} F_T(t; a + 1, b)\\ replace \\F_T\\ with 1 above \\t =
1\\.

### 3.12 Inverse gamma family

The inverse gamma distribution with shape \\\alpha\\ and scale \\\beta\\
has mean \\\beta / (\alpha - 1)\\ for \\\alpha \> 1\\. Its partial
expectation is an inverse gamma distribution function with shape
\\\alpha - 1\\

\\ \int_0^t z f_T(z; \alpha, \beta)~ dz = \frac{\beta}{\alpha - 1}
F_T(t; \alpha - 1, \beta). \\

The solution is then equation [(3.10)](#eq:antiderivunifprim) with
\\G(t) = t F_T(t; \alpha, \beta) - \frac{\beta}{\alpha - 1} F_T(t;
\alpha - 1, \beta)\\. For \\\alpha \leq 1\\ the mean is infinite and
this form does not apply, so the numerical path is used. The inverse
chi-square distribution with \\\nu\\ degrees of freedom is the inverse
gamma with shape \\\nu / 2\\ and scale \\1 / 2\\. The scaled inverse
chi-square distribution with scale \\s\\ is the inverse gamma with shape
\\\nu / 2\\ and scale \\\nu s^2 / 2\\. Both need \\\nu \> 2\\ and
otherwise use the numerical path. Base R has none of these
distributions, so in R
[`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
uses this solution for
[`extraDistr::pinvgamma()`](https://rdrr.io/pkg/extraDistr/man/InvGamma.html)
and
[`extraDistr::pinvchisq()`](https://rdrr.io/pkg/extraDistr/man/InvChiSq.html),
which need the extraDistr package.

### 3.13 Pareto distribution

The Pareto distribution with minimum \\y\_{\min}\\ and shape \\\alpha\\
has \\F_T(t) = 1 - (y\_{\min} / t)^\alpha\\ for \\t \geq y\_{\min}\\ and
0 below. An antiderivative that is zero at \\y\_{\min}\\ is

\\ G(t) = (t - y\_{\min}) - y\_{\min} \frac{1 - (y\_{\min} /
t)^{\alpha - 1}}{\alpha - 1}, \qquad t \geq y\_{\min}, \\

which is \\(t - y\_{\min}) - y\_{\min} \log(t / y\_{\min})\\ for
\\\alpha = 1\\. Unlike the forms that use the mean, this holds for every
\\\alpha \> 0\\ because only the integral of \\F_T\\ over the window
enters. Base R has no Pareto distribution, so in R
[`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
uses this solution for
[`extraDistr::ppareto()`](https://rdrr.io/pkg/extraDistr/man/Pareto.html),
which needs the extraDistr package.

## 4 Transform based solutions for exponentially tilted primary event times

The uniform solutions above need the CDF and the partial expectation of
the delay. Following Jamieson et al.^(\[[4](#ref-TransformInPress)\]),
for an exponentially tilted primary event time both are special cases of
the truncated exponential-moment transform of the delay density,

\\ T_f(\xi; \tau) = \int\_{-\infty}^{\tau} e^{\xi u} f_T(u) ~du, \\

where the lower limit is 0 for delays on the non-negative reals. The CDF
is \\F_T(\tau) = T_f(0; \tau)\\. A new delay distribution is supported
by adding a transform
([`.pcens_tilt_transform()`](https://primarycensored.epinowcast.org/dev/reference/pcens_tilt.md)
in R and `log_tilt_transform_pair()` in Stan).

With the density \\f_P(z) = r e^{r z} / (e^{r w_P} - 1)\\ on \\\[0,
w_P\]\\ of the primary event time, which is the
[`dexpgrowth()`](https://primarycensored.epinowcast.org/dev/reference/expgrowth.md)
distribution, write \\q = d - w_P\\ and \\J(x) = T_f(-r; x)\\. Changing
variables and integrating by parts as for the uniform case gives

\\ F\_{S\_+}(d) = F_T(q) + \frac{e^{r d} \\J(d) - J(q)\\ - \\F_T(d) -
F_T(q)\\}{e^{r w_P} - 1}, \tag{4.1} \\

with \\F_T(x) = J(x) = 0\\ for \\x \leq 0\\ for delays on the
non-negative reals. Every term depends on \\d\\ or on \\q\\ alone, so
`primarycensored_analytical_lcdf_vectorized()` computes the terms once
per integer delay and uses them for the two windows that share the
endpoint.

### 4.1 Closed form transforms

For \\\xi = -r\\ the closed form transforms are as follows.

- Exponential with rate \\\lambda\\: \\T_f(\xi; \tau) =
  \frac{\lambda}{\lambda - \xi}\\1 - e^{-(\lambda - \xi)\tau}\\\\.
- Gamma with shape \\\alpha\\ and rate \\\lambda\\: \\T_f(\xi; \tau) =
  \left(\frac{\lambda}{\lambda - \xi}\right)^{\alpha} P(\alpha,
  (\lambda - \xi)\tau)\\ where \\P\\ is the regularised lower incomplete
  gamma function.
- Normal with mean \\\mu\\ and standard deviation \\\sigma\\: \\T_f(\xi;
  \tau) = e^{\xi\mu + \xi^2\sigma^2/2}\\\Phi\left(\frac{\tau - \mu -
  \xi\sigma^2}{\sigma}\right)\\, with no lower limit at 0. As the delay
  has support on the reals, the terms at \\q \< 0\\ are not zero and the
  solution also holds for \\d \< 0\\.

Differences between the two endpoints are taken from the lower or the
upper tail transforms, whichever has the smaller ratio of the subtracted
term to the first. All terms are evaluated on the log scale.

### 4.2 Incomplete gamma series transforms

The Weibull and the generalised gamma are in the Stacy family, with CDF
\\F_T(x) = P(k, (x / \theta)^a)\\ for the `shape` \\a\\, `scale`
\\\theta\\ and \\k\\ of
[`flexsurv::pgengamma.orig()`](https://chjackson.github.io/flexsurv/reference/GenGamma.orig.html),
where \\k = 1\\ is the Weibull. Expanding \\e^{\xi u}\\ and integrating
term by term gives

\\ T_f(\xi; \tau) = \sum\_{n = 0}^{\infty} \frac{(\xi \theta)^n}{n!}
\frac{\Gamma(k + n / a)}{\Gamma(k)} P\left(k + n / a, (\tau /
\theta)^a\right). \\

For \\\xi \< 0\\ the terms alternate in sign and cancel. The sum of
their absolute values is \\T_f(\|\xi\|; \tau)\\, and the series is used
where this is less than \\10^5\\ times the sum. The series has no upper
tail form, so differences between endpoints come from the lower
transform and lose about \\10^{-16}\\ times the size of the terms over
\\e^{r w_P} - 1\\. In R the numerical path is used where that size is
more than \\10^5\\ times the smaller of the CDF and its survival
function, which is in the upper tail. In Stan the ODE is used where the
size is more than \\10^5\\, as the ODE has a larger absolute error below
that. In the vectorised Stan PMF the ODE values are shifted by their
difference from the series value at the delay before the switch, so the
PMF across the switch is a difference of ODE values. The numerical path
is also used where the terms cancel too much, and where \\\|\xi\| \tau
\geq 400\\.

### 4.3 Lognormal delay by quadrature or series

The lognormal has no closed form transform. With \\u = e^{\mu + \sigma
z}\\ and \\z\_\tau = (\log \tau - \mu) / \sigma\\,

\\ T_f(\xi; \tau) = \int\_{-\infty}^{z\_\tau} e^{\xi e^{\mu + \sigma z}}
\phi(z) ~dz, \\

where \\\phi\\ is the standard normal density. The method depends on the
sign of \\\xi = -r\\.

- For \\r \> 0\\, \\\xi \< 0\\, the log of the integrand \\\ell(z) = -r
  e^{\mu + \sigma z} - z^2 / 2\\ is concave with one mode, \\z_0 =
  -W_0(r \sigma^2 e^\mu) / \sigma\\, where \\W_0\\ is the principal
  branch of the Lambert W function. The integrand is below \\e^{-40}\\
  of its peak beyond limits set from the curvature and the decay of the
  tilt. The total is integrated by two 32 point Gauss-Legendre panels
  that meet at the mode, once for all the points of a call. For a point
  left of the mode the lower transform is one panel that ends at the
  point. For a point right of the mode the upper transform is one panel
  that starts at the point. The other transform is the difference from
  the total, which is at least the mass on the other side of the mode,
  so it does not cancel. Each panel is split into `ceiling(sigma / 1.8)`
  equal panels for a larger \\\sigma\\, which keeps the CDF accurate to
  about \\10^{-9}\\ to \\\sigma = 15\\.
- For \\r \< 0\\, \\\xi \> 0\\, the transform is the series \\\sum\_{k
  \geq 0} \xi^k m_k(\tau) / k!\\ in the partial moments \\m_k(\tau) =
  \int_0^\tau u^k f_T(u)~du = e^{k\mu + k^2\sigma^2/2}\\\Phi(z\_\tau -
  k\sigma)\\. All terms are positive, so the sum does not cancel. Past
  \\k = \xi \tau\\ the terms fall by at least a factor \\\xi \tau / (k +
  1)\\, so about \\\xi \tau + 9 \sqrt{\xi \tau} + 30\\ terms are needed.
  The total diverges, so there is no upper transform.

The moments \\G_1\\, \\G_2\\ and \\G_3\\ of the small tilt forms come
from \\m_0\\ to \\m_3\\.

### 4.4 Admissibility

The exponential and gamma forms need \\\lambda - \xi = \lambda + r \>
0\\ for the tilted delay distribution to exist. Where \\\lambda + r \leq
0\\ the methods use the numerical path,
[`pcens_cdf.default()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.default.md)
in R and the ODE in Stan. In Stan `check_for_analytical_params()` makes
the choice from the parameters. The normal form and the series for the
Weibull and the generalised gamma have no restriction. The lognormal
needs that \\r \sigma^2 e^\mu\\ is finite. For \\r \< 0\\ the series
needs about \\\xi d + 9 \sqrt{\xi d} + 30\\ terms at a delay \\d\\, so
the numerical path is used past \\\|r\| d\\ of 200 in R and 60 in Stan,
where it is faster. In Stan `check_for_analytical_delay()` makes this
choice at each delay. The exception is a window that is wide in tilt
terms, \\\|r\| w_P \> 2\\, where the numerical path is less accurate in
the lower tail. The series is kept there up to 20000 terms, which is
\\\|r\| d\\ up to about 18700. For fewer than 10 quantiles in R the
numerical method is used only where \\\|r\| w_P \leq 1\\, where its
error is about \\10^{-6}\\.

### 4.5 Tilts close to zero

Equation [(4.1)](#eq:exptilt) cancels as \\r \to 0\\, and for a gamma
delay loses precision in proportion to the shape. Two forms replace it,
with \\G_k(t) = \int (t - u)^k f_T(u)~du\\ over the support up to \\t\\.

For \\\|r\| w_P \< 10^{-2}\\, or \\10^{-3}\\ for delays on the reals,
and \\\|r\| (\|d\| + w_P) \< 0.1\\, expanding the window density in
\\r\\ gives the uniform solution and its corrections to second order,

\\ \begin{aligned} F\_{S\_+}(d) = {} & \frac{G_1(d) - G_1(q)}{w_P} + r
\frac{G_2(d) - w_P G_1(d) - G_2(q) - w_P G_1(q)}{2 w_P} \\ & + r^2
\frac{2 \\G_3(d) - G_3(q)\\ - 3 w_P \\G_2(d) + G_2(q)\\ + w_P^2
\\G_1(d) - G_1(q)\\}{12 w_P} + O\big((r w_P)^3\big). \end{aligned} \\

For a delay on the non-negative reals with \\d \< w_P\\, where the terms
at \\q\\ are zero, and \\\|r\| d \< 5 \times 10^{-3}\\, the direct form
cancels as \\d \to 0\\ and

\\ F\_{S\_+}(d) = \frac{r \\G_1(d) + r G_2(d) / 2 + r^2 G_3(d) /
6\\}{e^{r w_P} - 1} + O\big((r d)^3\big) \\

is used instead. The relative truncation errors are below \\(\|r\|
w_P)^3 / 160\\ and \\(\|r\| d)^3 / 24\\, so both are below \\10^{-8}\\
at these limits.

The first form subtracts terms of the size of \\\|d\| + w_P\\, so it has
a rounding error of about \\10^{-14} (\|d\| + w_P) / w_P \\1 + \|r\|
(\|d\| + w_P)\\\\. Equation [(4.1)](#eq:exptilt) has a rounding error of
about \\10^{-15} / (\|r\| w_P)\\ at any distance from the origin. The
first form has the smaller error while \\\|r\| (\|d\| + w_P)\\ is below
about 0.1, so equation [(4.1)](#eq:exptilt) is used beyond that.

## 5 Learning more

- For more mathematical background on the analytic solutions see the
  [`vignette("why-it-works")`](https://primarycensored.epinowcast.org/dev/articles/why-it-works.md).
- For a more introductory explanation of the primary event censored
  distribution see the
  [`vignette("primarycensored")`](https://primarycensored.epinowcast.org/dev/articles/primarycensored.md).

## References

1\.

Park, S. W., Akhmetzhanov, A. R., Charniga, K., Cori, A., Davies, N. G.,
Dushoff, J., Funk, S., Gostic, K., Grenfell, B., Linton, N. M.,
Lipsitch, M., Lison, A., Overton, C. E., Ward, T., & Abbott, S. (2024).
Estimating epidemiological delay distributions for infectious diseases.
*bioRxiv*. <https://doi.org/10.1101/2024.01.12.24301247>

2\.

Cori, A., Ferguson, N. M., Fraser, C., & Cauchemez, S. (2013). A new
framework and software to estimate time-varying reproduction numbers
during epidemics. *American Journal of Epidemiology*, *178*(9),
1505–1512.

3\.

Stacy, E. W. (1962). A generalization of the gamma distribution. *Ann.
Math. Stat.*, *33*(3), 1187–1192.
<https://doi.org/10.1214/aoms/1177704481>

4\.

Jamieson, N. et al. (2026). *A transform-based marginalisation approach
for non-uniform primary-censored epidemiological delays* \[Unpublished
manuscript\].
