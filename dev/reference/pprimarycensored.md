# Compute the primary event censored CDF for delays

This function computes the primary event censored cumulative
distribution function (CDF) for a given set of quantiles. It adjusts the
CDF of the primary event distribution by accounting for the delay
distribution and potential truncation at a maximum delay (D) and minimum
delay (L). The function allows for custom primary event distributions
and delay distributions.

## Usage

``` r
pprimarycensored(
  q,
  pdist,
  pwindow = 1,
  L = -Inf,
  D = Inf,
  dprimary = dunif,
  primary_args = NULL,
  pprimary = NULL,
  dprimary_args = NULL,
  ...,
  check = TRUE
)

ppcens(
  q,
  pdist,
  pwindow = 1,
  L = -Inf,
  D = Inf,
  dprimary = dunif,
  primary_args = NULL,
  pprimary = NULL,
  dprimary_args = NULL,
  ...,
  check = TRUE
)
```

## Arguments

- q:

  Vector of quantiles

- pdist:

  Distribution function (CDF). The package can identify base R
  distributions for potential analytical solutions. For non-base R
  functions, users can apply
  [`add_name_attribute()`](https://primarycensored.epinowcast.org/dev/reference/add_name_attribute.md)
  to yield properly tagged functions if they wish to leverage the
  analytical solutions.

- pwindow:

  Primary event window. Use `pwindow = 0` for an exactly observed
  primary event, in which case the delay CDF is used directly.

- L:

  Minimum delay (lower truncation point). Defaults to `-Inf`, meaning no
  left truncation. For any finite value of L the distribution is
  left-truncated at L.

- D:

  Upper truncation point, on the delay from the start of the primary
  event window to the exact secondary event time. Only delays below D
  can be observed. This is before secondary censoring, so a recorded
  delay is at most `D - swindow` when D is a multiple of `swindow`. With
  daily data and `D = 10` the largest is 9. Defaults to Inf, meaning no
  upper truncation.

- dprimary:

  Function to generate the probability density function (PDF) of primary
  event times. This function should take a value `x` and a `pwindow`
  parameter, and return a probability density. It should be normalized
  to integrate to 1 over \[0, pwindow\]. Defaults to a uniform
  distribution over \[0, pwindow\]. Users can provide custom functions
  or use helper functions like `dexpgrowth` for an exponential growth
  distribution. See
  [`pcd_primary_distributions()`](https://primarycensored.epinowcast.org/dev/reference/pcd_primary_distributions.md)
  for examples. The package can identify base R distributions for
  potential analytical solutions. For non-base R functions, users can
  apply
  [`add_name_attribute()`](https://primarycensored.epinowcast.org/dev/reference/add_name_attribute.md)
  to yield properly tagged functions if they wish to leverage analytical
  solutions.

- primary_args:

  List of additional arguments to be passed to dprimary (and the
  matching primary CDF). For example, when using `dexpgrowth`, you would
  pass `list(min = 0, max = pwindow, r = 0.2)` to set the minimum,
  maximum, and rate parameters. Replaces the deprecated `dprimary_args`;
  defaults to `NULL`.

- pprimary:

  Optional CDF for the primary event distribution. May be a function or
  a character string naming a primary distribution in
  `pcd_primary_distributions`. Defaults to `NULL`, in which case the
  primary CDF is looked up automatically from the registry using the
  `"name"` attribute of `dprimary`. When both `dprimary` and `pprimary`
  carry a `"name"` attribute (or are base R functions whose name can be
  inferred), the two names must agree on everything other than the
  leading `d`/`p` prefix; mismatches such as `dunif` + `pexpgrowth`
  raise an error. Supplying `pprimary` explicitly is mainly useful when
  using a custom primary distribution whose CDF is not in the registry.

- dprimary_args:

  \[Deprecated\] Use `primary_args` instead.

- ...:

  Additional arguments to be passed to pdist

- check:

  Logical; if `TRUE` (the default) `pdist` is validated with
  [`check_pdist()`](https://primarycensored.epinowcast.org/dev/reference/check_pdist.md)
  and `dprimary` with
  [`check_dprimary()`](https://primarycensored.epinowcast.org/dev/reference/check_dprimary.md).
  Set to `FALSE` to skip both when they have already been validated.
  [`check_pdist()`](https://primarycensored.epinowcast.org/dev/reference/check_pdist.md)
  evaluates `pdist` at four points drawn with
  [`stats::runif()`](https://rdrr.io/r/stats/Uniform.html), so skipping
  it avoids that cost and leaves the random number stream untouched.
  Must be given by its full name, as it follows `...`.

## Value

Vector of primary event censored CDFs, normalized over \[L, D\] if
truncation is applied

## Details

The primary event censored CDF is computed by integrating the product of
the delay distribution function (CDF) and the primary event distribution
function (PDF) over the primary event window. The integration is
adjusted for truncation if specified.

The primary event censored CDF, \\F\_{\text{cens}}(q)\\, is given by:
\$\$ F\_{\text{cens}}(q) = \int\_{0}^{pwindow} F(q - p) \cdot
f\_{\text{primary}}(p) \\ dp \$\$ where \\F\\ is the CDF of the delay
distribution, \\f\_{\text{primary}}\\ is the PDF of the primary event
times, and \\pwindow\\ is the primary event window.

If truncation is applied (finite `D` or finite `L`), the CDF is
normalized: \$\$ F\_{\text{cens,norm}}(q) = \frac{F\_{\text{cens}}(q) -
F\_{\text{cens}}(L)}{ F\_{\text{cens}}(D) - F\_{\text{cens}}(L)} \$\$
where \\F\_{\text{cens,norm}}(q)\\ is the normalized CDF. For values \\q
\leq L\\, the function returns 0; for values \\q \geq D\\, it returns 1.

This function creates a `primarycensored` object using
[`new_pcens()`](https://primarycensored.epinowcast.org/dev/reference/new_pcens.md)
and then computes the primary event censored CDF using
[`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md).
This abstraction allows for automatic use of analytical solutions when
available, while seamlessly falling back to numerical integration when
necessary.

See `methods(pcens_cdf)` for which combinations have analytical
solutions implemented.

### Vector settings

`pwindow`, `L` and `D` must each have length 1 or the length of `q`. The
CDF depends only on `pwindow`, so it is evaluated once per unique point
for each value of `pwindow`. The delay and primary event distribution
parameters must be single values.

## See also

[`new_pcens()`](https://primarycensored.epinowcast.org/dev/reference/new_pcens.md)
and
[`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)

Primary event censored distribution functions
[`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md),
[`qprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md),
[`rprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/rprimarycensored.md)

## Examples

``` r
# Example: Lognormal distribution with uniform primary events
pprimarycensored(c(0.1, 0.5, 1), plnorm, meanlog = 0, sdlog = 1)
#> [1] 0.0002753888 0.0475094632 0.2384217081

# Example: Lognormal distribution with exponential growth primary events
pprimarycensored(
  c(0.1, 0.5, 1), plnorm,
  dprimary = dexpgrowth,
  primary_args = list(r = 0.2), meanlog = 0, sdlog = 1
)
#> [1] 0.0002497584 0.0440815583 0.2290795695

# Example: Left-truncated distribution (e.g., for generation intervals)
pprimarycensored(
  c(1, 2, 3), plnorm,
  L = 1, D = 10,
  meanlog = 0, sdlog = 1
)
#> [1] 0.0000000 0.5461907 0.7719056
```
