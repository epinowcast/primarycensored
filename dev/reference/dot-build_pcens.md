# Resolve, validate and build the pcens object for one call

Shared by
[`dprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/dprimarycensored.md),
[`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md)
and
[`qprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/qprimarycensored.md).
Distribution names are looked up once here and reused for the primary
CDF and the class.

## Usage

``` r
.build_pcens(
  pdist,
  dprimary,
  primary_args,
  pprimary,
  args,
  pwindow,
  D,
  check,
  n
)
```

## Arguments

- pdist:

  Distribution function (CDF). The package can identify base R
  distributions for potential analytical solutions. For non-base R
  functions, users can apply
  [`add_name_attribute()`](https://primarycensored.epinowcast.org/dev/reference/add_name_attribute.md)
  to yield properly tagged functions if they wish to leverage the
  analytical solutions.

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

  List of primary event distribution arguments.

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

- args:

  Named list of delay distribution parameters.

- pwindow:

  Primary event window. Use `pwindow = 0` for an exactly observed
  primary event, in which case the delay CDF is used directly.

- D:

  Upper truncation point, on the delay from the start of the primary
  event window to the exact secondary event time. Only delays below D
  can be observed. This is before secondary censoring, so a recorded
  delay is at most `D - swindow` when D is a multiple of `swindow`. With
  daily data and `D = 10` the largest is 9. Defaults to Inf, meaning no
  upper truncation.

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

- n:

  Number of rows, used to find parameters given per row.

## Value

A `pcens` object. See
[`new_pcens()`](https://primarycensored.epinowcast.org/dev/reference/new_pcens.md).

## Details

The last object built is kept. A call with the same `pdist`, `dprimary`,
`pprimary` and `primary_args` reuses it with the new `args`, as
[update()](https://primarycensored.epinowcast.org/dev/reference/update.pcens.md)
does, rather than looking up the names and class again. Repeated calls
that change only the delay parameters, as in
[`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md),
then build the object once. `pdist` is resolved to its function first,
and functions are compared as objects with
[`identical()`](https://rdrr.io/r/base/identical.html), so a different
function with the same name is rebuilt. Primary distributions given by
name are not reused. Only the last object is kept, and reuse never
changes results.
