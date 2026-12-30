# Load Stan functions as a string

Load Stan functions as a string

## Usage

``` r
pcd_load_stan_functions(
  functions = NULL,
  stan_path = primarycensored::pcd_stan_path(),
  wrap_in_block = FALSE,
  write_to_file = FALSE,
  output_file = "pcd_functions.stan",
  dependencies = FALSE,
  overloads = list(),
  cpp = TRUE
)
```

## Arguments

- functions:

  Character vector of function names to load. Defaults to all functions.

- stan_path:

  Character string, the path to the Stan code. Defaults to the path to
  the Stan code in the primarycensored package.

- wrap_in_block:

  Logical, whether to wrap the functions in a `functions{}` block.
  Default is FALSE.

- write_to_file:

  Logical, whether to write the output to a file. Default is FALSE.

- output_file:

  Character string, the path to write the output file if write_to_file
  is TRUE. Defaults to "pcd_functions.stan".

- dependencies:

  Logical, whether to include all functions that the requested functions
  depend on. When TRUE, recursively finds and includes all dependencies
  in the correct order (dependencies before the functions that use
  them). Default is FALSE.

- overloads:

  A named list choosing which definitions to keep of functions that have
  several definitions with different argument types (overloads). Each
  element is named after a function and is either the position of the
  definitions to keep, in the order they appear in the Stan files, or a
  string matched against their signatures. Only one definition of each
  overloaded function is kept by default, the first, as cmdstanr cannot
  expose overloaded functions to R. For example,
  `list(primarycensored_lpmf = 2)` or
  `list(primarycensored_lpmf = "array[] int n")` keeps the grouped
  `primarycensored_lpmf()` in place of the per-delay one, and
  `list(primarycensored_lpmf = 1:2)` keeps both. The code does not
  compile if another loaded function calls a definition that is left
  out, so to keep only a later definition load that function with
  `dependencies = TRUE` rather than loading all functions.

- cpp:

  Logical, whether to declare the functions that have a C++ version
  without a body, so that the faster C++ versions are used. Default is
  TRUE. If the code declares any of them, the model must be compiled
  with the header from
  [`pcd_stan_header()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_header.md),
  and with `write_to_file = TRUE` the header and the files it includes
  are copied into the directory of `output_file`. With
  `dependencies = TRUE`, the Stan functions that only these functions
  call are left out. Use FALSE for Stan code that compiles on its own,
  for example as `model_code` in rstan or with `expose_functions()` in
  cmdstanr.

## Value

A character string containing the requested Stan functions

## See also

Tools for working with package Stan functions
[`pcd_stan_compile_args()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_compile_args.md),
[`pcd_stan_dist_id()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_dist_id.md),
[`pcd_stan_files()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_files.md),
[`pcd_stan_function_deps()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_function_deps.md),
[`pcd_stan_functions()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_functions.md),
[`pcd_stan_header()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_header.md),
[`pcd_stan_path()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_path.md)

## Examples

``` r
# The grouped overload of primarycensored_lpmf
pcd_load_stan_functions(
  "primarycensored_lpmf",
  overloads = list(primarycensored_lpmf = "array[] int n")
)
#> [1] "// Stan functions from primarycensored version 1.6.0.1001\nreal primarycensored_lpmf(data array[] int n, data array[] real points,\n                          data array[] int lower_index,\n                          data array[] int upper_index, data int dist_id,\n                          array[] real params, data real pwindow,\n                          data real L, data real D, data int primary_id,\n                          array[] real primary_params) {\n  int n_points = size(points);\n  if (n_points == 0) {\n    return 0;\n  }\n  if (points[1] < L || points[n_points] > D) {\n    reject(\"Points must be within [L, D]. They span \", points[1], \" to \",\n           points[n_points], \" and [L, D] is [\", L, \", \", D, \"].\");\n  }\n  // In the upper tail the masses do not come from CDFs, as in the per-delay\n  // overload. With whole number points and window they are sums of the masses\n  // of each day from `tail_start`, and no CDF is needed there.\n  int survival = check_for_survival(dist_id, primary_id);\n  int by_day = survival && pwindow >= 1 && floor(pwindow) == pwindow\n               && points[n_points] >= 2 && points[n_points] < 1e6\n               && (dist_has_positive_support(dist_id) || points[1] >= 1);\n  for (k in 1:n_points) by_day = by_day && floor(points[k]) == points[k];\n  int last = by_day ? to_int(points[n_points]) : 0;\n  real tail_start = positive_infinity();\n  if (by_day) {\n    tail_start = primarycensored_tail_start(\n      1, last, dist_id, params, to_int(pwindow), primary_id\n    );\n  }\n  array[n_points] int needs_cdf = rep_array(0, n_points);\n  for (j in 1:size(n)) {\n    if (points[lower_index[j]] < tail_start) {\n      needs_cdf[lower_index[j]] = 1;\n      needs_cdf[upper_index[j]] = 1;\n    }\n  }\n  vector[n_points] log_cdfs;\n  vector[n_points] log_ccdfs;\n  array[n_points] int tail = rep_array(0, n_points);\n  for (k in 1:n_points) {\n    if (needs_cdf[k]) {\n      log_cdfs[k] = primarycensored_lcdf(\n        points[k] | dist_id, params, pwindow,\n        dist_has_positive_support(dist_id) ? 0.0 : negative_infinity(),\n        positive_infinity(), primary_id, primary_params\n      );\n      tail[k] = survival && primarycensored_use_survival(\n        points[k], log_cdfs[k], dist_id, params, pwindow, primary_id\n      );\n    } else {\n      tail[k] = 1;\n    }\n    if (tail[k] && !by_day) {\n      log_ccdfs[k] = primarycensored_analytical_lccdf(\n        points[k] | dist_id, params, pwindow, primary_id, primary_params\n      );\n    }\n  }\n  vector[max(last - 1, 0)] log_days;\n  if (by_day) {\n    // The first day whose mass is needed\n    int first = last;\n    for (j in 1:size(n)) {\n      if (tail[lower_index[j]]) {\n        first = min(first, to_int(points[lower_index[j]]));\n      }\n    }\n    if (first < last) {\n      log_days = primarycensored_tail_lpmf_vectorized(\n        first, last - 1, dist_id, params, pwindow, primary_id, primary_params\n      );\n    }\n  }\n  real lp = 0;\n  for (j in 1:size(n)) {\n    int from = lower_index[j];\n    int to = upper_index[j];\n    if (!(tail[from] && tail[to])) {\n      lp += n[j] * primarycensored_log_cdf_diff(\n        log_cdfs[to], log_cdfs[from]\n      );\n    } else if (by_day) {\n      lp += n[j] * log_sum_exp(\n        log_days[to_int(points[from]):(to_int(points[to]) - 1)]\n      );\n    } else {\n      lp += n[j] * primarycensored_log_cdf_diff(\n        log_ccdfs[from], log_ccdfs[to]\n      );\n    }\n  }\n  // Skip the normalization when F(L) = 0 makes it a no-op, as in the\n  // per-delay overload\n  if (!is_inf(D) || L > 0 ||\n      (!is_inf(L) && !dist_has_positive_support(dist_id))) {\n    vector[2] bounds = primarycensored_truncation_bounds(\n      L, D, dist_id, params, pwindow, primary_id, primary_params\n    );\n    lp -= sum(n) * primarycensored_lpmf_log_normalizer(\n      bounds[2], bounds[1], L, D, dist_id, params, pwindow, primary_id,\n      primary_params\n    );\n  }\n  return lp;\n}"
```
