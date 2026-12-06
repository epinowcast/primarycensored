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

- cpp:

  Logical, whether to declare the functions that have a C++ version
  without a body, so that the faster C++ versions are used. Default is
  TRUE. If the code declares any of them, the model must be compiled
  with the header from
  [`pcd_stan_header()`](https://primarycensored.epinowcast.org/reference/pcd_stan_header.md),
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
[`pcd_stan_dist_id()`](https://primarycensored.epinowcast.org/reference/pcd_stan_dist_id.md),
[`pcd_stan_files()`](https://primarycensored.epinowcast.org/reference/pcd_stan_files.md),
[`pcd_stan_function_deps()`](https://primarycensored.epinowcast.org/reference/pcd_stan_function_deps.md),
[`pcd_stan_functions()`](https://primarycensored.epinowcast.org/reference/pcd_stan_functions.md),
[`pcd_stan_header()`](https://primarycensored.epinowcast.org/reference/pcd_stan_header.md),
[`pcd_stan_path()`](https://primarycensored.epinowcast.org/reference/pcd_stan_path.md)
