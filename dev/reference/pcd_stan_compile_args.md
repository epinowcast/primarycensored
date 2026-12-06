# Compiler arguments for Stan code that uses the C++ functions

Gives what rstan or cmdstanr need to compile Stan code that uses the
functions that have a C++ version (see
[`pcd_stan_header()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_header.md)),
for packages that build their own models, for example with brms.

## Usage

``` r
pcd_stan_compile_args(code = NULL, backend = c("cmdstanr", "rstan"))
```

## Arguments

- code:

  Character vector of Stan code, or `NULL`. If given, arguments are
  returned only when the code uses one of the C++ functions; otherwise
  they are empty.

- backend:

  Character string, the backend that compiles the model: "cmdstanr" or
  "rstan".

## Value

A list with elements:

- `stan_model_args`: a list of arguments for
  [`cmdstanr::cmdstan_model()`](https://mc-stan.org/cmdstanr/reference/cmdstan_model.html)
  or `rstan::stan_model()`, as taken by the `stan_model_args` argument
  of `brms::brm()`.

- `env`: a named character vector of environment variables to set while
  the model compiles, for example with
  [`withr::local_envvar()`](https://withr.r-lib.org/reference/with_envvar.html).

## Details

The header works whether the code declares these functions without a
body (`pcd_load_stan_functions(cpp = TRUE)`) or keeps the Stan bodies
(`cpp = FALSE`). With the bodies the header's versions are used for
parameters, and `brms::expose_functions()`, cmdstanr's model methods and
recompiling without the header still work.

cmdstanr takes the header as `user_header`. rstan places its `includes`
inside the model's namespace, where the header cannot go, so the header
is included through `PKG_CXXFLAGS` instead. Set `env` again when an
rstan model is recompiled, for example by
`update(fit, recompile = TRUE)` in brms; without it, code with the Stan
bodies compiles without the header.

## See also

Tools for working with package Stan functions
[`pcd_load_stan_functions()`](https://primarycensored.epinowcast.org/dev/reference/pcd_load_stan_functions.md),
[`pcd_stan_dist_id()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_dist_id.md),
[`pcd_stan_files()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_files.md),
[`pcd_stan_function_deps()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_function_deps.md),
[`pcd_stan_functions()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_functions.md),
[`pcd_stan_header()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_header.md),
[`pcd_stan_path()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_path.md)

## Examples

``` r
pcd_stan_compile_args(backend = "cmdstanr")
#> $stan_model_args
#> $stan_model_args$user_header
#> [1] "/home/runner/work/_temp/Library/primarycensored/include/primarycensored.hpp"
#> 
#> 
#> $env
#> character(0)
#> 

code <- pcd_load_stan_functions("primarycensored_lcdf", cpp = FALSE)
pcd_stan_compile_args(code, backend = "rstan")
#> $stan_model_args
#> list()
#> 
#> $env
#> character(0)
#> 
```
