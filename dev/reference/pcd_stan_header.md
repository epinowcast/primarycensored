# Get the path to the C++ header for the Stan functions

Path to the C++ header for the Stan functions that have a C++ version
(see the `cpp` argument of
[`pcd_load_stan_functions()`](https://primarycensored.epinowcast.org/dev/reference/pcd_load_stan_functions.md)).
Models that use them must be compiled with it, for example as the
`user_header` argument of cmdstanr.
[`pcd_cmdstan_model()`](https://primarycensored.epinowcast.org/dev/reference/pcd_cmdstan_model.md)
does this for you.

## Usage

``` r
pcd_stan_header()
```

## Value

A character string with the path to the header.

## See also

Tools for working with package Stan functions
[`pcd_load_stan_functions()`](https://primarycensored.epinowcast.org/dev/reference/pcd_load_stan_functions.md),
[`pcd_stan_compile_args()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_compile_args.md),
[`pcd_stan_dist_id()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_dist_id.md),
[`pcd_stan_files()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_files.md),
[`pcd_stan_function_deps()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_function_deps.md),
[`pcd_stan_functions()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_functions.md),
[`pcd_stan_path()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_path.md)

## Examples

``` r
pcd_stan_header()
#> [1] "/home/runner/work/_temp/Library/primarycensored/include/primarycensored.hpp"
```
