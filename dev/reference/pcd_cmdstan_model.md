# Create a CmdStanModel with primarycensored Stan functions

This function creates a CmdStanModel object using the Stan model and
functions from primarycensored and optionally includes additional
user-specified Stan files.

## Usage

``` r
pcd_cmdstan_model(
  include_paths = primarycensored::pcd_stan_path(),
  ...,
  cpp = TRUE
)
```

## Arguments

- include_paths:

  Character vector of paths to include for Stan compilation. Defaults to
  the result of
  [`pcd_stan_path()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_path.md).

- ...:

  Additional arguments passed to cmdstanr::cmdstan_model().

- cpp:

  Logical, whether to use the faster C++ versions of the Stan functions
  that have one (see
  [`pcd_stan_header()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_header.md)).
  When TRUE, and `include_paths` contains
  [`pcd_stan_path()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_path.md),
  the Stan files are written to a directory in the session's temporary
  directory with those functions declared without a body. That directory
  replaces
  [`pcd_stan_path()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_path.md)
  in `include_paths`, the header is passed as `user_header` unless one
  is given in `...`, and the model is compiled there unless `dir` is
  given in `...`. Later calls in the same session reuse the compiled
  model. Default is TRUE.

## Value

A CmdStanModel object.

## Details

The underlying Stan model (`pcens_model.stan`) supports various
features:

- Multiple probability distributions for modeling delays

- Primary and secondary censoring

- Truncation

- Optional use of reduce_sum for improved performance (via within chain
  parallelism).

- Flexible prior specifications

- Optional computation of log-likelihood for model comparison

## See also

Modelling wrappers for external fitting packages
[`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md),
[`pcd_as_stan_data()`](https://primarycensored.epinowcast.org/dev/reference/pcd_as_stan_data.md)

## Examples

``` r
if (!is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE))) {
  model <- pcd_cmdstan_model(compile = FALSE)
  model
}
#> Error in (function (stan_file = NULL, exe_file = NULL, quiet = TRUE, dir = NULL,     pedantic = FALSE, include_paths = NULL, user_header = NULL,     cpp_options = NULL, stanc_options = NULL, force_recompile = NULL) {    if (is.null(exe_file) && is.null(stan_file)) {        stop("Unable to create a `CmdStanModel` object. ", "Both `stan_file` and `exe_file` are undefined.",             call. = FALSE)    }    if (!is.null(exe_file) && !is.null(stan_file)) {        stop("`stan_file` and `exe_file` cannot both be supplied. ",             "Use `dir` to choose where the executable for a Stan program is built.",             call. = FALSE)    }    CmdStanModel$new(stan_file = stan_file, exe_file = exe_file,         quiet = quiet, dir = dir, pedantic = pedantic, include_paths = include_paths,         user_header = user_header, cpp_options = cpp_options,         stanc_options = stanc_options, force_recompile = force_recompile)})("/home/runner/work/_temp/Library/primarycensored/stan/pcens_model.stan",     include_paths = "/tmp/Rtmpk9AoYI/primarycensored_cpp_stan",     compile = FALSE, user_header = "/home/runner/work/_temp/Library/primarycensored/include/primarycensored.hpp",     dir = "/tmp/Rtmpk9AoYI/primarycensored_cpp_stan"): unused argument (compile = FALSE)
```
