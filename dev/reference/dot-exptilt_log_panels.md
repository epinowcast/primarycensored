# Log survival function at one delay from panels of the window

The panels run up from the start of the window, where the delay survival
function is largest, and follow how steep the integrand is. They stop
where the rest of the window is below rounding error.

## Usage

``` r
.exptilt_log_panels(log_survival, window_start, log_s, pwindow, rho)
```

## Arguments

- log_survival:

  Function giving the log survival function.

- window_start:

  Start of the window.

- log_s:

  Log survival function at `window_start`.

- pwindow:

  Primary event window. Use `pwindow = 0` for an exactly observed
  primary event, in which case the delay CDF is used directly.

- rho:

  The tilt, the `r` of the exponential growth primary.

## Value

Log survival function.
