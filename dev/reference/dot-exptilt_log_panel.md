# Log integral of the survival function over one panel of the window

Log integral of the survival function over one panel of the window

## Usage

``` r
.exptilt_log_panel(log_survival, window_start, from, width, pwindow, rho)
```

## Arguments

- log_survival:

  Function giving the log survival function.

- window_start:

  Vector of the starts of the windows.

- from:

  Start of the panel, from the start of the window.

- width:

  Width of the panel.

- pwindow:

  Primary event window. Use `pwindow = 0` for an exactly observed
  primary event, in which case the delay CDF is used directly.

- rho:

  The tilt, the `r` of the exponential growth primary.

## Value

Vector of the logs of the integrals of the delay survival function times
the primary density.
