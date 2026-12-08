# Helpers for the exponentially tilted primary event window tests, shared by
# the R (test-pcens-exptilt.R) and Stan (test-stan-exptilt.R) tests.
#
# The references integrate the delay CDF against the tilted window density
# with tight tolerances, to about 1e-12 relative.

# Density of the tilted window on [0, w] written to avoid overflow and
# cancellation: rho exp(rho z) / (exp(rho w) - 1).
exptilt_window_density <- function(z, w, rho) {
  if (abs(rho * w) < 1e-12) {
    return((1 + rho * (z - w / 2)) / w)
  }
  if (rho > 0) {
    rho * exp(rho * (z - w)) / -expm1(-rho * w)
  } else {
    rho * exp(rho * z) / expm1(rho * w)
  }
}

# Reference primary event censored CDF for any delay CDF `cdf(x)`. The
# integral is split at the kink where the delay CDF leaves zero.
exptilt_reference <- function(q, pwindow, rho, cdf) {
  vapply(q, function(qq) {
    integrand <- function(z) {
      cdf(qq - z) * exptilt_window_density(z, pwindow, rho)
    }
    breaks <- c(0, if (qq > 0 && qq < pwindow) qq, pwindow)
    sum(vapply(seq_len(length(breaks) - 1L), function(i) {
      stats::integrate(
        integrand, breaks[i], breaks[i + 1L],
        rel.tol = 1e-13, abs.tol = 0, subdivisions = 2000L
      )$value
    }, numeric(1)))
  }, numeric(1))
}

# One delay with a closed form transform. `rate` is the largest tilt the
# delay admits (Inf for no limit), `dist_id` and `params` are for Stan.
exptilt_family <- function(label, dist, args, dist_id, rate = Inf) {
  list(
    label = label, pdist = dist$p, ddist = dist$d, rdist = dist$r,
    args = args, rate = rate, positive = dist_id != 18L,
    dist_id = dist_id, params = unname(unlist(args))
  )
}

# Delay families with small and large shapes, negative means and a range of
# sdlogs. The generalised gamma needs flexsurv.
exptilt_families <- function() {
  exp_d <- list(p = pexp, d = dexp, r = rexp)
  gamma_d <- list(p = pgamma, d = dgamma, r = rgamma)
  norm_d <- list(p = pnorm, d = dnorm, r = rnorm)
  weibull_d <- list(p = pweibull, d = dweibull, r = rweibull)
  lnorm_d <- list(p = plnorm, d = dlnorm, r = rlnorm)
  families <- list(
    exptilt_family("exponential 2", exp_d, list(rate = 2), 4L, 2),
    exptilt_family("exponential 0.3", exp_d, list(rate = 0.3), 4L, 0.3),
    exptilt_family(
      "gamma 0.6 1.3", gamma_d, list(shape = 0.6, rate = 1.3), 2L, 1.3
    ),
    exptilt_family(
      "gamma 2.5 0.4", gamma_d, list(shape = 2.5, rate = 0.4), 2L, 0.4
    ),
    exptilt_family("gamma 20 4", gamma_d, list(shape = 20, rate = 4), 2L, 4),
    exptilt_family("normal 3 2", norm_d, list(mean = 3, sd = 2), 18L),
    exptilt_family("normal -1 3", norm_d, list(mean = -1, sd = 3), 18L),
    exptilt_family(
      "weibull 1.5 5", weibull_d, list(shape = 1.5, scale = 5), 3L
    ),
    exptilt_family(
      "weibull 0.7 5", weibull_d, list(shape = 0.7, scale = 5), 3L
    ),
    exptilt_family("weibull 3 2", weibull_d, list(shape = 3, scale = 2), 3L),
    exptilt_family(
      "lognormal 1.6 0.5", lnorm_d, list(meanlog = 1.6, sdlog = 0.5), 1L
    ),
    exptilt_family(
      "lognormal 0 1", lnorm_d, list(meanlog = 0, sdlog = 1), 1L
    ),
    exptilt_family(
      "lognormal -1 1.5", lnorm_d, list(meanlog = -1, sdlog = 1.5), 1L
    ),
    exptilt_family(
      "lognormal 1 1.8", lnorm_d, list(meanlog = 1, sdlog = 1.8), 1L
    )
  )
  if (requireNamespace("flexsurv", quietly = TRUE)) {
    gengamma_d <- list(
      p = flexsurv::pgengamma.orig, d = flexsurv::dgengamma.orig,
      r = flexsurv::rgengamma.orig
    )
    families <- c(families, list(
      exptilt_family(
        "gengamma 1.3 4 2.5", gengamma_d,
        list(shape = 1.3, scale = 4, k = 2.5), 5L
      ),
      exptilt_family(
        "gengamma 0.8 3 0.6", gengamma_d,
        list(shape = 0.8, scale = 3, k = 0.6), 5L
      ),
      exptilt_family(
        "gengamma 3 1 0.2", gengamma_d, list(shape = 3, scale = 1, k = 0.2), 5L
      )
    ))
    # Stan takes the log-logistic parameters as [scale, shape]
    llogis_d <- list(
      p = flexsurv::pllogis, d = flexsurv::dllogis, r = flexsurv::rllogis
    )
    families <- c(families, list(
      exptilt_family(
        "loglogistic 5 3", llogis_d, list(scale = 5, shape = 3), 29L
      ),
      exptilt_family(
        "loglogistic 2 1.2", llogis_d, list(scale = 2, shape = 1.2), 29L
      ),
      exptilt_family(
        "loglogistic 0.5 0.6", llogis_d, list(scale = 0.5, shape = 0.6), 29L
      )
    ))
  }
  families
}

# Families picked by label
exptilt_pick <- function(...) {
  families <- exptilt_families()
  families[vapply(families, `[[`, character(1), "label") %in% c(...)]
}

# Tilts for which the exponential and gamma forms are admissible
exptilt_admissible <- function(family, rho) {
  family$rate + rho > 0
}

# Delay CDF of a family as a function of the quantile alone.
exptilt_cdf <- function(family) {
  function(x) do.call(family$pdist, c(list(x), family$args))
}

exptilt_object <- function(family, rho) {
  do.call(
    new_pcens,
    c(
      list(
        pdist = family$pdist, dprimary = dexpgrowth,
        primary_args = list(r = rho)
      ),
      family$args
    )
  )
}

# The closed form CDF at finite q, also for the lognormal with few quantiles
exptilt_closed <- function(family, rho, q, pwindow) {
  .exptilt_cdf_finite(exptilt_object(family, rho), q, pwindow, rho)
}

# Label for a failed expectation.
exptilt_label <- function(family, ...) {
  settings <- list(...)
  paste0(
    family$label, ", ",
    paste(names(settings), unlist(settings), sep = " = ", collapse = ", ")
  )
}

# Largest relative difference, ignoring values that underflow.
max_rel_diff <- function(actual, expected) {
  keep <- expected > 1e-300
  max(abs(actual[keep] / expected[keep] - 1))
}

# Reference PMF from the delay survival function, which does not cancel in
# the upper tail where the CDF is within rounding of 1
exptilt_pmf_reference <- function(family, x, pwindow, rho) {
  survival <- function(u) {
    do.call(family$pdist, c(list(u), family$args, list(lower.tail = FALSE)))
  }
  vapply(x, function(xx) {
    stats::integrate(
      function(z) {
        (survival(xx - z) - survival(xx + 1 - z)) *
          exptilt_window_density(z, pwindow, rho)
      },
      0, pwindow,
      rel.tol = 1e-12, abs.tol = 0, subdivisions = 5000L,
      stop.on.error = FALSE
    )$value
  }, numeric(1))
}

# Log reference for a gamma delay in the lower tail, where the delay
# density varies over many orders of magnitude within the window. The
# integral over the window is scaled by the density at q and split at
# geometric steps from q.
exptilt_gamma_log_reference <- function(q, pwindow, rho, shape, rate) {
  vapply(q, function(qq) {
    scale <- stats::dgamma(qq, shape, rate, log = TRUE)
    top <- min(pwindow, qq)
    breaks <- sort(unique(c(0, top * 10^(-8:0))))
    integral <- sum(vapply(seq_len(length(breaks) - 1L), function(i) {
      stats::integrate(
        function(x) {
          exp(stats::dgamma(qq - x, shape, rate, log = TRUE) - scale) *
            expm1(rho * x) / expm1(rho * pwindow)
        },
        breaks[i], breaks[i + 1L],
        rel.tol = 1e-13, abs.tol = 0, subdivisions = 2000L
      )$value
    }, numeric(1)))
    below <- stats::pgamma(qq - pwindow, shape, rate, log.p = TRUE) - scale
    scale + log(integral + exp(below))
  }, numeric(1))
}

# Log reference for a normal delay, scaled to keep a CDF far below the
# smallest double.
exptilt_normal_log_reference <- function(d, pwindow, rho, mu, sigma) {
  vapply(d, function(dd) {
    log_integrand <- function(z) {
      stats::pnorm((dd - z - mu) / sigma, log.p = TRUE) +
        log(exptilt_window_density(z, pwindow, rho))
    }
    shift <- max(log_integrand(0), log_integrand(pwindow))
    integral <- stats::integrate(
      function(z) exp(vapply(z, log_integrand, numeric(1)) - shift),
      0, pwindow,
      rel.tol = 1e-13, abs.tol = 0, subdivisions = 2000L
    )$value
    shift + log(integral)
  }, numeric(1))
}

# Normal delay with mean -4 and sd 0.3 from 7 to 37 sds below its mean, with
# tilts from |rho| w of 1e-5 to 1e-2 on both sides of the small window limit,
# and its log reference.
exptilt_normal_tail_grid <- function() {
  tail_points <- expand.grid(
    z = c(-37, -27, -13, -7), pwindow = c(1, 7),
    scaled = c(1e-5, 1e-4, 1e-3, 1e-2), sign = c(-1, 1)
  )
  tail_grid <- data.frame(
    d = -4 + 0.3 * tail_points$z, pwindow = tail_points$pwindow,
    rho = tail_points$sign * tail_points$scaled / tail_points$pwindow
  )
  tail_grid$expected <- vapply(seq_len(nrow(tail_grid)), function(i) {
    exptilt_normal_log_reference(
      tail_grid$d[i], tail_grid$pwindow[i], tail_grid$rho[i], -4, 0.3
    )
  }, numeric(1))
  tail_grid
}

# Points just below the limits of the small tilt forms, for an exponential
# delay with a high rate, where the truncation error is largest. The window
# limit is |r| w = 1e-2, with the largest error at q = w / 3. The delay limit
# is |r| q = 5e-3. The last two cases have |r| q just below 1e-2, where the
# small delay form would have an error of about 4e-8.
exptilt_limit_cases <- function() {
  small_window <- lapply(c(-1, 1), function(sign) {
    list(rate = 1e4, pwindow = 1, q = c(0.2, 1 / 3, 0.5), rho = sign * 9.99e-3)
  })
  small_delay <- lapply(c(-1, 1, -2, 2) * 4.995e-3, function(scaled) {
    list(rate = 200, pwindow = 10, q = 0.5, rho = scaled / 0.5)
  })
  c(small_window, small_delay)
}

# Log of the transform of the lognormal density between `lower` and `upper`
# on the z scale, z = (log u - meanlog) / sdlog, for the tilt xi. It
# integrates over many pieces around the part within e^-60 of its peak.
lnorm_tilt_integral <- function(lower, upper, meanlog, sdlog, xi) {
  log_integrand <- function(z) {
    xi * exp(meanlog + sdlog * z) + stats::dnorm(z, log = TRUE)
  }
  z_grid <- seq(lower, upper, length.out = 20001)
  values <- log_integrand(z_grid)
  values[is.na(values)] <- -Inf
  peak <- max(values)
  if (!is.finite(peak)) {
    return(-Inf)
  }
  keep <- which(values > peak - 60)
  lower <- z_grid[max(1L, min(keep) - 1L)]
  upper <- z_grid[min(length(z_grid), max(keep) + 1L)]
  if (upper <= lower) {
    return(peak)
  }
  pieces <- seq(lower, upper, length.out = 81)
  total <- 0
  for (i in seq_len(80)) {
    total <- total + stats::integrate(
      function(z) exp(log_integrand(z) - peak),
      pieces[i], pieces[i + 1L],
      rel.tol = 1e-13, abs.tol = 0, subdivisions = 200L,
      stop.on.error = FALSE
    )$value
  }
  peak + log(total)
}

# Reference lognormal log transform at each `t`, lower or upper. The upper
# transform needs xi <= 0.
lnorm_tilt_reference <- function(t, meanlog, sdlog, xi, upper) {
  vapply(t, function(tt) {
    if (tt <= 0) {
      if (upper) {
        return(lnorm_tilt_integral(-45, 45, meanlog, sdlog, xi))
      }
      return(-Inf)
    }
    zt <- (log(tt) - meanlog) / sdlog
    if (upper) {
      lnorm_tilt_integral(zt, max(zt, 10) + 45, meanlog, sdlog, xi)
    } else {
      lnorm_tilt_integral(min(zt - 15, -45), zt, meanlog, sdlog, xi)
    }
  }, numeric(1))
}
