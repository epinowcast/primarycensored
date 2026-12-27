# Log mass of [d, d + 1) for a primary that grows at rate `r` over
# [0, pwindow), from the log survival function `log_s` of the delay. `r = 0`
# is a uniform primary.
ref_growth_log_mass <- function(log_s, d, pwindow, r) {
  log_norm <- log(if (r == 0) pwindow else expm1(r * pwindow) / r)
  vapply(d, function(t) {
    # Scaled by the largest value, at the start of the delay window
    scale <- log_s(t - pwindow) + r * pwindow
    area <- stats::integrate(function(p) {
      a <- log_s(t - p)
      exp(a + r * p - scale) * -expm1(log_s(t + 1 - p) - a)
    }, 0, pwindow, rel.tol = 1e-11, abs.tol = 0, subdivisions = 1000L)$value
    log(area) - log_norm + scale
  }, numeric(1))
}

# Delays with a log survival function that is exact in the upper tail
growth_tail_cases <- list(
  list(
    name = "lognormal", dist_id = 1L, params = c(1.3, 0.2),
    pdist = plnorm, args = c("meanlog", "sdlog"),
    log_s = function(t, p) plnorm(t, p[1], p[2], FALSE, TRUE)
  ),
  list(
    name = "gamma", dist_id = 2L, params = c(3, 1.2),
    pdist = pgamma, args = c("shape", "rate"),
    log_s = function(t, p) {
      pgamma(t, p[1], p[2], lower.tail = FALSE, log.p = TRUE)
    }
  ),
  list(
    name = "Weibull", dist_id = 3L, params = c(1.5, 3),
    pdist = pweibull, args = c("shape", "scale"),
    log_s = function(t, p) pweibull(t, p[1], p[2], FALSE, TRUE)
  ),
  list(
    name = "exponential", dist_id = 4L, params = 1,
    pdist = pexp, args = "rate",
    log_s = function(t, p) pexp(t, p[1], FALSE, TRUE)
  ),
  list(
    name = "generalised gamma", dist_id = 5L, params = c(2.5, 8, 4),
    log_s = function(t, p) {
      pgamma((t / p[2])^p[1], p[3], lower.tail = FALSE, log.p = TRUE)
    }
  ),
  list(
    name = "normal", dist_id = 18L, params = c(5, 2),
    pdist = pnorm, args = c("mean", "sd"),
    log_s = function(t, p) pnorm(t, p[1], p[2], FALSE, TRUE)
  ),
  list(
    name = "log-logistic", dist_id = 29L, params = c(2, 8),
    log_s = function(t, p) plogis(-p[2] * (log(t) - log(p[1])), log.p = TRUE)
  )
)

# Delays up to 60 days with a delay survival function between exp(-600) and
# 1e-6 at the start of the primary window
growth_tail_delays <- function(case, pwindow) {
  d <- pwindow:60
  log_s <- case$log_s(d - pwindow, case$params)
  d[log_s < log(1e-6) & log_s > -600]
}

# Short delays in a wide window, where the mass of the window is close to its
# start. The integral is over the log of the distance from the start.
short_delay_cases <- list(
  list(dist_id = 1L, params = c(-3, 0.5), r = -1, pwindow = 6.5, d = 7),
  list(dist_id = 3L, params = c(0.5, 0.01), r = -1.3, pwindow = 6.9, d = 7),
  list(dist_id = 3L, params = c(0.5, 1e-4), r = -0.3, pwindow = 6.9, d = 7),
  list(dist_id = 2L, params = c(3, 500), r = -1, pwindow = 6.99, d = 7)
)

ref_short_delay_log_mass <- function(case) {
  survival <- function(t) {
    p <- case$params
    switch(as.character(case$dist_id),
      "1" = plnorm(t, p[1], p[2], lower.tail = FALSE),
      "2" = pgamma(t, p[1], p[2], lower.tail = FALSE),
      "3" = pweibull(t, p[1], p[2], lower.tail = FALSE)
    )
  }
  # Far more points than the panels use, on a log scale
  u <- seq(log(1e-14), log(case$pwindow), length.out = 2e5 + 1)
  s <- exp(u)
  start <- case$d - case$pwindow
  f <- (survival(start + s) - survival(start + 1 + s)) *
    exp(-case$r * s) * s
  area <- sum((f[-1] + f[-length(f)]) / 2 * diff(u))
  log(area) + case$r * case$pwindow -
    log(expm1(case$r * case$pwindow) / case$r)
}
