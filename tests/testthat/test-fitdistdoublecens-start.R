if (!requireNamespace("fitdistrplus", quietly = TRUE)) {
  skip("Package 'fitdistrplus' is required for these tests")
}

start_data <- function(rdist, ..., n = 500, pwindow = 1, swindow = 1,
                       D = Inf, seed = 1) {
  set.seed(seed)
  samples <- rprimarycensored(
    n, rdist, ...,
    pwindow = pwindow, swindow = swindow, D = D
  )
  data.frame(
    left = samples,
    right = samples + swindow,
    pwindow = rep(pwindow, n),
    D = rep(D, n)
  )
}

test_that("default start values use the parameter names of the density", {
  delays <- c(2, 3, 5, 8, 4, 6)
  expect_named(.default_start(delays, "gamma"), c("shape", "rate"))
  expect_named(.default_start(delays, "lnorm"), c("meanlog", "sdlog"))
  expect_named(.default_start(delays, "weibull"), c("shape", "scale"))
  expect_named(.default_start(delays, "exp"), "rate")
  expect_named(.default_start(delays, "norm"), c("mean", "sd"))
  expect_named(.default_start(delays, "logis"), c("location", "scale"))
})

test_that("default start values match the moments of the delays", {
  delays <- c(2, 3, 5, 8, 4, 6)
  m <- mean(delays)
  v <- stats::var(delays)
  gamma_start <- .default_start(delays, "gamma")
  expect_equal(gamma_start$shape / gamma_start$rate, m, tolerance = 1e-12)
  expect_equal(
    gamma_start$shape / gamma_start$rate^2, v, tolerance = 1e-12
  )
  lnorm_start <- .default_start(delays, "lnorm")
  expect_equal(
    exp(lnorm_start$meanlog + lnorm_start$sdlog^2 / 2), m,
    tolerance = 1e-12
  )
  expect_equal(.default_start(delays, "exp")$rate, 1 / m, tolerance = 1e-12)
  expect_equal(
    .default_start(delays, "norm"), list(mean = m, sd = sqrt(v)),
    tolerance = 1e-12
  )
  weibull_start <- .default_start(delays, "weibull")
  expect_equal(
    weibull_start$scale * gamma(1 + 1 / weibull_start$shape), m,
    tolerance = 1e-12
  )
})

test_that("positive support starts floor delays at or below 0", {
  delays <- c(0, 0, 1, 2, 3)
  for (distr in c("gamma", "lnorm", "weibull", "exp")) {
    start <- .default_start(delays, distr)
    expect_true(all(is.finite(unlist(start))), info = distr)
  }
  # Half the smallest positive delay replaces the delays at or below 0
  expect_identical(
    .default_start(delays, "gamma"),
    .default_start(c(0.5, 0.5, 1, 2, 3), "gamma")
  )
  # With no positive delay every delay is floored at 0.5, which has no
  # variance, so the variance is taken as max(m^2, 1) = 1
  expect_equal(
    .default_start(c(-1, -2, 0), "gamma"), list(shape = 0.25, rate = 0.5),
    tolerance = 1e-12
  )
})

test_that("delays without variance use a variance of max(m^2, 1)", {
  expect_equal(
    .default_start(rep(3, 5), "gamma"), list(shape = 1, rate = 1 / 3),
    tolerance = 1e-12
  )
})

test_that("other distributions start from fitdistrplus::mledist()", {
  delays <- c(2, 3, 5, 8)
  start <- .default_start(delays, "unif")
  expect_named(start, c("min", "max"))
  expect_equal(start, list(min = 2, max = 8), tolerance = 1e-6)
  expect_named(.default_start(delays, "unif", fix_names = "min"), "max")
})

test_that("fixed parameters are left out of the default start", {
  delays <- c(2, 3, 5, 8, 4, 6)
  expect_identical(
    .default_start(delays, "gamma", fix_names = "shape"),
    .default_start(delays, "gamma")["rate"]
  )
})

test_that("fitdistdoublecens fits without start for standard delays", {
  cases <- list(
    gamma = list(rdist = rgamma, args = list(shape = 2, rate = 0.5)),
    lnorm = list(rdist = rlnorm, args = list(meanlog = 1.2, sdlog = 0.5)),
    weibull = list(rdist = rweibull, args = list(shape = 1.8, scale = 4))
  )
  for (distr in names(cases)) {
    case <- cases[[distr]]
    data <- do.call(start_data, c(list(case$rdist), case$args))
    fit <- fitdistdoublecens(data, distr = distr)
    expect_s3_class(fit, "fitdist")
    expect_equal(
      as.list(fit$estimate), case$args,
      tolerance = 0.2, info = distr
    )
  }
})

test_that("fitdistdoublecens without start matches the fit with start", {
  data <- start_data(rgamma, shape = 2, rate = 0.5, D = 15)
  with_start <- fitdistdoublecens(
    data, distr = "gamma", start = list(shape = 1, rate = 1)
  )
  without <- fitdistdoublecens(data, distr = "gamma")
  expect_equal(without$estimate, with_start$estimate, tolerance = 1e-3)
})

test_that("fitdistdoublecens without start keeps fixed parameters", {
  data <- start_data(rgamma, shape = 2, rate = 0.5)
  fit <- fitdistdoublecens(
    data, distr = "gamma", fix.arg = list(shape = 2)
  )
  expect_named(fit$estimate, "rate")
  expect_equal(unname(fit$estimate), 0.5, tolerance = 0.2)
})

test_that("a distribution without a default start asks for start", {
  # User-defined distributions are found by name, as for any other
  assign("dmydist", function(x, a) stats::dexp(x, a), envir = globalenv())
  assign("pmydist", function(q, a) stats::pexp(q, a), envir = globalenv())
  withr::defer(rm("dmydist", "pmydist", envir = globalenv()))
  data <- start_data(rexp, rate = 0.5, n = 100)
  expect_silent(try(
    fitdistdoublecens(data, distr = "mydist"),
    silent = TRUE
  ))
  expect_error(
    fitdistdoublecens(data, distr = "mydist"),
    "Supply `start`"
  )
})
