skip_on_cran()

# The C++ functions from pcd_stan_header() must return the same values as
# their Stan bodies and the same gradients as Stan's autodiff through those
# bodies. Each probe model below runs one Stan function over a grid of
# delays, primaries, parameters and settings. See helper-stan-cpp.R for the
# shared helpers.

# nolint start: object_usage_linter.
# Each case is a delay and a primary, with lists of delay and primary
# parameters
cpp_cases <- list(
  list(dist_id = 1L, primary = "uniform", params = list(
    c(1.6, 0.42), c(1.5, 0.5), c(0.2, 1.2), c(-1, 0.3), c(3.5, 0.05),
    c(4, 2)
  )),
  list(dist_id = 2L, primary = "uniform", params = list(
    c(1.4, 0.38), c(2, 0.5), c(0.5, 0.2), c(20, 4), c(1.2, 0.02),
    c(50, 0.5), c(5, 1.2)
  )),
  list(dist_id = 3L, primary = "uniform", params = list(
    c(1.5, 5), c(0.7, 2), c(3, 30), c(5, 0.8), c(0.8, 3)
  )),
  list(dist_id = 4L, primary = "uniform", params = list(0.4, 0.05, 2, 10)),
  list(dist_id = 5L, primary = "uniform", params = list(
    c(1.5, 3, 2), c(0.7, 4, 3), c(2, 6, 0.5), c(1, 5, 1), c(3, 8, 20),
    c(1.5, 3, 30), c(0.4, 0.5, 8)
  )),
  list(dist_id = 13L, primary = "uniform", params = list(3, 0.8, 10, 40)),
  list(dist_id = 16L, primary = "uniform", params = list(
    c(3, 10), c(1.5, 2), c(4.3, 12), c(2.5, 0.5), c(40, 200)
  )),
  list(dist_id = 18L, primary = "uniform", params = list(
    c(8, 2), c(3, 0.5), c(-2, 1), c(20, 5), c(0.5, 3), c(40, 1)
  )),
  list(dist_id = 19L, primary = "uniform", params = list(5, 2.5, 12)),
  # The finite-difference test uses the first case, so its y_min is not an
  # integer delay, where G has a kink
  list(dist_id = 21L, primary = "uniform", params = list(
    c(0.9, 2), c(1, 2), c(0.5, 1), c(2, 3.5), c(0.3, 0.7), c(1.5, 1.02),
    c(0.99, 1.5)
  )),
  list(dist_id = 22L, primary = "uniform", params = list(
    c(5, 2), c(3, 0.5), c(10, 4)
  )),
  # Log-logistic, parameters are the scale then the shape. The scalar and
  # PMF probes go through the switch to the numerical CDF in Stan.
  list(dist_id = 29L, primary = "uniform", params = list(
    c(5, 3), c(1, 0.5), c(30, 20), c(10, 1.5), c(2, 8), c(20, 0.8),
    c(1, 20)
  )),
  list(dist_id = 1L, primary = "tilt", params = list(
    c(1.5, 0.5), c(0.2, 1.2), c(3, 0.3)
  )),
  list(dist_id = 4L, primary = "tilt", params = list(0.5, 2)),
  list(dist_id = 2L, primary = "tilt", params = list(
    c(2, 0.5), c(0.6, 1.3), c(20, 4), c(200, 20)
  )),
  list(dist_id = 18L, primary = "tilt", params = list(
    c(3, 2), c(-1, 3), c(8, 1)
  )),
  list(dist_id = 3L, primary = "tilt", params = list(
    c(1.5, 5), c(0.7, 2), c(3, 30)
  )),
  list(dist_id = 5L, primary = "tilt", params = list(
    c(1.5, 5, 2), c(0.8, 3, 0.6)
  )),
  # [scale, shape]
  list(dist_id = 29L, primary = "tilt", params = list(
    c(5, 3), c(2, 1.2), c(0.5, 0.6)
  ))
)

# The id and parameter sets of each primary. With |rho| = 0.004 the small
# window form of primarycensored_exptilt_form() covers the first delays at
# pwindow 0.3 and 1 for delays on the non-negative reals, and at pwindow 2.5
# the delays below 1.25 use the small delay form.
cpp_primaries <- list(
  uniform = list(id = 1L, params = list(numeric(0))),
  tilt = list(id = 2L, params = list(0.2, -0.15, 0.004, -0.004, 1))
)

# The analytical log CDF at integer delays, which uses the C++ uniform
# log CDF for lognormal, gamma and Weibull delays and the C++ tilt
# transform. With the nested autodiff dP/da instead of Eigen's as a third
# model.
vectorized_models <- function() {
  compile_cpp_and_stan(
    cpp_probe_code(
      "  int start;\n  real pwindow;",
      paste(
        "  out = primarycensored_analytical_lcdf_vectorized(start, N,",
        "dist_id, params, pwindow, primary_id, primary_params);"
      )
    ),
    "pcdcppvec",
    fallback = TRUE
  )
}

# The log CDF at single delays
scalar_models <- function() {
  compile_cpp_and_stan(
    cpp_probe_code(
      "  vector[N] d;\n  real pwindow;",
      paste(
        "  for (i in 1:N) out[i] = primarycensored_analytical_lcdf(d[i] |",
        "dist_id, params, pwindow, 0, positive_infinity(), primary_id,",
        "primary_params);"
      )
    ),
    "pcdcppscalar"
  )
}

# The vectorised log PMF with truncation
pmf_models <- function() {
  compile_cpp_and_stan(
    cpp_probe_code(
      "  int max_delay;\n  real L;\n  real D;\n  real pwindow;",
      paste(
        "  out = primarycensored_sone_lpmf_vectorized(max_delay, L, D,",
        "dist_id, params, pwindow, primary_id, primary_params);"
      )
    ),
    "pcdcpppmf"
  )
}

# The tilt transform at -rho with the parameters, at 0 with the parameters
# (the delay CDF, with a data tilt), at -rho with the parameters as data and
# at -rho at a point t exp(rho / 10) that depends on rho, as the split point
# of the truncated logistic series does
pair_models <- function() {
  compile_cpp_and_stan(
    cpp_probe_code(
      "  int M;\n  vector[M] t;\n  array[n_params] real fixed;",
      paste(
        "  real rho = primary_params[1];",
        "  for (i in 1:M) {",
        "    out[(12 * i - 11):(12 * i - 9)] = log_tilt_transform_pair(",
        "      t[i], dist_id, -rho, params);",
        "    out[(12 * i - 8):(12 * i - 6)] = log_tilt_transform_pair(",
        "      t[i], dist_id, 0, params);",
        "    out[(12 * i - 5):(12 * i - 3)] = log_tilt_transform_pair(",
        "      t[i], dist_id, -rho, fixed);",
        "    out[(12 * i - 2):(12 * i)] = log_tilt_transform_pair(",
        "      t[i] * exp(rho / 10), dist_id, -rho, params);",
        "  }",
        sep = "\n"
      )
    ),
    "pcdcpptiltpair"
  )
}

pair_points <- c(-2, 0, 0.5, 1, 3, 10, 40, 100)
scalar_delays <- c(0, 0.5, 1, 1.5, 2.5, 4, 7, 10.25, 15.3, 25, 40, 64.5)

# Whether L is so far into the upper tail that 1 - F(L) < 1e-4, with
# 1 - F(L) the mean of S_T over [L - pwindow, L]. The truncation
# normaliser is then a difference of log CDFs close to 0. It amplifies
# differences of about 1e-13 in the special functions by 1 / (1 - F(L)),
# past the gradient tolerance of 1e-8.
far_upper_L <- function(dist_id, params, setting) {
  at <- setting[2] - setting[4]
  if (!is.finite(at) || at <= 0) {
    return(FALSE)
  }
  surv <- function(at) delay_survival(dist_id, params, at)
  stats::integrate(surv, at, setting[2])$value / setting[4] < 1e-4
}

no_skip <- function(dist_id, params, setting) FALSE

# Each probe has its models, its settings for each primary, the data for a
# setting and whether it is a log PMF
probes <- list(
  vectorized = list(
    models = vectorized_models,
    # start, n, pwindow
    settings = list(
      uniform = list(c(1, 40, 1), c(5, 40, 7), c(1, 70, 3)),
      tilt = list(c(1, 30, 1), c(4, 40, 3))
    ),
    data = function(setting) {
      list(start = setting[1], N = setting[2], pwindow = setting[3])
    },
    skip = no_skip, upper_tail = FALSE
  ),
  scalar = list(
    models = scalar_models,
    # pwindow
    settings = list(uniform = list(1, 1.5, 7, 0.3), tilt = list(1, 2.5, 0.3)),
    data = function(setting) {
      list(d = scalar_delays, N = length(scalar_delays), pwindow = setting)
    },
    skip = no_skip, upper_tail = FALSE
  ),
  pmf = list(
    models = pmf_models,
    # max_delay, L, D, pwindow
    settings = list(
      uniform = list(
        c(14, 0, 15, 1), c(40, 0, 41, 1), c(20, -Inf, Inf, 1),
        c(20, 0, Inf, 3), c(20, 2, 30.5, 1), c(20, 2.5, Inf, 1),
        c(20, -1.5, 21, 7), c(30, 3, 31, 2)
      ),
      tilt = list(c(20, 0, 21, 1), c(20, 0, Inf, 2), c(15, 2, 30, 1))
    ),
    data = function(setting) {
      list(
        max_delay = setting[1], L = setting[2], D = setting[3],
        pwindow = setting[4], N = setting[1] + 1
      )
    },
    skip = far_upper_L, upper_tail = TRUE
  ),
  pair = list(
    models = pair_models,
    settings = list(tilt = list(0)),
    data = function(setting) {
      list(
        M = length(pair_points), t = pair_points, N = 12 * length(pair_points)
      )
    },
    skip = no_skip, upper_tail = FALSE
  )
)

# Data of a probe for one case
probe_data <- function(probe, case, params, primary_params, setting, w) {
  out <- c(
    list(
      dist_id = case$dist_id, n_params = length(params),
      primary_id = cpp_primaries[[case$primary]]$id,
      n_primary = length(primary_params), fixed = as.array(params)
    ),
    probe$data(setting)
  )
  out$w <- w(out$N)
  out
}

# The largest tilt an exponential or gamma delay admits
max_tilt <- function(dist_id, params) {
  switch(as.character(dist_id),
    "4" = params[1],
    "2" = params[2],
    Inf
  )
}

# Calls `check(data, theta, info)` for every case, admissible primary
# parameter set and setting of `probe` that `skip` does not skip, with
# weights from `w(n)`
for_each_case <- function(probe, w, check, skip = no_skip) {
  for (case in cpp_cases) {
    for (setting in probe$settings[[case$primary]]) {
      for (params in case$params) {
        if (skip(case$dist_id, params, setting)) next
        for (primary_params in cpp_primaries[[case$primary]]$params) {
          if (length(primary_params) == 1L &&
            max_tilt(case$dist_id, params) + primary_params <= 0) {
            next
          }
          check(
            probe_data(probe, case, params, primary_params, setting, w),
            cpp_probe_theta(case$dist_id, params, primary_params),
            sprintf(
              "dist %d, params (%s), %s (%s), setting (%s)", case$dist_id,
              toString(params), case$primary, toString(primary_params),
              toString(setting)
            )
          )
        }
      }
    }
  }
}
# nolint end

for (probe_name in names(probes)) {
  probe <- probes[[probe_name]]

  test_that(paste("C++", probe_name, "values match the Stan body"), {
    models <- probe$models()
    for_each_case(
      probe, function(n) rep(1, n),
      function(data, theta, info) {
        expect_cpp_values_match(models, data, theta, info)
      }
    )
  })

  test_that(paste("C++", probe_name, "gradient matches Stan autodiff"), {
    skip_if_no_log_prob()
    models <- probe$models()
    set.seed(1)
    for_each_case(
      probe, function(n) stats::runif(n, 0.5, 1.5),
      function(data, theta, info) {
        expect_cpp_gradient_matches(
          models, data, theta, info, probe$upper_tail, "cpp"
        )
      },
      probe$skip
    )
  })
}

test_that("C++ vectorized gradient with the nested autodiff dP/da matches
  Stan", {
  skip_if_no_log_prob()
  models <- vectorized_models()
  set.seed(3)
  probe <- probes$vectorized
  probe$settings <- list(uniform = list(c(1, 40, 1)))
  for_each_case(
    probe, stats::runif,
    function(data, theta, info) {
      # Gamma, Weibull, generalised gamma and chi-square use dP/da
      if (!data$dist_id %in% c(2L, 3L, 5L, 13L)) {
        return()
      }
      expect_cpp_gradient_matches(
        models, data, theta, paste(info, "fallback"), FALSE, "fallback"
      )
    }
  )
})

test_that("the C++ log-logistic cases reach the numerical CDF", {
  case <- list(dist_id = 29L, primary = "uniform")
  # Whether the log-logistic solution is ill conditioned at the delays `d`,
  # from the Stan log CDFs `out`, as in loglogistic_window_ill_conditioned()
  n_ill <- function(d, params, pwindow, out) {
    sum(.loglogistic_uniform_ill(
      d, pwindow, list(scale = params[1], shape = params[2]), exp(out)
    ))
  }
  ll_params <- list(c(30, 20), c(2, 8), c(1, 20))
  stan_out <- function(models, probe, params, setting) {
    probe_in <- probe_data(
      probe, case, params, numeric(0), setting, function(n) rep(1, n)
    )
    theta <- list(theta = cpp_probe_theta(29L, params, numeric(0)))
    stan_gq(models$stan, probe_in, theta, "out")
  }
  scalar <- scalar_models()
  n_scalar <- 0
  positive <- scalar_delays > 0
  for (params in ll_params) {
    for (setting in probes$scalar$settings$uniform) {
      out <- stan_out(scalar, probes$scalar, params, setting)
      n_scalar <- n_scalar + n_ill(
        scalar_delays[positive], params, setting, out[positive]
      )
    }
  }
  expect_gt(n_scalar, 0)
  vectorized <- vectorized_models()
  n_vectorized <- 0
  for (params in ll_params) {
    for (setting in probes$vectorized$settings$uniform) {
      out <- stan_out(vectorized, probes$vectorized, params, setting)
      d <- setting[1]:setting[2]
      n_vectorized <- n_vectorized + n_ill(d, params, setting[3], out[d])
    }
  }
  expect_gt(n_vectorized, 0)
})

test_that("C++ log-logistic gradient is finite where M underflows", {
  skip_if_no_log_prob()
  models <- scalar_models()
  case <- list(dist_id = 29L, primary = "uniform")
  probe <- function(log_scale) {
    params <- c(exp(log_scale), 1)
    list(
      data = probe_data(
        probes$scalar, case, params, numeric(0), 1, function(n) rep(1, n)
      ),
      theta = cpp_probe_theta(29L, params, numeric(0))
    )
  }
  # Close to the underflow C++ and Stan still agree
  near <- probe(-700)
  expect_cpp_values_match(models, near$data, near$theta, "scale exp(-700)")
  expect_cpp_gradient_matches(
    models, near$data, near$theta, "scale exp(-700)", FALSE, "cpp"
  )
  # With a scale of exp(-744), at the bottom of the subnormal doubles, and
  # shape 1, A = d / scale is above exp(744) for every delay of 1 or more,
  # so the moment ratio and M underflow to 0. Stan's autodiff gives a NaN
  # gradient there, so only the C++ is checked.
  under <- probe(-744)
  init <- list(theta = under$theta)
  out <- stan_gq(models$cpp, under$data, init, "out")
  expect_false(anyNA(out))
  cpp <- stan_log_prob(models$cpp, under$data, init)
  expect_true(all(is.finite(cpp$grad)))
})

test_that("C++ gradients match finite differences", {
  skip_if_no_log_prob()
  set.seed(2)
  h <- 1e-5
  for (probe_name in names(probes)) {
    probe <- probes[[probe_name]]
    models <- probe$models()
    for (case in cpp_cases) {
      settings <- probe$settings[[case$primary]]
      # The tilt is checked through the vectorised log CDF
      if (is.null(settings) ||
        (case$primary == "tilt" && probe_name != "vectorized")) {
        next
      }
      params <- case$params[[1]]
      primary_params <- cpp_primaries[[case$primary]]$params[[1]]
      data <- probe_data(
        probe, case, params, primary_params, settings[[1]],
        function(n) stats::runif(n, 0.5, 1.5)
      )
      theta <- cpp_probe_theta(case$dist_id, params, primary_params)
      cpp <- stan_log_prob(models$cpp, data, list(theta = theta))
      fd <- vapply(seq_along(theta), function(i) {
        shift <- replace(numeric(length(theta)), i, h)
        (stan_log_prob(models$cpp, data, list(theta = theta + shift))$lp -
          stan_log_prob(models$cpp, data, list(theta = theta - shift))$lp) /
          (2 * h)
      }, numeric(1))
      expect_equal(cpp$grad, fd, tolerance = 1e-6, info = toString(params))
    }
  }
})

# testdata/uniform-lpmf-reference.csv holds the truncated log PMF of
# [d - 1, d) and its gradient in theta (see helper-stan-cpp.R), computed
# once at 50 digits with mpmath from G(t) = t F(t) - M(t) for each delay
# (see the C++ header). Elements below -500, and past the mode
# below -10, are left out as in expect_cpp_gradient_matches(), as are
# elements whose reference is NA (not a number even at 50 digits).
test_that("log PMF and gradient with the C++ log CDF match a 50-digit
  reference", {
  skip_if_no_log_prob()
  models <- pmf_models()
  ref <- utils::read.csv(test_path("testdata", "uniform-lpmf-reference.csv"))
  for (rows in split(ref, ref[c("dist_id", "p1", "p2", "max_delay")],
    drop = TRUE
  )) {
    params <- c(rows$p1[1], rows$p2[1])
    n <- rows$max_delay[1] + 1
    case <- list(dist_id = rows$dist_id[1], primary = "uniform")
    data <- probe_data(
      probes$pmf, case, params, numeric(0), c(rows$max_delay[1], 0, n, 1),
      numeric
    )
    theta <- list(theta = cpp_probe_theta(data$dist_id, params, numeric(0)))
    past_mode <- seq_len(n) > which.max(rows$lpmf)
    keep <- !is.na(rows$lpmf) & !is.na(rows$grad1) & !is.na(rows$grad2) &
      rows$lpmf > -500 & !(past_mode & rows$lpmf < -10)
    cpp_lpmf <- stan_gq(models$cpp, data, theta, "out")
    cpp_grad <- t(vapply(which(keep), function(d) {
      data$w <- replace(numeric(n), d, 1)
      stan_log_prob(models$cpp, data, theta)$grad
    }, numeric(2)))
    info <- sprintf("dist %d, params (%s)", data$dist_id, toString(params))
    expect_equal(
      cpp_lpmf[keep], rows$lpmf[keep],
      tolerance = 1e-10, info = info
    )
    expect_equal(
      cpp_grad, as.matrix(rows[keep, c("grad1", "grad2")]),
      tolerance = 1e-9, ignore_attr = TRUE, info = info
    )
  }
})

# Lognormal log CDF and its gradient with respect to (mu, log(sigma)) at d,
# by integrating the delay CDF and its derivatives over the primary window.
# This does not cancel in the lower tail.
lognormal_uniform_lcdf_ref <- function(d, mu, sigma, pwindow) {
  z <- function(t) (log(pmax(t, 1e-300)) - mu) / sigma
  cdf <- function(t) ifelse(t > 0, stats::plnorm(t, mu, sigma), 0)
  dmu <- function(t) ifelse(t > 0, -stats::dnorm(z(t)) / sigma, 0)
  dsigma <- function(t) ifelse(t > 0, -z(t) * stats::dnorm(z(t)), 0)
  over_window <- function(f) {
    stats::integrate(
      function(u) f(d - u), 0, pwindow,
      rel.tol = 1e-13, abs.tol = 0, subdivisions = 1000L
    )$value
  }
  den <- over_window(cdf)
  c(log(den / pwindow), over_window(dmu) / den, over_window(dsigma) / den)
}

# Data for the vectorised probe with one delay and a uniform primary
vectorized_data <- function(dist_id, setting, w) {
  probe_data(
    probes$vectorized, list(dist_id = dist_id, primary = "uniform"),
    c(1, 1), numeric(0), setting, function(n) w
  )
}

test_that("C++ lognormal uniform lcdf gradient is accurate in the lower
  tail", {
  skip_if_no_log_prob()
  models <- vectorized_models()
  mu <- 3.5
  sigma <- 0.05
  # The log CDF runs from about -590 at d = 6 to about -2e-4 at d = 40
  for (d in c(6, 10, 20, 30, 40)) {
    data <- vectorized_data(1L, c(1, 40, 1), replace(numeric(40), d, 1))
    cpp <- stan_log_prob(
      models$cpp, data, list(theta = c(mu, log(sigma)))
    )
    ref <- lognormal_uniform_lcdf_ref(d, mu, sigma, 1)
    expect_equal(cpp$lp, ref[1], tolerance = 1e-10, info = paste("d =", d))
    expect_equal(cpp$grad, ref[2:3], tolerance = 1e-9, info = paste("d =", d))
  }
})

test_that("C++ functions reject invalid arguments as Stan does", {
  skip_if_no_log_prob()
  expect_reject <- function(models, data, theta, message) {
    for (model in models) {
      err <- tryCatch(
        stan_log_prob(model, data, list(theta = theta)),
        error = conditionMessage
      )
      expect_type(err, "character")
      expect_match(err, message, fixed = TRUE)
    }
  }
  models <- vectorized_models()[c("stan", "cpp")]
  data <- vectorized_data(2L, c(1, 10, 1), rep(1, 10))
  expect_reject(models, data, c(log(2), 800), "rate must be positive finite")
  for (case in list(
    list(c(1, 10, 1.5), "pwindow must be a positive"),
    list(c(0, 10, 1), "need 1 <= start <= n")
  )) {
    data <- vectorized_data(1L, case[[1]], rep(1, 10))
    expect_reject(models["cpp"], data, c(1.6, log(0.42)), case[[2]])
  }
  data <- probe_data(
    probes$pmf, list(dist_id = 1L, primary = "uniform"), c(1, 1), numeric(0),
    c(14, 0, 10, 1), function(n) rep(1, n)
  )
  expect_reject(
    pmf_models(), data, c(1.6, log(0.42)), "D must be at least max_delay + 1"
  )
  # The parameters as they are, as the probes take the log of sdlog
  models <- compile_cpp_and_stan(
    sub(
      ": exp(theta[j])", ": theta[j]",
      cpp_probe_code(
        "  int start;\n  real pwindow;",
        paste(
          "  out = primarycensored_analytical_lcdf_vectorized(start, N,",
          "dist_id, params, pwindow, primary_id, primary_params);"
        )
      ),
      fixed = TRUE
    ),
    "pcdcppraw"
  )
  data <- vectorized_data(1L, c(1, 10, 1), rep(1, 10))
  for (sdlog in c(-1, -0.5, 0, Inf)) {
    expect_reject(
      models, data, c(1, sdlog), "sdlog must be positive finite"
    )
  }
  expect_reject(models, data, c(Inf, 1), "meanlog must be finite")
  # The C++ tilt transform rejects an invalid gamma shape as Stan does
  data <- probe_data(
    probes$pair, list(dist_id = 2L, primary = "tilt"), c(2, 0.5), 0.1, 0,
    function(n) rep(1, n)
  )
  expect_reject(
    pair_models(), data, c(800, log(0.5), 0.1), "shape must be positive finite"
  )
})

test_that("C++ and Stan lognormal tilt series are nan if unsettled", {
  # With sdlog 1e300 the series terms overflow to nan, so at a positive tilt
  # the lower transform cannot settle. Both versions give nan rather than
  # throwing, so the callers use the ODE.
  models <- compile_cpp_and_stan(
    paste(
      "generated quantities {",
      "  vector[3] out = primarycensored_tilt_pair(2, 1, 0.5, {0, 1e300});",
      "}",
      sep = "\n"
    ),
    "pcdcpptiltnan"
  )
  outs <- lapply(models, function(model) {
    fit <- model$sample(
      fixed_param = TRUE, chains = 1, iter_sampling = 1, refresh = 0,
      show_messages = FALSE, show_exceptions = FALSE
    )
    as.vector(fit$draws("out", format = "draws_matrix"))
  })
  for (out in outs) {
    expect_true(is.nan(out[1]))
    # CmdStan writes a draw of nan where generated quantities throw, so the
    # upper transform and the loss show that the function returned
    expect_identical(out[2:3], c(Inf, 0))
  }
  expect_identical(outs$cpp, outs$stan)
})
