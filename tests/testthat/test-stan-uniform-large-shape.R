skip_on_cran()

# The uniform primary log CDF of gamma type delays has to have the right
# gradient at every shape a sampler can try.

# nolint start: object_usage_linter.
# theta moves the logs of the shape and rate. A generalised gamma with a
# shape of 1 is the same delay as the gamma.
large_shape_models <- function() {
  compile_cpp_and_stan(
    paste(
      "data {\n  int dist_id;\n  real k;\n  real rate;\n}",
      "parameters {\n  vector[2] theta;\n}",
      "model {",
      "  real a = k * exp(theta[1]);",
      "  real b = rate * exp(theta[2]);",
      "  if (dist_id == 2) {",
      "    target += primarycensored_uniform_lcdf(5 | dist_id, {a, b}, 1);",
      "  } else {",
      "    target += primarycensored_uniform_lcdf(",
      "      5 | dist_id, {1.0, 1 / b, a}, 1",
      "    );",
      "  }\n}",
      sep = "\n"
    ),
    "pcdcpplargeshape"
  )
}

# The rate that puts a delay of 5 days `z` standard deviations from the mean
large_shape_rate <- function(k, z) (k + z * sqrt(k)) / 5

# Shape, z, the log CDF at 5 days, and its derivatives in the shape and rate,
# from integrals of the density in Python's mpmath with 90 digits
large_shape_exact <- matrix(
  c(
    1e3, -3, -10.0078780541, -0.116254213897, 0.608424830831,
    1e3, -0.5, -3.45862465232, -0.0493510313332, 0.246185847579,
    1e3, 0.2, -2.52863811836, -0.035942778878, 0.1766672094,
    1e3, 3, -0.83628338782, -0.010519486473, 0.0480354952749,
    1e5, -3, -12.044100798, -0.0112129302274, 0.0563074306132,
    1e5, -0.5, -5.76689903759, -0.00493293540656, 0.0246591557806,
    1e5, 0.2, -4.82694723702, -0.00361175621768, 0.0180280918748,
    1e5, 3, -3.05772254504, -0.00105248336708, 0.00521292458543,
    1e6, -3, -13.1766207104, -0.00353658737494, 0.0177070189972,
    1e6, -0.5, -6.91863038529, -0.00155989109292, 0.00779890468289,
    1e6, 0.2, -5.97791810061, -0.00114256403659, 0.00570974957965,
    1e6, 3, -4.20257172769, -0.000332835783517, 0.00165919759504,
    1e7, -3, -14.3220166106, -0.00111744756043, 0.00558963988184,
    1e7, -0.5, -8.07006188427, -0.000493276982928, 0.00246632987906,
    1e7, 0.2, -7.12910901566, -0.000361353177986, 0.00180645877643,
    1e7, 3, -5.35181801366, -0.000105253038481, 0.000525766036508,
    1e8, -3, -15.4714484227, -0.000353276167807, 0.00176662085366,
    1e8, -0.5, -9.22139839052, -0.000155987492635, 0.000779931960966,
    1e8, 0.2, -8.28036943284, -0.000114274180682, 0.00057134019038,
    1e8, 3, -6.50246260146, -3.32840451383e-5, 0.000166370277644,
    1e10, -3, -17.7732595843, -3.53237992543e-5, 0.000176621395614,
    1e10, -0.5, -11.5240017835, -1.55987332598e-5, 7.79936112827e-5,
    1e10, 0.2, -10.582941154, -1.14275959277e-5, 5.71376725011e-5,
    1e10, 3, -8.80477787199, -3.32840916759e-6, 1.66415462223e-5
  ),
  ncol = 5, byrow = TRUE,
  dimnames = list(NULL, c("k", "z", "log", "by_k", "by_rate"))
)

test_that("the uniform primary log CDF has an exact gradient at a large
  shape", {
  skip_if_no_log_prob()
  models <- large_shape_models()
  for (i in seq_len(nrow(large_shape_exact))) {
    exact <- large_shape_exact[i, ]
    rate <- large_shape_rate(exact[["k"]], exact[["z"]])
    grad <- exact[c("by_k", "by_rate")] * c(exact[["k"]], rate)
    # The two terms of the log CDF cancel more as the shape grows
    tolerance <- max(1e-6, 1e-13 * exact[["k"]])
    for (dist_id in c(2L, 5L)) {
      for (model in names(models)) {
        out <- stan_log_prob(
          models[[model]],
          list(dist_id = dist_id, k = exact[["k"]], rate = rate),
          list(theta = c(0, 0))
        )
        info <- toString(c(model, exact[c("k", "z")], dist_id))
        expect_lt(abs(out$lp / exact[["log"]] - 1), tolerance, label = info)
        expect_lt(max(abs(out$grad / grad - 1)), tolerance, label = info)
      }
    }
  }
})

test_that("the log PMF has the right gradient at a large shape where most days
  have next to no mass", {
  skip_if_no_log_prob()
  models <- compile_cpp_and_stan(
    cpp_probe_code(
      "",
      paste(
        "  out = primarycensored_sone_lpmf_vectorized(N - 1, 0, N, dist_id,",
        "params, 1, primary_id, primary_params);"
      )
    ),
    "pcdlargeshapelpmf"
  )
  # The mass of a delay of 4 is the CDF at 5. The delays are so close to 5 days
  # that a growing primary only scales it by its density at 0.
  growth <- 0.1
  shapes <- large_shape_exact[, "k"]
  for (i in which(shapes %in% c(1e6, 1e8, 1e10))) {
    exact <- large_shape_exact[i, ]
    k <- exact[["k"]]
    rate <- large_shape_rate(k, exact[["z"]])
    grad <- exact[c("by_k", "by_rate")] * c(k, rate)
    for (dist_id in c(2L, 5L)) {
      params <- if (dist_id == 2L) c(k, rate) else c(1, 1 / rate, k)
      by <- if (dist_id == 2L) 1:2 else 3:2
      sign <- if (dist_id == 2L) c(1, 1) else c(1, -1)
      for (r in list(NULL, growth)) {
        lp <- exact[["log"]] +
          if (is.null(r)) 0 else log(growth / expm1(growth))
        data <- list(
          dist_id = dist_id, n_params = length(params),
          primary_id = 1L + length(r), n_primary = length(r), N = 10L,
          w = as.numeric(0:9 == 4)
        )
        for (model in names(models)) {
          info <- toString(c(model, k, exact[["z"]], dist_id, r))
          res <- stan_log_prob(
            models[[model]], data, list(theta = c(log(params), r))
          )
          expect_true(all(is.finite(res$grad)), info = info)
          expect_equal(res$lp, lp, tolerance = 1e-3, info = info)
          expect_equal(
            res$grad[by] * sign, unname(grad),
            tolerance = 2e-3, info = info
          )
        }
      }
    }
  }
})

test_that("the generalised gamma log PMF gradient is right when the first
  delays are far below a large shape", {
  skip_if_no_log_prob()
  models <- compile_cpp_and_stan(
    cpp_probe_code(
      "",
      paste(
        "  out = primarycensored_sone_lpmf_vectorized(N - 1, 0, N, dist_id,",
        "params, 1, primary_id, primary_params);"
      )
    ),
    "pcdlargeshapepower"
  )
  # The mean is about 60 days, so x at a day is about exp(-41) of the shape
  params <- c(10, 60 / 1500^0.1, 1500)
  target <- function(theta) {
    p <- exp(theta)
    cdf <- function(t) pgamma((t / p[2])^p[1], p[3])
    mass <- function(d) {
      stats::integrate(
        function(u) cdf(d + 1 - u) - cdf(d - u), 0, 1,
        rel.tol = 1e-11
      )$value
    }
    log(mass(59)) + log(mass(60))
  }
  theta <- log(params)
  expected <- vapply(1:3, function(j) {
    at <- function(e) target(replace(theta, j, theta[j] + e))
    (8 * (at(1e-4) - at(-1e-4)) - at(2e-4) + at(-2e-4)) / 12e-4
  }, numeric(1))
  for (r in list(NULL, 1e-9)) {
    stan_data <- list(
      dist_id = 5L, n_params = 3L, primary_id = 1L + length(r),
      n_primary = length(r), N = 80L, w = as.numeric(0:79 %in% 59:60)
    )
    for (model in names(models)) {
      res <- stan_log_prob(
        models[[model]], stan_data, list(theta = c(theta, r))
      )
      info <- toString(c(model, r))
      expect_equal(res$lp, target(theta), tolerance = 1e-7, info = info)
      expect_equal(res$grad[1:3], expected, tolerance = 1e-5, info = info)
    }
  }
})
# nolint end
