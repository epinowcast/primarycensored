skip_on_cran()

# The C++ uniform primary log CDF of gamma type delays has to have the right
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

test_that("the C++ uniform primary log CDF has an exact gradient at a large
  shape", {
  skip_if_no_log_prob()
  model <- large_shape_models()$cpp
  for (i in seq_len(nrow(large_shape_exact))) {
    exact <- large_shape_exact[i, ]
    rate <- large_shape_rate(exact[["k"]], exact[["z"]])
    grad <- exact[c("by_k", "by_rate")] * c(exact[["k"]], rate)
    for (dist_id in c(2L, 5L)) {
      # The generalised gamma terms cancel more as the shape grows
      tolerance <- if (dist_id == 2L) 1e-6 else 5e-11 * exact[["k"]] + 1e-8
      out <- stan_log_prob(
        model, list(dist_id = dist_id, k = exact[["k"]], rate = rate),
        list(theta = c(0, 0))
      )
      info <- toString(c(exact[c("k", "z")], dist_id))
      expect_lt(abs(out$lp / exact[["log"]] - 1), tolerance, label = info)
      expect_lt(max(abs(out$grad / grad - 1)), tolerance, label = info)
    }
  }
})
# nolint end
