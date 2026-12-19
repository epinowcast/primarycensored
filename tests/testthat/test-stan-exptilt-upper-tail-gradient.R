skip_on_cran()

# Gradients of the log PMF of an exponentially tilted primary in the far
# upper tail, where the log CDF is within rounding of 0 (about -2e-90 at
# d = 2 here). The log PMF there is a difference of two log CDFs close to 0,
# and the scalar and vectorised paths must both give its gradient.
#
# For an exponential delay with rate lambda and a primary density
# proportional to exp(r u) on [0, pwindow], the log PMF for d >= pwindow is
# log(1 - exp(-lambda)) - lambda d + log(int_0^pwindow g(u) exp(lambda u) du)
# in closed form, which stays accurate in the tail.

exptilt_tail_model_code <- function() {
  paste0(
    "data {\n",
    "  int K;\n",
    "  vector[K + 1] w;\n",
    "  real pwindow;\n",
    "  real r;\n",
    "  int vectorised;\n",
    "}\n",
    "parameters {\n",
    "  real log_rate;\n",
    "}\n",
    "model {\n",
    "  array[1] real params = {exp(log_rate)};\n",
    "  if (vectorised) {\n",
    "    target += dot_product(w, primarycensored_sone_lpmf_vectorized(\n",
    "      K, 0, positive_infinity(), 4, params, pwindow, 2, {r}\n",
    "    ));\n",
    "  } else {\n",
    "    for (d in 0:K) {\n",
    "      target += w[d + 1] * primarycensored_lpmf(\n",
    "        d | 4, params, pwindow, d + 1, 0, positive_infinity(), 2, {r}\n",
    "      );\n",
    "    }\n",
    "  }\n",
    "}\n"
  )
}

# Log PMF at d >= pwindow of an exponential delay with an exponentially
# tilted primary, in closed form.
exptilt_exponential_tail_lpmf <- function(log_rate, d, pwindow, r) {
  rate <- exp(log_rate)
  log_primary <- log(abs(r)) - log(abs(expm1(r * pwindow)))
  log_tilted <- log(abs(expm1((r + rate) * pwindow))) - log(abs(r + rate))
  log(-expm1(-rate)) - rate * d + log_primary + log_tilted
}

# Central difference of the closed form, which has no cancellation.
exptilt_exponential_tail_grad <- function(log_rate, d, pwindow, r,
                                          h = 1e-6) {
  (exptilt_exponential_tail_lpmf(log_rate + h, d, pwindow, r) -
    exptilt_exponential_tail_lpmf(log_rate - h, d, pwindow, r)) / (2 * h)
}

test_that("exponentially tilted log PMF gradients are right in the far
  upper tail", {
  models <- compile_cpp_and_stan( # nolint: object_usage_linter.
    exptilt_tail_model_code(), "pcd_exptilt_upper_tail_gradient"
  )
  # Weights of 0 at d = 0, below pwindow, where the closed form does not
  # apply.
  w <- c(0, 3, 4, 5)
  d <- 0:3
  for (r in c(-2, 0.5)) {
    expected <- sum(w[-1] * vapply(
      d[-1], exptilt_exponential_tail_grad,
      numeric(1),
      log_rate = log(200), pwindow = 1, r = r
    ))
    for (vectorised in c(FALSE, TRUE)) {
      for (path in names(models)) {
        label <- sprintf(
          "r = %g, %s, %s", r,
          if (vectorised) "vectorised" else "scalar", path
        )
        res <- stan_gradient_at( # nolint: object_usage_linter.
          models[[path]],
          data = list(
            K = 3, w = w, pwindow = 1, r = r,
            vectorised = as.integer(vectorised)
          ),
          init = list(log_rate = log(200))
        )
        expect_false(res$rejected, info = label)
        expect_equal(res$gradient, expected, tolerance = 1e-5, info = label)
      }
    }
  }
})
