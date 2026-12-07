skip_on_cran()

# Shape gradients of the uniform primary log CDF for small Weibull and
# generalised gamma shapes (#393). The partial expectation term needs
# log P(a, x) with a = k + 1 / shape, so a is large when the shape is small,
# and Stan's gamma_lcdf() shape gradient is then inaccurate where x is small
# against a.
#
# The reference differentiates the censored CDF under the integral. With
# x = (t / scale)^shape and F(t) = P(k, x), dF / dlog(shape) is
# dgamma(x, k) * x * shape * log(t / scale). This needs no finite
# differences, which are too coarse for gradients as small as 1e-5.

small_shape_model_code <- function() {
  paste0(
    "data {\n",
    "  int dist_id;\n",
    "  real d;\n",
    "  real pwindow;\n",
    "  int n_other;\n",
    "  array[n_other] real other;\n",
    "}\n",
    "parameters {\n",
    "  real log_shape;\n",
    "}\n",
    "model {\n",
    "  array[n_other + 1] real params;\n",
    "  params[1] = exp(log_shape);\n",
    "  for (j in 1:n_other) {\n",
    "    params[j + 1] = other[j];\n",
    "  }\n",
    "  target += primarycensored_lcdf(d | dist_id, params, pwindow, 0,\n",
    "    positive_infinity(), 1, {0.0});\n",
    "}\n"
  )
}

# Gradient with respect to log(shape) of the log of the uniform primary
# censored CDF of a Stacy generalised gamma, F(t) = P(k, (t / scale)^shape).
# The Weibull is k = 1.
stacy_uniform_lcdf_grad <- function(shape, scale, k, d, pwindow) {
  x <- function(t) (pmax(t, 0) / scale)^shape
  cdf <- function(u) stats::pgamma(x(d - u), k)
  dcdf <- function(u) {
    delay <- d - u
    ifelse(
      delay > 0,
      stats::dgamma(x(delay), k) * x(delay) * shape * log(delay / scale),
      0
    )
  }
  integral <- function(f) {
    stats::integrate(f, 0, pwindow, rel.tol = 1e-13, abs.tol = 0)$value
  }
  integral(dcdf) / integral(cdf)
}

test_that("uniform primary shape gradients are right for small shapes", {
  models <- compile_cpp_and_stan( # nolint: object_usage_linter.
    small_shape_model_code(), "pcd_small_shape_gradient"
  )
  cases <- expand.grid(
    shape = c(0.05, 0.1, 0.3), pwindow = c(1, 0.001),
    dist = c("weibull", "gengamma k = 1", "gengamma k = 2"),
    stringsAsFactors = FALSE
  )
  for (i in seq_len(nrow(cases))) {
    case <- cases[i, ]
    weibull <- case$dist == "weibull"
    k <- if (case$dist == "gengamma k = 2") 2 else 1
    data <- list(
      dist_id = if (weibull) 3 else 5, d = 1, pwindow = case$pwindow,
      n_other = if (weibull) 1 else 2,
      other = if (weibull) array(1, 1) else c(1, k)
    )
    expected <- stacy_uniform_lcdf_grad(case$shape, 1, k, 1, case$pwindow)
    for (path in names(models)) {
      label <- sprintf(
        "%s, shape = %g, pwindow = %g, %s", case$dist, case$shape,
        case$pwindow, path
      )
      res <- stan_gradient_at( # nolint: object_usage_linter.
        models[[path]], data, list(log_shape = log(case$shape))
      )
      expect_false(res$rejected, info = label)
      expect_equal(res$gradient, expected, tolerance = 1e-4, info = label)
    }
  }
})
