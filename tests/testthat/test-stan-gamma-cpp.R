skip_on_cran()

# The C++ gamma_lcdf_logx() and gamma_lcdf_lccdf_logx() must return the same
# values as their Stan bodies and the same gradients as Stan's autodiff
# through those bodies. See helper-stan-cpp.R for the shared helpers.

# nolint start: object_usage_linter.
# Element i of `theta` moves log x and element N + i the log shape, so the
# gradient has one element for each point and argument. `out` has log P from
# each function and then log Q, and `which` picks the one in the target. Log
# x or the shape is data with `x_data` or `a_data`.
gamma_models <- function() {
  out_code <- paste(
    "  for (i in 1:N) {",
    "    real lx = log_x[i] + theta[i];",
    "    real s = a[i] * exp(theta[N + i]);",
    "    vector[2] pq;",
    "    if (x_data) {",
    "      out[i] = gamma_lcdf_logx(log_x[i], s);",
    "      pq = gamma_lcdf_lccdf_logx(log_x[i], s);",
    "    } else if (a_data) {",
    "      out[i] = gamma_lcdf_logx(lx, a[i]);",
    "      pq = gamma_lcdf_lccdf_logx(lx, a[i]);",
    "    } else {",
    "      out[i] = gamma_lcdf_logx(lx, s);",
    "      pq = gamma_lcdf_lccdf_logx(lx, s);",
    "    }",
    "    out[N + i] = pq[1];",
    "    out[2 * N + i] = pq[2];",
    "  }",
    sep = "\n"
  )
  compile_cpp_and_stan(
    paste0(
      "data {\n  int N;\n  vector[N] log_x;\n  vector[N] a;\n",
      "  int x_data;\n  int a_data;\n  int which;\n}\n",
      "parameters {\n  vector[2 * N] theta;\n}\n",
      "model {\n  vector[3 * N] out;\n", out_code, "\n",
      "  target += sum(out[(which * N + 1):((which + 1) * N)]);\n}\n",
      "generated quantities {\n  vector[3 * N] out;\n", out_code, "\n}\n"
    ),
    "pcdcppgamma"
  )
}

# x is `ratio` times the shape, on both sides of each switch between the
# series, gamma_lcdf() and the continued fraction
gamma_grid <- function(shapes, ratios) {
  pts <- expand.grid(ratio = ratios, a = shapes)
  list(
    N = nrow(pts), log_x = array(log(pts$a * pts$ratio)),
    a = array(pts$a), x_data = 0L, a_data = 0L, which = 0L
  )
}
gamma_ratios <- c(1e-6, 0.01, 0.3, 0.49, 0.51, 0.9, 1.1, 1.5, 2)
# Whether log x and the shape are data
gamma_args <- list(c(0L, 0L), c(1L, 0L), c(0L, 1L))

test_that("C++ and Stan gamma log CDFs have the same values", {
  models <- gamma_models()
  data <- gamma_grid(c(0.01, 0.1, 0.5, 1, 2, 4, 10, 64, 300), gamma_ratios)
  init <- list(theta = numeric(2 * data$N))
  for (args in gamma_args) {
    data$x_data <- args[1]
    data$a_data <- args[2]
    stan <- stan_gq(models$stan, data, init, "out")
    cpp <- stan_gq(models$cpp, data, init, "out")
    expect_true(all(is.finite(stan)))
    expect_equal(cpp, stan, tolerance = 1e-13)
  }
})

test_that("C++ gamma log CDF gradients match Stan's autodiff", {
  skip_if_no_log_prob()
  models <- gamma_models()
  data <- gamma_grid(c(0.1, 0.5, 1, 2, 4, 10, 64), gamma_ratios)
  upars <- list(theta = numeric(2 * data$N))
  for (args in gamma_args) {
    data$x_data <- args[1]
    data$a_data <- args[2]
    for (which in 0:2) {
      data$which <- which
      info <- toString(c(args, which))
      stan <- stan_log_prob(models$stan, data, upars)
      cpp <- stan_log_prob(models$cpp, data, upars)
      expect_equal(cpp$lp, stan$lp, tolerance = 1e-12, info = info)
      expect_true(all(is.finite(cpp$grad)), info = info)
      # Each element on its own, relative to 1 where the gradient is small
      gap <- abs(cpp$grad - stan$grad) / pmax(abs(stan$grad), 1)
      expect_lt(max(gap), 1e-8, label = paste("largest gap for", info))
    }
  }
})

test_that("Stan gamma log CDF gradients are right on each side of the switch
  to gamma_lcdf()", {
  skip_if_no_log_prob()
  models <- gamma_models()
  # The C++ gradient, checked against exact values below, does not switch
  pts <- rbind(
    expand.grid(a = c(49.9, 50.1), x = c(25.4, 25.6, 50, 99.9, 100.1)),
    expand.grid(a = c(0.2, 3), x = c(0.59, 0.61, 1.99, 2.01, 99.9, 100.1))
  )
  data <- gamma_grid(1, rep(1, nrow(pts)))
  data$a <- pts$a
  data$log_x <- log(pts$x)
  upars <- list(theta = numeric(2 * data$N))
  stan <- stan_log_prob(models$stan, data, upars)
  cpp <- stan_log_prob(models$cpp, data, upars)
  expect_equal(stan$lp, cpp$lp, tolerance = 1e-12)
  expect_lt(max(abs(stan$grad - cpp$grad)), 1e-10)
})

# log P(a, x), or log Q(a, x) with `upper`, and its derivatives in log x and a.
# From the lower series up to a shape of 500 and from integrals of the density
# above it, in Python's mpmath with 70 or more digits.
gamma_exact <- matrix(
  c(
    4, 2, 0, -1.945774381762, 2.525915660403, -0.9117123911679,
    4, 2, 1, -0.1541733095017, -0.4210526315789, 0.1519761358473,
    4, 12, 0, -0.002294421380568, 0.02128317448526, -0.003043746131837,
    4, 12, 1, -6.078421580356, -9.265415549598, 1.325064207808,
    64, 32, 0, -14.69632294071, 32.92078827219, -0.7149217420371,
    64, 60, 0, -1.140789027114, 8.754121430009, -0.1416128365452,
    64, 128, 0, -1.430582454401e-10, 9.42990788838e-9, -1.023922129703e-10,
    64, 128, 1, -22.6677692579, -65.91656327602, 0.7157379335114,
    100, 90, 0, -1.84376255744, 14.73940059726, -0.1555540574644,
    100, 200, 0, -1.843893649712e-15, 1.87974756549e-13, -1.305081878198e-15,
    100, 200, 1, -33.92689694513, -101.9444676641, 0.7077858738776,
    300, 210, 0, -19.59381320437, 92.20413237051, -0.3656122447477,
    300, 300, 0, -0.6779083064863, 13.60698457955, -0.04538182176812,
    300, 330, 0, -0.04592899628031, 1.771201029163, -0.005630242603367,
    300, 330, 1, -3.103535239121, -37.68507422337, 0.1197922239825,
    300, 450, 0, -2.178339168586e-14, 3.33085315815e-12, -9.008608305793e-15,
    500, 550, 0, -0.01472225058085, 0.8676308021988, -0.00165443219727,
    1e4, 9700, 0, -6.697352074749, 327.504091168, -0.03325227106686,
    1e4, 9700, 1, -0.001234937806363, -0.4046970203147, 4.10898531724e-5,
    1e4, 9999, 0, -0.698480807503, 80.21047550559, -0.008021582321823,
    1e4, 9999, 1, -0.6878418503359, -79.36164304484, 0.007936693416497,
    1e4, 10002, 0, -0.6747037943928, 78.31405904897, -0.007830753380395,
    1e4, 10002, 1, -0.711937126973, -81.2849167154, 0.008127814393406,
    1e4, 10300, 0, -0.001471577135087, 0.4846721054259, -4.77552189462e-5,
    1e4, 10300, 1, -6.522156270642, -329.113279317, 0.03242785490631,
    1e6, 997000, 0, -6.616501467307, 3282.293947045, -0.003287227804927,
    1e6, 997000, 1, -0.001339000228133, -4.397936105519, 4.404546967334e-6,
    1e6, 999999, 0, -0.6936792453198, 798.3087343374, -0.0007983092665436,
    1e6, 999999, 1, -0.6926153987424, -797.4599079133, 0.0007974604395535,
    1e6, 1000002, 0, -0.6912871835765, 796.4002180809, -0.000796399554415,
    1e6, 1000002, 1, -0.6950106435799, -799.3711100058, 0.0007993704438642,
    1e6, 1003000, 0, -0.001362668657581, 4.477922134544, -4.471219400158e-6,
    1e6, 1003000, 1, -6.598991510667, -3283.903126769, 0.003278987648173,
    1e8, 99970000, 0, -6.608601917207, 32830.18194768, -0.0003283510751483,
    1e8, 99970000, 1, -0.001349626785808, -44.33840635979, 4.434505852511e-7,
    1e8, 99999999, 0, -0.693200374279, 7979.269997243, -7.979270050438e-5,
    1e8, 99999999, 1, -0.6930939896704, -7978.421170879, 7.978421224068e-5,
    1e8, 100000002, 0, -0.6929610248266, 7977.360272219, -7.977360205741e-5,
    1e8, 100000002, 1, -0.6933333709537, -7980.331164487, 7.980331097984e-5,
    1e8, 100030000, 0, -0.001351993633251, 44.41839249833, -4.441173114572e-7,
    1e8, 100030000, 1, -6.606850931161, -32831.79112732, 0.000328268673981,
    # Far below a large shape
    1500, 4.1842021393033872e-7, 0, -31504.5756047, 1499.999999582, -22.0003332963,
    1500, 6.3725313829373835e-15, 0, -58504.57560428, 1500.0, -40.0003332963,
    1500, 1111.2273310225768, 0, -64.45991361334, 391.5834689129, -0.3022024553913,
    # Each side of the switches to gamma_lcdf() and to the large shape series
    49.99, 40, 0, -2.651667401992, 12.57896850908, -0.2816566914483,
    49.99, 40, 1, -0.07314452114797, -0.9545677799001, 0.02137380361956,
    50.01, 40, 0, -2.657303820283, 12.59626658714, -0.2819851338516,
    50.01, 40, 1, -0.07271808992334, -0.9501026354413, 0.021269383033,
    49.99, 60, 1, -2.474631316988, -13.79340973587, 0.2523473846111,
    49.99, 60, 0, -0.08795075491363, 1.268088134941, -0.02319939235016,
    50.01, 60, 1, -2.469587878875, -13.77691799213, 0.2519964661485,
    50.01, 60, 0, -0.08841569938115, 1.273567990915, -0.02329509642823,
    40, 99.99, 1, -26.53958451221, -61.59812865361, 0.9445770719452,
    40, 99.99, 0, -2.978549996425e-12, 1.834731058813e-10, -2.813470034269e-12,
    40, 100.01, 1, -26.55190611927, -61.61794223435, 0.94477214518,
    40, 100.01, 0, -2.94207465266e-12, 1.81284585997e-10, -2.779590180877e-12,
    20, 10.49, 0, -5.161349901224, 10.38034549835, -0.710175088758,
    20, 10.49, 1, -0.005750456414783, -0.05986368114025, 0.004095595380126,
    20, 10.51, 0, -5.14159420603, 10.36312380135, -0.7083943993695,
    20, 10.51, 1, -0.005865527410582, -0.0609638043636, 0.004167316573968,
    1000, 900, 0, -7.505769994234, 107.7819397188, -0.1135785288638,
    1000, 900, 1, -0.0005500535174143, -0.05930214323712, 6.249145455086e-5,
    1001, 900, 0, -7.619814708313, 108.7220154638, -0.1145108922097,
    1001, 900, 1, -0.0004907531324798, -0.05336876403132, 5.621037063456e-5,
    1001, 1000.5, 0, -0.6973606933967, 25.34525119861, -0.02533047427996,
    1001, 1000.5, 1, -0.688951346948, -25.13300786508, 0.02511835468963,
    1001, 1001.5, 1, -0.7143819750777, -25.78035448729, 0.02575245731344,
    1001, 1001.5, 0, -0.672353942428, 24.71930989284, -0.02469256088573,
    1001, 1100, 1, -6.746290922435, -108.4876866583, 0.1033661683876,
    1001, 1100, 0, -0.001175921693121, 0.1276480615311, -0.0001216220147097,
    1500, 1229, 0, -30.77695156276, 275.3798400399, -0.2025072111312,
    1500, 1227, 0, -31.22705194233, 277.3428532081, -0.2041113720632,
    1500, 1831, 1, -34.9848754868, -336.3754570844, 0.2026578646028,
    1500, 1833, 1, -35.35317558439, -338.350659988, 0.203732931239,
    1e6, 1000500, 1, -1.176197065787, -1141.450817602, 0.001141165740177,
    1e6, 1000500, 0, -0.3688191359332, 509.116794731, -0.0005089896427744,
    1e10, 9999900000, 0, -1.841021645035, 152513.0192373, -1.5251378181e-5,
    1e10, 9999900000, 1, -0.1727537790187, -28759.90122632, 2.876004502727e-6,
    1e10, 9999999999, 0, -0.6931524998045, 79788.88049107, -7.978888049639e-6,
    1e10, 9999999999, 1, -0.6931418613437, -79788.03166471, 7.978803167003e-6,
    1e10, 10000000002, 1, -0.6931657980397, -79789.94153745, 7.978994153081e-6,
    1e10, 10000000002, 0, -0.6931285634268, 79786.97064518, -7.978697063853e-6,
    1e10, 10000300000, 1, -6.60763867424, -328310.6700817, 3.283057455256e-5,
    1e10, 10000300000, 0, -0.00135092830957, 443.8238981832, -4.438172409652e-8,
    1e14, 100000001e6, 1, -0.7761546211967, -8626174.961153, 8.626174918022e-8,
    1e14, 100000001e6, 0, -0.6165049858491, 7353317.306868, -7.353317270101e-8
  ),
  ncol = 6, byrow = TRUE,
  dimnames = list(NULL, c("a", "x", "upper", "log", "by_log_x", "by_a"))
)

test_that("gamma log CDFs and gradients are exact, also for large shapes and
  each side of every switch", {
  skip_if_no_log_prob()
  models <- gamma_models()
  for (i in seq_len(nrow(gamma_exact))) {
    exact <- gamma_exact[i, ]
    data <- gamma_grid(exact[["a"]], exact[["x"]] / exact[["a"]])
    data$log_x <- array(log(exact[["x"]]))
    # Element 2 of theta is the log of the shape
    grad <- c(exact[["by_log_x"]], exact[["by_a"]] * exact[["a"]])
    tolerance <- if (exact[["a"]] > 1e5) 1e-6 else 1e-8
    for (model in names(models)) {
      for (which in if (exact[["upper"]] == 1) 2 else 0:1) {
        data$which <- which
        out <- stan_log_prob(models[[model]], data, list(theta = c(0, 0)))
        info <- toString(c(model, exact[c("a", "x")], which))
        # Rounding is all that is left of a log CDF this close to 0
        gap <- abs(out$lp - exact[["log"]])
        expect_lt(gap, 1e-15 + tolerance * abs(exact[["log"]]), label = info)
        # Stan's gamma_lcdf() has an absolute error of about 1e-11 by the shape
        floor <- if (model == "stan") 1e-9 else 0
        gap <- abs(out$grad - grad) - tolerance * abs(grad)
        expect_lte(max(gap), floor, label = info)
      }
    }
  }
})

test_that("C++ gamma log CDFs are flat far in the upper tail", {
  skip_if_no_log_prob()
  models <- gamma_models()
  # Stan's shape gradient of gamma_lcdf() is NaN at the first and does not
  # converge at the second
  for (pt in list(c(20, 2000), c(40, 40000))) {
    data <- gamma_grid(pt[1], pt[2] / pt[1])
    for (which in 0:1) {
      data$which <- which
      out <- stan_log_prob(models$cpp, data, list(theta = c(0, 0)))
      expect_true(all(abs(c(out$lp, out$grad)) < 1e-300), info = toString(pt))
    }
  }
})

test_that("C++ gamma log CDFs are flat where x overflows", {
  skip_if_no_log_prob()
  models <- gamma_models()
  data <- gamma_grid(2, 1)
  data$log_x <- array(800)
  for (which in 0:1) {
    data$which <- which
    out <- stan_log_prob(models$cpp, data, list(theta = c(0, 0)))
    expect_true(all(c(out$lp, out$grad) == 0))
  }
})

test_that("C++ gamma log CDFs reject an invalid shape as Stan does", {
  skip_if_no_log_prob()
  data <- gamma_grid(1, 1)
  for (model in gamma_models()) {
    err <- tryCatch(
      stan_log_prob(model, data, list(theta = c(0, 800))),
      error = conditionMessage
    )
    expect_type(err, "character")
    expect_match(err, "shape must be positive finite", fixed = TRUE)
  }
})
# nolint end
