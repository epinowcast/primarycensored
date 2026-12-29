skip_on_cran()

# The inverse gamma log CDF is also the upper tail of gamma and Weibull delays.
# Each step of its loops is stored for the gradient, so the number of steps
# has to stay small for every shape a sampler can try.

inv_gamma_model <- function() {
  path <- file.path(tempdir(), "pcdinvgammasteps.stan")
  writeLines(c(
    pcd_load_stan_functions(wrap_in_block = TRUE, cpp = FALSE),
    "data { real t; }",
    "parameters { real shape; real scale; }",
    "model {",
    "  profile(\"lcdf\") {",
    "    target += primarycensored_inv_gamma_lcdf(1 | shape, scale * t);",
    "  }",
    "}"
  ), path)
  suppressMessages(cmdstanr::cmdstan_model(path))
}

# The log CDF at 1 of an inverse gamma with this shape and a scale of
# `shape * t`, its gradient by the logs of the shape and scale, and the number
# of values stored for the gradient. Without a result it was rejected. The
# shape is not passed as a log, which would move it off a whole number.
inv_gamma_at <- function(model, shape, t) {
  files <- tempfile(
    c("pars", "data", "out", "profile"),
    fileext = c(".json", ".json", ".csv", ".csv")
  )
  cmdstanr::write_stan_json(list(shape = shape, scale = shape), files[1])
  cmdstanr::write_stan_json(list(t = t), files[2])
  suppressWarnings(system2(
    model$exe_file(),
    c(
      "log_prob", paste0("constrained_params=", files[1]),
      "data", paste0("file=", files[2]),
      "output", paste0("file=", files[3]),
      paste0("profile_file=", files[4]), "sig_figs=18"
    ),
    stdout = TRUE, stderr = TRUE
  ))
  written <- grep("^#", readLines(files[3]), value = TRUE, invert = TRUE)
  if (length(written) < 2) {
    return(list(rejected = TRUE))
  }
  result <- as.numeric(strsplit(written[2], ",", fixed = TRUE)[[1]])
  list(
    rejected = FALSE, stored = utils::read.csv(files[4])$chain_stack,
    result = result * c(1, shape, shape)
  )
}

test_that("the inverse gamma log CDF stores few values at a large shape", {
  skip_if_no_log_prob()
  model <- inv_gamma_model()
  for (t in c(1.001, 1.5)) {
    stored <- inv_gamma_at(model, 1e5, t)$stored
    expect_lt(stored, 1e4, label = paste("values stored at t =", t))
    # Larger shapes could use up the memory if this one stores too many
    if (stored >= 1e4) {
      return(invisible())
    }
  }
  for (shape in c(1e6, 1e8, 1e12, 1e16, 1e18)) {
    stored <- inv_gamma_at(model, shape, 1.5)$stored
    expect_lt(stored, 1e4, label = paste("values stored at shape", shape))
  }
  for (shape in c(1e4, 1e6, 1e8, 1e10, 1e14)) {
    for (z in c(-1, 0.1, 1)) {
      stored <- inv_gamma_at(model, shape, 1 + z / sqrt(shape))$stored
      expect_lt(stored, 1e3, label = paste("values stored at", shape, z))
    }
  }
})

test_that("the inverse gamma log CDF and its gradient are exact at whole number
   and other shapes", {
  skip_if_no_log_prob()
  model <- inv_gamma_model()
  # Shape, t, and the value and gradient from 60-digit arithmetic
  exact <- rbind(
    c(51, 1.2, -2.495600484721885, 12.80788083800357, -14.00396072287852),
    c(300.5, 1.1, -3.106447225697287, 35.9879883205371, -37.73787700570232),
    c(1e4, 1.01, -1.841046884823722, 152.2640388894072, -153.0215461449868),
    c(12345.67, 1.01, -2.014345010647, 179.0679561869, -179.9593816840),
    c(1e5, 1.002, -1.33431693882097, 391.9401192376596, -392.3312749546465),
    c(1e6, 1.0005, -1.176197065786676, 1141.16574017679, -1141.450817601669),
    c(1000000.37, 1.0005, -1.176197171265, 1141.166018900, -1141.451096394)
  )
  for (i in seq_len(nrow(exact))) {
    result <- inv_gamma_at(model, exact[i, 1], exact[i, 2])$result
    expect_equal(
      result, exact[i, 3:5],
      tolerance = 1e-8, info = paste("shape", exact[i, 1])
    )
  }
})
