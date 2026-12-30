# The delay CDF is integrated, so it cannot be on the log scale

log_p_error <- "must not be TRUE"

test_that("new_pcens() errors for a delay CDF on the log scale", {
  for (dprimary in list(dunif, dexpgrowth)) {
    args <- if (identical(dprimary, dunif)) list() else list(r = 0.1)
    expect_error(
      new_pcens(pgamma, dprimary, args, shape = 3, rate = 1, log.p = TRUE),
      log_p_error
    )
  }
  # R matches `log` to `log.p`
  expect_error(
    new_pcens(pgamma, dunif, list(), shape = 3, rate = 1, log = TRUE),
    log_p_error
  )
})

test_that("log.p = FALSE does not change the CDF", {
  obj <- new_pcens(pgamma, dunif, list(), shape = 3, rate = 1)
  obj_log_p <- new_pcens(
    pgamma, dunif, list(),
    shape = 3, rate = 1, log.p = FALSE
  )
  q <- c(1, 3, 8)
  expect_equal(pcens_cdf(obj_log_p, q, 1), pcens_cdf(obj, q, 1),
    tolerance = 1e-6
  )
})

test_that("update() errors for a delay CDF on the log scale", {
  obj <- new_pcens(pgamma, dunif, list(), shape = 3, rate = 1)
  expect_error(update(obj, log.p = TRUE), log_p_error)
})

test_that("pprimarycensored() and dprimarycensored() error for a delay CDF on
  the log scale without checks", {
  # The first call builds the object that the later ones reuse
  pprimarycensored(1, pgamma, shape = 3, rate = 1, check = FALSE)
  expect_error(
    pprimarycensored(1, pgamma,
      shape = 3, rate = 1, log.p = TRUE, check = FALSE
    ),
    log_p_error
  )
  expect_error(
    dprimarycensored(1, pgamma,
      shape = 3, rate = 1, log.p = TRUE, check = FALSE
    ),
    log_p_error
  )
})

test_that("a number for log.p is treated as logical, as in R", {
  expect_error(
    new_pcens(pgamma, dunif, list(), shape = 3, rate = 1, log.p = 1),
    log_p_error
  )
  obj <- new_pcens(pgamma, dunif, list(), shape = 3, rate = 1, log.p = 0)
  expect_error(update(obj, log.p = 1), log_p_error)
})
