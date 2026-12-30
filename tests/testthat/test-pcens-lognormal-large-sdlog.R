# The mean of a lognormal overflows above an sdlog of about 38

test_that("the lognormal uniform primary CDF matches numerical integration at a
  large sdlog", {
  q <- c(1, 2, 30)
  for (sdlog in c(5, 37, 38.03, 47, 89, 200, 1e4)) {
    for (meanlog in c(-2, 1.7)) {
      obj <- new_pcens(
        plnorm, dunif, list(),
        meanlog = meanlog, sdlog = sdlog
      )
      # x = lower + v^4 removes the singularity of log(x) at 0
      expected <- vapply(q, function(d) {
        stats::integrate(function(v) {
          plnorm(d - 1 + v^4, meanlog, sdlog) * 4 * v^3
        }, 0, 1, rel.tol = 1e-10)$value
      }, numeric(1))
      expect_equal(
        pcens_cdf(obj, q, 1), expected,
        tolerance = 1e-7, info = paste("meanlog", meanlog, "sdlog", sdlog)
      )
    }
  }
})

test_that("the lognormal PMF is finite and matches samples at a large sdlog", {
  pmf <- dprimarycensored(0:9, plnorm, D = 10, meanlog = 1.7, sdlog = 47)
  expect_false(anyNA(pmf))
  expect_equal(sum(pmf), 1, tolerance = 1e-10)
  set.seed(42)
  n <- 2e5
  delay <- rlnorm(n, 1.7, 47) + runif(n)
  delay <- floor(delay[delay < 10])
  observed <- tabulate(delay + 1, 10) / length(delay)
  expect_lt(max(abs(observed - pmf)), 5e-3)
})
