test_that("check_pdist works correctly for valid CDF", {
  expect_silent(check_pdist(pnorm, D = 10))
  expect_silent(check_pdist(punif, D = 1))
})

test_that("check_pdist throws error for invalid CDF", {
  invalid_cdf <- function(x, ...) x^2 - 1 # Not bounded between 0 and 1
  expect_error(
    check_pdist(invalid_cdf, D = 10),
    "pdist is not a valid cumulative distribution function"
  )
})

test_that("check_pdist handles infinite D correctly", {
  expect_silent(check_pdist(pnorm, D = Inf))
})

test_that("check_pdist leaves the random number stream unchanged", {
  set.seed(1)
  seed <- .Random.seed
  check_pdist(plnorm, D = 10, meanlog = 0.8, sdlog = 0.5)
  expect_identical(.Random.seed, seed)
  dpcens(0:5, plnorm, 1, 1, 0, 6, dunif, meanlog = 0.8, sdlog = 0.5)
  expect_identical(.Random.seed, seed)
})

test_that("check_pdist rejects a density for finite and infinite D", {
  for (D in c(10, Inf)) {
    expect_error(
      check_pdist(dlnorm, D = D),
      "pdist is not a valid cumulative distribution function",
      info = D
    )
  }
})
