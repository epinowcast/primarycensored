test_that("Generic fixed quadrature supports both rules", {
  obj <- new_pcens(
    pdist = pexp,
    dprimary = dexpgrowth,
    primary_args = list(r = 0.5),
    rate = 0.3
  )

  x <- 0:20

  # Independent reference for a one-subinterval midpoint rule
  expected <- pexp(x + 0.5, rate = 0.3) -
    pexp(x - 0.5, rate = 0.3)

  midpoint <- pcens_pmf(
    obj, x, 1,
    method = "midpoint",
    n_subintervals = 1L,
    use_survival = FALSE
  )

  expect_equal(midpoint, expected, tolerance = 1e-12)

  numerical <- pcens_pmf(
    obj, x, 1,
    method = "numeric",
    use_survival = FALSE
  )

  simpson <- pcens_pmf(
    obj, x, 1,
    method = "simpson",
    n_subintervals = 32L,
    use_survival = FALSE
  )

  expect_lt(max(abs(simpson - numerical)), 1e-6)

  expect_error(
    pcens_pmf(obj, x, 1, method = "simpson",
              n_subintervals = 3L),
    "even number"
  )
})

test_that("Fixed quadrature supports another IP-PC pair", {
  obj <- new_pcens(
    pdist = pnorm,
    dprimary = dunif,
    primary_args = list(),
    mean = 3,
    sd = 1
  )

  numerical <- pcens_pmf(
    obj, -3:10, 1,
    method = "numeric",
    use_survival = FALSE
  )

  simpson <- pcens_pmf(
    obj, -3:10, 1,
    method = "simpson",
    n_subintervals = 32L,
    use_survival = FALSE
  )

  expect_lt(max(abs(simpson - numerical)), 1e-6)
})