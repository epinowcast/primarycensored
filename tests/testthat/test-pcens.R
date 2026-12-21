test_that("new_pcens creates object with correct structure", {
  pdist <- pgamma
  dprimary <- dunif
  shape <- 2
  rate <- 1

  obj <- new_pcens(
    pdist,
    dprimary,
    list(),
    shape = shape,
    rate = rate
  )

  expect_s3_class(obj, "pcens_pgamma_dunif")
  expect_identical(body(obj$pdist), body(pgamma))
  expect_identical(formals(obj$pdist), formals(pgamma))
  expect_identical(body(obj$dprimary), body(dunif))
  expect_identical(formals(obj$dprimary), formals(dunif))
  expect_identical(obj$args, list(shape = shape, rate = rate))

  new_obj <- new_pcens(
    pgamma,
    dunif,
    list(),
    shape = shape,
    rate = rate
  )
  expect_identical(obj, new_obj)
})

test_that("new_pcens identifies functions exported by other packages", {
  skip_if_not_installed("flexsurv")
  obj <- new_pcens(
    flexsurv::pgengamma.orig,
    dunif,
    list(),
    shape = 1.5,
    scale = 2,
    k = 0.8
  )
  expect_s3_class(obj, "pcens_pgengamma.orig_dunif")

  obj <- new_pcens(
    flexsurv::pgengamma,
    dunif,
    list(),
    mu = 0,
    sigma = 1,
    Q = 1
  )
  expect_s3_class(obj, "pcens_pgengamma_dunif")

  obj <- new_pcens(function(q, ...) q, dunif, list())
  expect_s3_class(obj, "pcens_unknown_dunif")
})

test_that("a reused pcens object gives the values of a fresh one", {
  .pcens_last$key <- NULL
  first <- dprimarycensored(1:5, pgamma, shape = 2, rate = 0.5)
  # Same functions, new parameters: the kept object is reused
  reused <- dprimarycensored(1:5, pgamma, shape = 3, rate = 0.7)
  .pcens_last$key <- NULL
  fresh <- dprimarycensored(1:5, pgamma, shape = 3, rate = 0.7)
  expect_identical(reused, fresh)
  # Switching the delay distribution builds a new object
  lnorm <- dprimarycensored(1:5, plnorm, meanlog = 1, sdlog = 0.5)
  .pcens_last$key <- NULL
  expect_identical(
    lnorm, dprimarycensored(1:5, plnorm, meanlog = 1, sdlog = 0.5)
  )
  expect_false(identical(first, reused))
})

test_that("a distribution with the same name but a new body is rebuilt", {
  .pcens_last$key <- NULL
  pexp_named <- add_name_attribute(
    function(q, rate) stats::pexp(q, rate), "pmydelay"
  )
  pgamma_named <- add_name_attribute(
    function(q, rate) stats::pgamma(q, 2, rate), "pmydelay"
  )
  exp_cdf <- pprimarycensored(c(1, 3), pexp_named, rate = 0.5)
  gamma_cdf <- pprimarycensored(c(1, 3), pgamma_named, rate = 0.5)
  .pcens_last$key <- NULL
  expect_identical(
    gamma_cdf, pprimarycensored(c(1, 3), pgamma_named, rate = 0.5)
  )
  expect_false(isTRUE(all.equal(exp_cdf, gamma_cdf)))
})

test_that("a pdist given by name is resolved before reuse", {
  .pcens_last$key <- NULL
  # "mydelay" resolves to pmydelay on the search path
  assign(
    "pmydelay", function(q, rate) stats::pexp(q, rate),
    envir = globalenv()
  )
  withr::defer(rm("pmydelay", envir = globalenv()))
  exp_cdf <- pprimarycensored(c(1, 3), "mydelay", rate = 0.5)
  assign(
    "pmydelay", function(q, rate) stats::pgamma(q, 2, rate),
    envir = globalenv()
  )
  gamma_cdf <- pprimarycensored(c(1, 3), "mydelay", rate = 0.5)
  # The user function takes the numerical path, so match to its tolerance
  expect_equal(
    gamma_cdf,
    pprimarycensored(c(1, 3), stats::pgamma, shape = 2, rate = 0.5),
    tolerance = 1e-8
  )
  expect_false(isTRUE(all.equal(exp_cdf, gamma_cdf)))
})
