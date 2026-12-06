test_that(".extract_function_name returns 'unknown' for closures", {
  fn <- function(x) x + 1 # no .Call line in body
  expect_identical(
    .extract_function_name(fn), "unknown"
  )
})

test_that(".lookup_pprimary returns NULL when name attribute is unknown", {
  fn <- function(x) x
  expect_null(.lookup_pprimary(fn))
})

test_that(".lookup_pprimary returns NULL for unregistered named functions", {
  fn <- primarycensored::add_name_attribute(function(x) x, "ddoesnotexist")
  expect_null(.lookup_pprimary(fn))
})

test_that(".resolve_pdist errors for non-character non-function input", {
  expect_error(
    .resolve_pdist(123L),
    "function or a single character string"
  )
  expect_error(
    .resolve_pdist(c("a", "b")),
    "function or a single character string"
  )
})

test_that(".resolve_pdist errors when no matching function exists", {
  expect_error(
    .resolve_pdist("definitelynotadistribution"),
    "No distribution found"
  )
})

test_that(".resolve_pdist resolves base R p<name> via stats namespace", {
  fn <- .resolve_pdist("norm")
  expect_type(fn, "closure")
  # Identical to stats::pnorm (we should not pick up an unrelated user
  # object that happens to share the name).
  expect_identical(body(fn), body(stats::pnorm))
})

test_that(".resolve_pdist falls back to base lookup for distributions ", {
  # `geom` is not in `pcd_distributions` but `pgeom` exists in `stats`,
  # so this path exercises the registry-miss fallback.
  fn <- .resolve_pdist("geom")
  expect_type(fn, "closure")
  expect_identical(attr(fn, "name"), "pgeom")
})

test_that(".resolve_pdist errors when registry entry has no base R impl", {
  # `gengamma` is registered (so it bypasses the registry-miss path) but
  # has `pdist = NA`, indicating no base R implementation.
  expect_error(
    .resolve_pdist("gengamma"),
    "no base R implementation"
  )
})

test_that(".resolve_primary_args errors when both new and old are supplied", {
  expect_error(
    .resolve_primary_args(
      list(), list(), "fn"
    ),
    "Supply only one"
  )
})

test_that(".resolve_primary_args returns the dprimary_args value", {
  withr::local_options(lifecycle_verbosity = "warning")
  out <- suppressWarnings(
    .resolve_primary_args(
      NULL, list(r = 0.2), "fn",
      user_env = globalenv()
    )
  )
  expect_identical(out, list(r = 0.2))
  expect_warning(
    .resolve_primary_args(
      NULL, list(r = 0.2), "fn",
      user_env = globalenv()
    ),
    "deprecated"
  )
})

test_that("dprimary_args is soft deprecated on the exported functions", {
  # Direct use warns and names the version the deprecation starts at.
  withr::local_options(lifecycle_verbosity = "warning")
  expect_warning(
    new_pcens(
      pdist = plnorm, dprimary = dunif, dprimary_args = list(),
      meanlog = 0, sdlog = 1
    ),
    "primarycensored 1.6.0"
  )
  # A call from another package's namespace stays quiet at the default
  # verbosity, so downstream packages do not warn on every evaluation.
  withr::local_options(lifecycle_verbosity = "default")
  from_pkg <- function() {
    new_pcens(
      pdist = plnorm, dprimary = dunif, dprimary_args = list(),
      meanlog = 0, sdlog = 1
    )
  }
  environment(from_pkg) <- asNamespace("stats")
  expect_no_warning(from_pkg())
})

test_that(".resolve_pprimary errors on non-scalar character", {
  expect_error(
    .resolve_pprimary(
      stats::dunif, c("unif", "expgrowth")
    ),
    "function or a single character string"
  )
})

test_that(".resolve_pprimary errors on non-function non-string input", {
  expect_error(
    .resolve_pprimary(stats::dunif, 42L),
    "function or a single character string"
  )
})

test_that(".resolve_pprimary resolves a registry name to a function", {
  fn <- .resolve_pprimary(
    primarycensored::dexpgrowth, "expgrowth"
  )
  expect_type(fn, "closure")
  expect_identical(attr(fn, "name"), "pexpgrowth")
})

test_that(".sort_eps_names orders by trailing index, not lexicographically", {
  nm <- c("eps_10", "eps_2", "eps_1")
  expect_identical(
    .sort_eps_names(nm),
    c("eps_1", "eps_2", "eps_10")
  )
  # Single-element / empty input is a no-op
  expect_identical(
    .sort_eps_names("eps_1"), "eps_1"
  )
  expect_identical(
    .sort_eps_names(character(0)), character(0)
  )
})

test_that(".dist_name prefers the name attribute", {
  expect_identical(.dist_name(stats::pgamma), "pgamma")
  expect_identical(
    .dist_name(add_name_attribute(stats::pgamma, "pmygamma")), "pmygamma"
  )
  expect_identical(.dist_name(stats::pgamma), "pgamma")
})

test_that(".registry_name matches .extract_function_name", {
  delays <- pcd_distributions$pdist
  names <- c(
    delays, sub("^p", "d", delays),
    pcd_primary_distributions$dprimary, pcd_primary_distributions$pprimary
  )
  found <- 0L
  for (nm in unique(names[!is.na(names)])) {
    fn <- get0(nm, envir = asNamespace("stats"), inherits = FALSE)
    if (is.null(fn)) next
    name <- .registry_name(fn)
    if (!is.null(name)) {
      found <- found + 1L
      expect_identical(name, .extract_function_name(fn))
    }
  }
  expect_gt(found, 10L)
  expect_identical(.registry_name(stats::pgamma), "pgamma")
  expect_identical(.registry_name(stats::dunif), "dunif")
})

test_that(".registry_name returns NULL outside the registries", {
  expect_null(.registry_name(function(q, ...) stats::pgamma(q, ...)))
  expect_null(.registry_name(stats::ptukey))
  expect_null(.registry_name(dexpgrowth))
  expect_null(.registry_name(sum))
})

test_that(".lookup_pprimary finds registry primary CDFs", {
  expect_identical(.lookup_pprimary(stats::dunif), punif)
  expect_identical(.lookup_pprimary(dexpgrowth), pexpgrowth)
  expect_null(.lookup_pprimary(function(x) x))
})

test_that("a primary named by a registry alias gets the registry CDF", {
  dprim <- add_name_attribute(
    function(x, min, max) dunif(x, min, max), "uniform"
  )
  obj <- new_pcens(pgamma, dprim, shape = 3, scale = 2)
  expect_identical(obj$pprimary, punif)
  x <- 0:10
  expect_identical(
    dprimarycensored(x, pgamma, dprimary = dprim, shape = 3, scale = 2),
    pcens_pmf(obj, x, 1)
  )
  expect_identical(
    pprimarycensored(x, pgamma, dprimary = dprim, shape = 3, scale = 2),
    pcens_cdf(obj, x, 1)
  )
  expect_identical(
    qprimarycensored(0.5, pgamma, dprimary = dprim, shape = 3, scale = 2),
    pcens_quantile(obj, 0.5, 1)
  )
  # An alias also matches an explicit primary CDF
  expect_identical(
    dprimarycensored(
      x, pgamma,
      dprimary = dprim, pprimary = punif, shape = 3, scale = 2
    ),
    pcens_pmf(obj, x, 1)
  )
  expect_error(
    dprimarycensored(
      x, pgamma,
      dprimary = dprim, pprimary = pexpgrowth, shape = 3, scale = 2
    ),
    "refer to different distributions"
  )
})

test_that("registry aliases get the analytical pcens class", {
  dprim <- add_name_attribute(
    function(x, min, max) dunif(x, min, max), "uniform"
  )
  obj <- new_pcens(pgamma, dprim, shape = 3, scale = 2)
  ref <- new_pcens(pgamma, dunif, shape = 3, scale = 2)
  expect_s3_class(
    obj, c("pcens_pgamma_dunif", "pcens_pgamma", "pcens"),
    exact = TRUE
  )
  x <- c(0.5, 1:10)
  expect_identical(pcens_cdf(obj, x, 1), pcens_cdf(ref, x, 1))
  expect_identical(pcens_pmf(obj, 0:10, 1), pcens_pmf(ref, 0:10, 1))
  expect_identical(
    dprimarycensored(0:10, pgamma, dprimary = dprim, shape = 3, scale = 2),
    dprimarycensored(0:10, pgamma, dprimary = dunif, shape = 3, scale = 2)
  )

  ref <- new_pcens(plnorm, dunif, meanlog = 1, sdlog = 0.5)
  for (name in c("lognormal", "lnorm")) {
    obj <- new_pcens(
      add_name_attribute(plnorm, name), dprim,
      meanlog = 1, sdlog = 0.5
    )
    expect_s3_class(
      obj, c("pcens_plnorm_dunif", "pcens_plnorm", "pcens"),
      exact = TRUE
    )
    expect_identical(pcens_cdf(obj, x, 1), pcens_cdf(ref, x, 1))
  }
})

test_that("unregistered names keep their literal pcens class", {
  obj <- new_pcens(
    add_name_attribute(pnorm, "pmynorm"),
    add_name_attribute(dunif, "dmyunif"),
    mean = 1, sd = 1
  )
  expect_s3_class(
    obj, c("pcens_pmynorm_dmyunif", "pcens_pmynorm", "pcens"),
    exact = TRUE
  )
})

test_that(".same_primary matches names, aliases and function names", {
  expect_true(.same_primary("uniform", "punif"))
  expect_true(.same_primary("dexpgrowth", "expgrowth"))
  expect_false(.same_primary("uniform", "pexpgrowth"))
  expect_false(.same_primary("dfoo", "pbar"))
})

test_that(".log_diff_exp() keeps missing inputs missing", {
  expect_equal(.log_diff_exp(log(3), log(1)), log(2))
  expect_identical(.log_diff_exp(0, 1), -Inf)
  expect_identical(.log_diff_exp(-Inf, -Inf), -Inf)
  out <- .log_diff_exp(c(log(3), NA, 1, NaN), c(log(1), 0, NA, 0))
  expect_equal(out[1], log(2))
  expect_true(all(is.na(out[2:4])))
  expect_true(is.na(.log_diff_exp(NA_real_, 0)))
})
