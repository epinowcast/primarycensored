test_that("pcd_stan_path returns correct path", {
  path <- pcd_stan_path()
  expect_true(file.exists(path))
  expect_true(grepl(file.path("stan", "functions$"), path))
  expect_true(dir.exists(path))
})

test_that("pcd_stan_functions returns unique function names", {
  functions <- pcd_stan_functions()
  expect_type(functions, "character")
  expect_gt(length(functions), 0)
  expect_length(functions, length(unique(functions)))

  # Check if specific Stan functions are included
  expected_functions <- c(
    "expgrowth_pdf", "expgrowth_lpdf", "expgrowth_cdf", "expgrowth_lcdf",
    "expgrowth_rng", "primarycensored_ode", "dist_lcdf",
    "primarycensored_lcdf", "primarycensored_lpmf"
  )
  for (func in expected_functions) {
    expect_true(
      func %in% functions,
      info = paste("Function", func, "not found in pcd_stan_functions output")
    )
  }
})

test_that("pcd_load_stan_functions loads specific functions", {
  specific_functions <- c(
    "expgrowth_pdf", "expgrowth_lpdf", "primarycensored_ode"
  )
  stan_code <- pcd_load_stan_functions(functions = specific_functions)
  expect_type(stan_code, "character")
  expect_gt(nchar(stan_code), 0)

  for (func in specific_functions) {
    expect_true(
      grepl(func, stan_code),
      info = paste("Function", func, "not found in loaded Stan code")
    )
  }

  # Check that other functions are not included
  expect_false(grepl("real expgrowth_cdf(", stan_code, fixed = TRUE))
  expect_false(grepl("real dist_lcdf(", stan_code, fixed = TRUE))
})

test_that("pcd_load_stan_functions loads all functions as string", {
  all_functions <- pcd_stan_functions()
  stan_code <- pcd_load_stan_functions(all_functions)
  expect_type(stan_code, "character")
  expect_gt(nchar(stan_code), 0)

  for (func in all_functions) {
    expect_true(
      grepl(func, stan_code),
      info = paste("Function", func, "not found in loaded Stan code")
    )
  }
})

test_that("pcd_load_stan_functions wraps functions in block when specified", {
  stan_code <- pcd_load_stan_functions(wrap_in_block = TRUE)
  expect_true(startsWith(stan_code, "functions {"))
  expect_true(endsWith(stan_code, "}"))
})

test_that("pcd_load_stan_functions writes to file when specified", {
  output_file <- tempfile(fileext = ".stan")
  suppressMessages(pcd_load_stan_functions(
    write_to_file = TRUE,
    output_file = output_file
  ))
  expect_true(file.exists(output_file))
  file_content <- readLines(output_file)
  expect_gt(length(file_content), 0)
  expect_true(
    grepl("Stan functions from primarycensored version", file_content[1],
      fixed = TRUE
    )
  )
  unlink(output_file)
})

test_that("pcd_load_stan_functions handles non-existent functions gracefully", {
  non_existent_function <- "non_existent_function"
  stan_code <- pcd_load_stan_functions(functions = non_existent_function)
  expect_length(stan_code, 1)
})

test_that("pcd_load_stan_functions loads functions from specific files", {
  expgrowth_functions <- c(
    "expgrowth_pdf", "expgrowth_lpdf", "expgrowth_cdf",
    "expgrowth_lcdf", "expgrowth_rng"
  )
  stan_code <- pcd_load_stan_functions(functions = expgrowth_functions)
  for (func in expgrowth_functions) {
    expect_true(
      grepl(func, stan_code),
      info = paste("Function", func, "not found in loaded Stan code")
    )
  }
  expect_false(grepl("primarycensored_ode", stan_code, fixed = TRUE))

  primarycensored_functions <- c(
    "primarycensored_ode", "dist_lcdf", "primarycensored_lcdf"
  )
  stan_code <- pcd_load_stan_functions(functions = primarycensored_functions)
  for (func in primarycensored_functions) {
    expect_true(
      grepl(func, stan_code),
      info = paste("Function", func, "not found in loaded Stan code")
    )
  }
  expect_false(grepl("expgrowth_pdf", stan_code, fixed = TRUE))
})

test_that("pcd_load_stan_functions with dependencies includes all deps", {
  result <- pcd_load_stan_functions(
    "primarycensored_pmf",
    dependencies = TRUE
  )

  # Should contain the requested function
  expect_true(
    grepl("primarycensored_pmf", result, fixed = TRUE),
    info = "Result should contain primarycensored_pmf"
  )

  # Should contain direct dependency
  expect_true(
    grepl("primarycensored_lpmf", result, fixed = TRUE),
    info = "Result should contain primarycensored_lpmf"
  )

  # Should contain transitive dependency
  expect_true(
    grepl("primarycensored_lcdf", result, fixed = TRUE),
    info = "Result should contain primarycensored_lcdf"
  )
})

test_that("pcd_load_stan_functions with dependencies works for ODE", {
  result <- pcd_load_stan_functions(
    "primarycensored_ode",
    dependencies = TRUE
  )

  # Should contain dependencies
  expect_true(grepl("dist_lcdf", result, fixed = TRUE))
  expect_true(grepl("primary_lpdf", result, fixed = TRUE))
  expect_true(grepl("expgrowth_lpdf", result, fixed = TRUE))
})

test_that("pcd_stan_function_deps finds functions passed as arguments", {
  # primarycensored_lcdf passes primarycensored_ode to ode_rk45()
  expect_true(
    "primarycensored_ode" %in% pcd_stan_function_deps("primarycensored_lcdf")
  )
})

test_that("pcd_load_stan_functions dependencies orders correctly", {
  result <- pcd_load_stan_functions(
    "primarycensored_pmf",
    dependencies = TRUE
  )

  # Dependencies should appear before the functions that use them
  pos_lpmf <- regexpr("real primarycensored_lpmf(", result, fixed = TRUE)[1]
  pos_pmf <- regexpr("real primarycensored_pmf(", result, fixed = TRUE)[1]

  expect_lt(pos_lpmf, pos_pmf)
})

test_that("pcd_load_stan_functions with deps handles no-dep function", {
  result <- pcd_load_stan_functions("expgrowth_pdf", dependencies = TRUE)
  expect_type(result, "character")
  expect_true(grepl("expgrowth_pdf", result, fixed = TRUE))
})

test_that("pcd_load_stan_functions with deps errors on missing function", {
  expect_error(
    pcd_load_stan_functions("non_existent_function", dependencies = TRUE),
    "not found"
  )
})

test_that("pcd_stan_function_deps returns dependencies in order", {
  deps <- pcd_stan_function_deps("primarycensored_pmf")

  expect_type(deps, "character")
  expect_gt(length(deps), 1)

  # The requested function should be last

  expect_identical(deps[length(deps)], "primarycensored_pmf")

  # Should include direct dependency
  expect_true("primarycensored_lpmf" %in% deps)
})

test_that("pcd_stan_function_deps handles function with no deps", {
  deps <- pcd_stan_function_deps("expgrowth_pdf")

  expect_type(deps, "character")
  expect_length(deps, 1)
  expect_identical(deps, "expgrowth_pdf")
})

test_that("pcd_stan_function_deps errors on missing function", {
  expect_error(
    pcd_stan_function_deps("non_existent_function"),
    "not found"
  )
})

test_that("pcd_stan_files returns correct files", {
  # Test with no functions specified
  all_files <- pcd_stan_files()
  expect_type(all_files, "character")
  expect_gt(length(all_files), 0)
  expect_true(all(grepl(".stan", all_files, fixed = TRUE)))

  # Test with specific functions
  expgrowth_functions <- c("expgrowth_pdf", "expgrowth_lpdf")
  expgrowth_files <- pcd_stan_files(functions = expgrowth_functions)
  expect_type(expgrowth_files, "character")
  expect_gt(length(expgrowth_files), 0)
  expect_true(all(grepl("expgrowth", expgrowth_files, fixed = TRUE)))

  # Test with functions from different files
  mixed_functions <- c("expgrowth_pdf", "primarycensored_ode")
  mixed_files <- pcd_stan_files(functions = mixed_functions)
  expect_type(mixed_files, "character")
  expect_gt(length(mixed_files), 1)
  expect_true(any(grepl("expgrowth", mixed_files, fixed = TRUE)))
  expect_true(any(grepl("primarycensored", mixed_files, fixed = TRUE)))

  # Test with non-existent function
  non_existent <- pcd_stan_files(functions = "non_existent_function")
  expect_type(non_existent, "character")
  expect_length(non_existent, 0)
})

overload_code <- c(
  "real f(real x) {",
  "  return x;",
  "}",
  "real g(real x) { return x; }",
  "real f(vector x,",
  "       real y) {",
  "  if (y > 0) { if (y > 1) {",
  "    return sum(x);",
  "  } }",
  "  return y;",
  "}"
)

test_that(".unmatched_braces counts every brace on a line", {
  expect_identical(.unmatched_braces("if (a) { if (b) {"), 2L)
  expect_identical(.unmatched_braces("} }"), -2L)
  expect_identical(.unmatched_braces("return x;"), 0L)
})

test_that(".stan_function_defs locates each definition", {
  defs <- .stan_function_defs(overload_code)
  expect_identical(defs$name, c("f", "g", "f"))
  expect_identical(defs$start, c(1L, 4L, 5L))
  expect_identical(defs$end, c(3L, 4L, 11L))
  expect_identical(
    defs$signature, c(
      "real f(real x)", "real g(real x)",
      "real f(vector x, real y)"
    )
  )
})

test_that(".select_stan_overloads keeps the first overload by default", {
  defs <- .stan_function_defs(overload_code)
  expect_identical(.select_stan_overloads(defs), c(TRUE, TRUE, FALSE))
})

test_that(".select_stan_overloads chooses by index or signature", {
  defs <- .stan_function_defs(overload_code)
  expect_identical(
    .select_stan_overloads(defs, list(f = 2)), c(FALSE, TRUE, TRUE)
  )
  expect_identical(
    .select_stan_overloads(defs, list(f = "vector x")), c(FALSE, TRUE, TRUE)
  )
  expect_identical(
    .select_stan_overloads(defs, list(f = 1:2)), c(TRUE, TRUE, TRUE)
  )
  # Functions with one definition are always kept
  expect_identical(
    .select_stan_overloads(defs, list(g = 1)), c(TRUE, TRUE, FALSE)
  )
})

test_that(".select_stan_overloads errors on choices that match nothing", {
  defs <- .stan_function_defs(overload_code)
  expect_error(
    .select_stan_overloads(defs, list(f = 3)),
    "No definition of f matches"
  )
  expect_error(
    .select_stan_overloads(defs, list(f = "matrix x")),
    "No definition of f matches"
  )
  expect_error(
    .select_stan_overloads(defs, list(h = 1)), "Function\\(s\\) not found: h"
  )
})

test_that("pcd_load_stan_functions keeps one primarycensored_lpmf overload", {
  count_defs <- function(code) {
    lengths(regmatches(code, gregexpr("real primarycensored_lpmf(", code,
      fixed = TRUE
    )))
  }
  for (functions in list(NULL, "primarycensored_lpmf")) {
    per_row <- pcd_load_stan_functions(functions)
    expect_identical(count_defs(per_row), 1L)
    expect_true(grepl("primarycensored_lpmf(data int d,", per_row,
      fixed = TRUE
    ))
    grouped <- pcd_load_stan_functions(
      functions,
      overloads = list(primarycensored_lpmf = "array[] int n")
    )
    expect_identical(count_defs(grouped), 1L)
    expect_true(grepl("primarycensored_lpmf(data array[] int n,", grouped,
      fixed = TRUE
    ))
    both <- pcd_load_stan_functions(
      functions,
      overloads = list(primarycensored_lpmf = 1:2)
    )
    expect_identical(count_defs(both), 2L)
  }
})

test_that("pcd_stan_functions lists overloaded functions once", {
  expect_identical(sum(pcd_stan_functions() == "primarycensored_lpmf"), 1L)
})

test_that("pcd_stan_compile_args gives the header for each backend", {
  header <- pcd_stan_header()
  cmdstan <- pcd_stan_compile_args(backend = "cmdstanr")
  expect_identical(cmdstan$stan_model_args, list(user_header = header))
  expect_identical(cmdstan$env, character(0))
  withr::local_envvar(PKG_CXXFLAGS = "-O2")
  rstan <- pcd_stan_compile_args(backend = "rstan")
  expect_identical(rstan$stan_model_args, list(allow_undefined = TRUE))
  expect_identical(
    rstan$env, c(PKG_CXXFLAGS = paste0("-O2 -include \"", header, "\""))
  )
  expect_error(pcd_stan_compile_args(backend = "stan"), "should be one of")
})

test_that("pcd_stan_compile_args follows how the code uses the C++ functions", {
  empty <- list(stan_model_args = list(), env = character(0))
  cmdstan <- pcd_stan_compile_args(backend = "cmdstanr")
  rstan <- pcd_stan_compile_args(backend = "rstan")
  none <- pcd_load_stan_functions("expgrowth_pdf")
  expect_identical(pcd_stan_compile_args(none, "cmdstanr"), empty)
  expect_identical(pcd_stan_compile_args(none, "rstan"), empty)
  funcs <- c("primarycensored_uniform_lcdf", "primarycensored_lcdf")
  # With the Stan bodies, the header's versions take over
  bodies <- pcd_load_stan_functions(funcs, dependencies = TRUE, cpp = FALSE)
  expect_identical(pcd_stan_compile_args(bodies, "cmdstanr"), cmdstan)
  expect_identical(pcd_stan_compile_args(bodies, "rstan"), rstan)
  declared <- pcd_load_stan_functions(funcs, dependencies = TRUE)
  expect_identical(pcd_stan_compile_args(declared, "cmdstanr"), cmdstan)
  expect_identical(pcd_stan_compile_args(declared, "rstan"), rstan)
  expect_identical(
    pcd_stan_compile_args(
      strsplit(declared, "\n", fixed = TRUE)[[1]], "rstan"
    ),
    rstan
  )
  vectorised <- pcd_load_stan_functions(
    "primarycensored_uniform_lcdf_vectorized"
  )
  expect_identical(pcd_stan_compile_args(vectorised, "rstan"), rstan)
})

test_that("cmdstanr compiles Stan bodies with the header", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if(is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)))
  functions <- pcd_load_stan_functions(
    "primarycensored_lpmf",
    dependencies = TRUE, wrap_in_block = TRUE,
    cpp = FALSE
  )
  code <- paste0(functions, "
parameters {
  real mu;
}
model {
  target += primarycensored_lpmf(2 | 1, {mu, 0.5}, 1, 3, 0, 10, 1, {0.0});
}")
  path <- cmdstanr::write_stan_file(code, basename = "pcd_compile_args")
  args <- pcd_stan_compile_args(code, "cmdstanr")
  model <- suppressMessages(suppressWarnings(do.call(
    cmdstanr::cmdstan_model,
    c(list(path, force_recompile = TRUE), args$stan_model_args)
  )))
  expect_true(file.exists(model$exe_file()))
})

test_that("rstan compiles Stan bodies with the header", {
  skip_on_cran()
  # rstan is not a dependency, so it is only used where it is installed
  skip_if_not(nzchar(system.file(package = "rstan")))
  stan_model <- getExportedValue("rstan", "stan_model")
  functions <- pcd_load_stan_functions(
    c("primarycensored_lpmf", "primarycensored_uniform_lcdf_vectorized"),
    dependencies = TRUE, wrap_in_block = TRUE, cpp = FALSE
  )
  code <- paste0(functions, "
parameters {
  real mu;
}
model {
  target += primarycensored_lpmf(2 | 1, {mu, 0.5}, 1, 3, 0, 10, 1, {0.0});
  target += primarycensored_lpmf(
    2 | 29, {exp(mu), 2.0}, 1, 3, 0, 10, 1, {0.0}
  );
  target += sum(
    primarycensored_uniform_lcdf_vectorized(1, 3, 1, {mu, 0.5}, 1)
  );
}")
  args <- pcd_stan_compile_args(code, "rstan")
  withr::local_envvar(args$env)
  model <- suppressMessages(suppressWarnings(do.call(
    stan_model, c(list(model_code = code), args$stan_model_args)
  )))
  expect_s4_class(model, "stanmodel")
})

test_that("pcd_stan_function_deps finds the log-logistic ODE system", {
  # The ODE function is only passed to the solver by name
  expect_true(
    "loglogistic_numeric_ode" %in%
      pcd_stan_function_deps("loglogistic_numeric_lcdf")
  )
})

test_that("functions loaded with their dependencies pass the Stan syntax
  check", {
  skip_if_not_installed("cmdstanr")
  skip_if(is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)))
  for (fn in c("primarycensored_lpmf", "loglogistic_numeric_lcdf")) {
    code <- pcd_load_stan_functions(
      functions = fn, wrap_in_block = TRUE, dependencies = TRUE, cpp = FALSE
    )
    path <- tempfile(fileext = ".stan")
    writeLines(
      c(code, "parameters { real x; } model { x ~ std_normal(); }"), path
    )
    expect_true(suppressMessages(stan_check_syntax(path)), info = fn)
  }
})

test_that("pcd_stan_functions finds functions that return arrays", {
  expect_true("tlogis_plan" %in% pcd_stan_functions())
})

test_that("the dependency graph has every function named in each body", {
  skip_on_cran()
  # Searches each body for each function name in turn, which is slow but
  # follows the definition of a dependency directly.
  stan_files <- list.files(
    pcd_stan_path(),
    pattern = "\\.stan$", full.names = TRUE, recursive = TRUE
  )
  all_names <- pcd_stan_functions()
  bodies <- list()
  for (content in lapply(stan_files, readLines)) {
    code <- split(
      .extract_stan_functions(content),
      .extract_stan_functions(content, names_only = TRUE)
    )
    for (name in names(code)) {
      bodies[[name]] <- c(bodies[[name]], code[[name]])
    }
  }
  expected <- lapply(bodies, function(body) {
    named <- vapply(all_names, function(name) {
      any(grepl(paste0("\\b", name, "\\b"), body))
    }, logical(1))
    all_names[named]
  })
  graph <- .pcd_build_dep_graph(pcd_stan_path())
  expect_setequal(names(graph), all_names)
  for (name in all_names) {
    expect_setequal(graph[[name]], setdiff(expected[[name]], name))
  }
})

test_that("the dependency graph matches whole names in every overload", {
  path <- withr::local_tempdir()
  writeLines(c(
    "real leaf(real x) {", "  return x;", "}",
    "real leaf_log(real x) {", "  return log(x);", "}",
    "vector rhs(real t, vector y) {", "  return y;", "}"
  ), file.path(path, "a.stan"))
  writeLines(c(
    "real top(real x) {", "  // leaf is only named here", "  return x;", "}",
    "real top(vector y) {",
    "  return leaf_log(ode_rk45(rhs, y, 0, {1.0})[1][1]) + top(1.0);", "}"
  ), file.path(path, "b.stan"))
  expect_identical(
    .pcd_build_dep_graph(path),
    list(
      leaf = character(0), leaf_log = character(0), rhs = character(0),
      top = c("leaf", "leaf_log", "rhs")
    )
  )
  code <- pcd_load_stan_functions(
    "top",
    stan_path = path, dependencies = TRUE, overloads = list(top = 2)
  )
  expect_match(code, "real leaf_log(real x)", fixed = TRUE)
  expect_no_match(code, "real top(real x)", fixed = TRUE)
})
