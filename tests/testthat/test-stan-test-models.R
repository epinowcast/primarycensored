# The helpers that build and run the models of the other tests, see
# helper-stan-cpp.R

test_that("test models are only compiled again when their code changes", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if(is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)))
  # A header with a file it includes, as primarycensored.hpp has
  header_dir <- withr::local_tempdir()
  dir.create(file.path(header_dir, "parts"))
  header <- file.path(header_dir, "top.hpp")
  part <- file.path(header_dir, "parts", "add.hpp")
  write_part <- function(value) {
    writeLines(sprintf(
      paste(
        "#include <ostream>\nnamespace stan { namespace math {",
        "inline double shift_up(const double& x, std::ostream* msgs) {",
        "return x + %d; } } }"
      ),
      value
    ), part)
  }
  writeLines("#include \"parts/add.hpp\"", header)
  model_code <- function(value) {
    paste0(
      "functions {\n  real shift_up(real x);\n}\n",
      "generated quantities {\n  vector[1] out = [shift_up(", value, ")]';\n}\n"
    )
  }
  build <- function(value) {
    suppressMessages(compile_test_model(model_code(value), header))
  }
  out <- function(model) stan_gq(model, list(N = 0L), list(theta = 0), "out")

  write_part(1L)
  first <- build("1.0")
  built <- file.mtime(first$exe_file())
  expect_identical(out(first), 2)
  Sys.sleep(1)
  expect_identical(file.mtime(build("1.0")$exe_file()), built)

  # A file the header includes changes, and the model code does not
  write_part(10L)
  expect_identical(out(build("1.0")), 11)
  # The code changes, as it does with a Stan function file
  expect_identical(out(build("2.0")), 12)
})

test_that("a run of a test model that fails is an error", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if(is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)))
  model <- compile_test_model(paste0(
    "data {\n  int<lower=0> n;\n}\n",
    "generated quantities {\n  vector[1] out = [n]';\n}\n"
  ))
  init <- list(theta = 0)
  expect_identical(stan_gq(model, list(n = 3L), init, "out"), 3)
  # After a run that worked, so that old output would be found
  expect_error(suppressWarnings(suppressMessages(
    stan_gq(model, list(n = -1L), init, "out")
  )))
  expect_error(stan_gq(model, list(n = 3L), init, "missing"))
})
