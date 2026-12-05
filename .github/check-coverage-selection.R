# Exercise the real test driver, substituting only the expensive render call.
# This checks each argument vector and its seed, without rebuilding images.
coverage_cases <- function(shard) {
  withr::local_options(list(rayrender.coverage.shard = shard))
  withr::local_seed(918L)
  manifest <- tempfile()
  on.exit(unlink(manifest), add = TRUE)
  withr::local_envvar(c(RAYRENDER_COVERAGE_MANIFEST = manifest))
  test <- new.env(parent = asNamespace("rayrender"))
  calls <- character()
  scenes <- character()
  test$test_that <- function(desc, code) {
    if (identical(desc, "render_scene basic options")) {
      eval(substitute(code), envir = parent.frame())
    }
  }
  test$skip_on_cran <- function() NULL
  test$expect_no_error <- force
  test$expect_error <- function(code) {
    message <- tryCatch({ force(code); NA_character_ }, error = conditionMessage)
    stopifnot(identical(message, "expected invalid bloom dimension"))
  }
  test$render_scene <- function(...) {
    args <- list(...)
    if (length(scenes) == 0L) {
      scenes <<- digest::digest(args$scene, algo = "sha256")
    }
    args$scene <- NULL
    calls <<- c(calls, digest::digest(list(args, .Random.seed), algo = "sha256"))
    if (identical(args$width, 3) || identical(args$height, 3)) {
      stop("expected invalid bloom dimension")
    }
    stats::runif(1L)
    invisible(NULL)
  }
  sys.source("tests/testthat/test-basic-rendering.R", envir = test)
  list(calls = calls, scene = scenes, seed = .Random.seed)
}

full <- coverage_cases(0L)
parts <- lapply(1:3, coverage_cases)
sharded <- unlist(lapply(parts, "[[", "calls"), use.names = FALSE)
stopifnot(
  length(full$calls) == 196L,
  identical(sort(sharded), sort(full$calls)),
  all(vapply(parts, function(part) identical(part$scene, full$scene), logical(1))),
  identical(parts[[1L]]$seed, full$seed)
)
message("Coverage selection preserves all 194 render cases, both error checks, and the main test RNG state.")
