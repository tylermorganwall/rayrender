# This file is part of the standard setup for testthat.
# It is recommended that you do not modify it.
#
# Where should you do additional test configuration?
# Learn more about the roles of various files in:
# * https://r-pkgs.org/tests.html
# * https://testthat.r-lib.org/reference/test_package.html#special-files

library(testthat)
library(rayrender)

timing_log = Sys.getenv("RAYRENDER_TEST_TIMING_LOG")
if (nzchar(timing_log)) {
  # Test output stays buffered inside covr. Write timings separately so CI can
  # show the active test even if the job does not finish.
  write_timing = function(event, file, test = "") {
    elapsed = proc.time()
    cat(
      sprintf(
        "[rayrender tests] %s %-10s %s %s (elapsed %.2fs, CPU %.2fs)\n",
        format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
        event, file, test, elapsed[["elapsed"]], sum(elapsed[c("user.self", "sys.self", "user.child", "sys.child")])
      ),
      file = timing_log, append = TRUE
    )
  }
  timing_reporter = R6::R6Class(
    "RayrenderTimingReporter",
    inherit = testthat::CheckReporter,
    public = list(
      file_name = "",
      start_file = function(filename) {
        self$file_name = basename(filename)
        write_timing("file start", self$file_name)
      },
      end_file = function() {
        write_timing("file end", self$file_name)
      },
      start_test = function(context, test) {
        write_timing("test start", self$file_name, test)
      },
      end_test = function(context, test) {
        write_timing("test end", self$file_name, test)
      }
    )
  )
  options(testthat.default_check_reporter = timing_reporter$new())
}

shard = Sys.getenv("RAYRENDER_COVERAGE_SHARD")
if (nzchar(shard)) {
  stopifnot(shard %in% c("1", "2", "3"),
            nzchar(Sys.getenv("RAYRENDER_COVERAGE_MANIFEST")))
  options(rayrender.coverage.shard = as.integer(shard))
  Sys.setenv(TESTTHAT_IS_CHECKING = "true")
  options(cli.hyperlink = FALSE)
  cameras = read.delim("testthat/coverage-camera.tsv", quote = "")
  if (shard == "1") {
    # Keep the normal suite and grid order. Run the two camera files only
    # through their individual assignments below, including on this shard.
    suite_dir = Sys.getenv("RAYRENDER_COVERAGE_TESTS")
    stopifnot(nzchar(suite_dir), file.exists(file.path(suite_dir, "testthat.R")))
    suite = withr::with_dir(suite_dir, test_check(
      "rayrender", filter = "integrator|cpp|^(camera-exposure|wavefront-animation)$",
      invert = TRUE
    ))
    stopifnot(!any(as.data.frame(suite)$file %in% cameras$file))
  } else {
    run = test_file(
      "testthat/test-basic-rendering.R", desc = "render_scene basic options",
      package = "rayrender", load_package = "installed", stop_on_failure = TRUE,
      reporter = getOption("testthat.default_check_reporter", "Check")
    )
    stopifnot(identical(as.data.frame(run)$test, "render_scene basic options"))
  }

  for (i in which(cameras$shard == shard)) {
    run = test_file(
      file.path("testthat", cameras$file[i]), desc = cameras$test[i],
      package = "rayrender", load_package = "installed", stop_on_failure = TRUE,
      reporter = getOption("testthat.default_check_reporter", "Check")
    )
    result = as.data.frame(run)
    stopifnot(identical(result$file, cameras$file[i]),
              identical(result$test, cameras$test[i]))
    # Linux reaches the Metal skip after the exposure tests' CPU assertions.
    # The Metal-only animation probes can skip before their first assertion.
    if (result$skipped) {
      reason = run[[1L]]$results[[result$nb]]$message
      stopifnot(reason %in% c("Reason: Metal runtime unavailable", "Reason: Metal unavailable"))
    }
    stopifnot(result$passed > 0L || (result$skipped && result$file == "test-wavefront-animation.R"))
    cat(sprintf("camera\t%s %s\t1\n", result$file, result$test),
        file = Sys.getenv("RAYRENDER_COVERAGE_MANIFEST"), append = TRUE)
  }
} else if (!isTRUE(as.logical(Sys.getenv("RAY_COLOR_DEBUG", "false")))) {
  if (isTRUE(as.logical(Sys.getenv("NOT_CRAN", "false")))) {
    test_check("rayrender", filter = c("integrator|cpp"), invert = TRUE)
  } else {
    test_check("rayrender", filter = c("integrator|cpp"), invert = TRUE)
  }
} else {
  test_check("rayrender", filter = "integrator")
}
