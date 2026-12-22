args <- commandArgs(trailingOnly = TRUE)
stopifnot(
  length(args) == 3L, args[[1L]] %in% c("measure", "report"),
  identical(as.character(utils::packageVersion("covr")), "4.1.0")
)
library(covr)

source_sha <- Sys.getenv("RAYRENDER_COVERAGE_SOURCE")
run_id <- Sys.getenv("GITHUB_RUN_ID")
run_attempt <- Sys.getenv("GITHUB_RUN_ATTEMPT")
source_root <- normalizePath(".")
shard_ids <- as.character(1:3)
stopifnot(
  grepl("^[0-9a-f]{40}$", source_sha),
  grepl("^[0-9]+$", run_id),
  grepl("^[1-9][0-9]*$", run_attempt),
  identical(system2("git", c("rev-parse", "HEAD"), stdout = TRUE), source_sha)
)

# Independently enumerate the top-level tests in both files excluded from
# test_check(). A new, renamed or duplicate test must not silently disappear.
cameras <- utils::read.delim("tests/testthat/coverage-camera.tsv", quote = "")
camera_files <- c("test-camera-exposure.R", "test-wavefront-animation.R")
stopifnot(setequal(cameras$file, camera_files), setequal(cameras$shard, 1:3))
for (file in camera_files) {
  expressions <- parse(file.path("tests/testthat", file), keep.source = FALSE)
  descriptions <- vapply(expressions, function(expr) {
    stopifnot(is.call(expr), identical(expr[[1L]], quote(test_that)),
              is.character(expr[[2L]]))
    expr[[2L]]
  }, character(1))
  assigned <- cameras$test[cameras$file == file]
  if (anyDuplicated(assigned) || !identical(sort(assigned), sort(descriptions))) {
    stop("Update coverage-camera.tsv to assign each test in ", file, " exactly once")
  }
}

if (args[[1L]] == "measure") {
  shard <- Sys.getenv("RAYRENDER_COVERAGE_SHARD")
  stopifnot(shard %in% shard_ids)
  # --install-tests overlays tests/ on inst/tests/. Run only the checked-out
  # suite so legacy examples shipped with the package cannot enter discovery.
  Sys.setenv(RAYRENDER_COVERAGE_TESTS = file.path(source_root, "tests"))
  coverage <- package_coverage(
    type = "tests",
    quiet = FALSE,
    clean = FALSE,
    install_path = args[[2L]],
    allow_failures = FALSE
  )
  cases <- utils::read.delim(
    Sys.getenv("RAYRENDER_COVERAGE_MANIFEST"), header = FALSE, quote = "",
    col.names = c("event", "grid", "index"),
    colClasses = c("character", "character", "integer")
  )
  stopifnot(nrow(cases) > 0L)
  if (shard == "1") {
    withr::with_libpaths(
      args[[2L]], source(".github/check-coverage-selection.R", local = TRUE),
      action = "prefix"
    )
  }
  dir.create(args[[3L]], recursive = TRUE, showWarnings = FALSE)
  saveRDS(
    list(shard = shard, source = source_sha, run_id = run_id, attempt = run_attempt,
         cases = cases, coverage = coverage),
    file.path(args[[3L]], paste0("shard-", shard, ".rds"))
  )
} else {
  expected <- paste0("shard-", shard_ids, ".rds")
  actual <- list.files(args[[2L]], all.files = TRUE, no.. = TRUE)
  if (!identical(sort(actual), sort(expected))) {
    stop("Expected one artifact per coverage shard for this attempt; use Re-run all jobs")
  }
  parts <- lapply(file.path(args[[2L]], expected), readRDS)
  for (i in seq_along(parts)) {
    part <- parts[[i]]
    stopifnot(
      identical(part$shard, shard_ids[[i]]),
      identical(part$source, source_sha),
      identical(part$run_id, run_id),
      identical(part$attempt, run_attempt),
      inherits(part$coverage, "coverage"),
      identical(attr(part$coverage, "root"), source_root),
      identical(attr(part$coverage, "package")$package, "rayrender"),
      identical(attr(part$coverage, "package")$path, source_root)
    )

    # Check the actual test cases rather than trusting an artifact name or
    # merging the percentages. Each grid case has exactly one shard owner.
    sizes <- c(basic = 32L, cam_info = 48L, post = 16L, debug = 16L,
               sampling = 64L, termination = 9L, real_cam = 9L)
    expected_grid <- paste("grid", names(sizes), sizes)
    expected_cases <- unlist(lapply(names(sizes), function(grid) {
      n <- sizes[[grid]]
      rows <- seq_len(n)
      paste("case", grid, rows[(n - rows) %% 3L == i - 1L])
    }), use.names = FALSE)
    expected_once <- if (i == 1L) {
      c("once bloom_dimensions 2", "once cran_smoke 1")
    }
    assigned <- cameras[cameras$shard == i, ]
    expected_camera <- with(assigned, paste("camera", file, test, 1L))
    expected_manifest <- c(expected_grid, expected_cases, expected_once, expected_camera)
    manifest <- with(part$cases, paste(event, grid, index))
    if (!identical(sort(manifest), sort(expected_manifest))) {
      stop("Coverage shard ", i, " did not complete exactly its assigned render and camera cases")
    }
  }

  traces <- lapply(parts, function(part) {
    vapply(part$coverage, function(trace) {
      utils::getSrcFilename(trace$srcref, full.names = TRUE)
    }, character(1))
  })
  for (pair in utils::combn(seq_along(traces), 2L, simplify = FALSE)) {
    first <- traces[[pair[[1L]]]]
    second <- traces[[pair[[2L]]]]
    common <- intersect(names(first), names(second))
    stopifnot(identical(first[common], second[common]))
  }
  coverage <- do.call(c, lapply(parts, "[[", "coverage"))
  print(coverage)
  percent <- percent_coverage(coverage)
  stopifnot(is.finite(percent))

  out <- args[[3L]]
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  badge(coverage, file.path(out, "coverage.svg"))
  report(coverage, file.path(out, "index.html"), browse = FALSE)

  summary <- Sys.getenv("GITHUB_STEP_SUMMARY")
  if (nzchar(summary)) {
    cat(
      sprintf("### Rayrender test coverage: %.2f%% (covr 4.1.0)\n\n", percent),
      "All three Linux test shards passed (optional OpenUSD disabled).\n",
      "Download the **coverage-report** artifact, unzip it, and open `index.html`.\n",
      file = summary, append = TRUE
    )
  }
}
