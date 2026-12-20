# Run from the checkout root with this version of rayrender installed.
# Rscript vignettes/scripts/lens-costs.R [output CSV]
library(rayrender)
source("vignettes/scripts/portrait-attachments.R", local = TRUE)
options(cores = 4L)
args = commandArgs(trailingOnly = TRUE)
output = if (length(args)) {
  args[1]
} else {
  "vignettes/figures/lens-schematics/costs.csv"
}

stopifnot(endsWith(output, ".csv"))

# Keep scene work small enough to see the cost of the camera. Four point
# sources remain visible from the pupil with every attachment.
scene = sphere(radius = .35, material = diffuse("ivory"))
for (x in c(-.42, .42)) {
  for (y in c(-.22, .22)) {
    scene = add_light(
      scene,
      point_light(c(x, y, 1), intensity = 5, name = paste(x, y))
    )
  }
}

#' @param path Camera profile or raw surface prescription.
#' @return Total elapsed milliseconds for one call, including profile loading.
#' @keywords internal
time_frame = function(path) {
  set.seed(42)
  start = proc.time()[["elapsed"]]
  frame = render_scene(
    scene,
    camera_description_file = path,
    lookfrom = c(0, 0, 3),
    lookat = c(0, 0, 0),
    focal_distance = 3,
    film_size = 55,
    width = 192,
    height = 128,
    samples = 16,
    max_depth = 2,
    integrator_type = "nee",
    sample_method = "sobol",
    ambient_light = FALSE,
    tonemap = "raw",
    bloom = FALSE,
    denoise = FALSE,
    preview = FALSE,
    progress = FALSE,
    plot_scene = FALSE
  )
  elapsed = proc.time()[["elapsed"]] - start
  stopifnot(all(is.finite(frame)), max(frame[,, 1:3]) > 0)
  round(1000 * elapsed)
}

# Edits start from a direct-only Petzval so no reflected map is inherited.
base = camera_lens("petzval", film_size = 55, focal_distance = 3)
invisible(time_frame(base))
adapters = adapters[!vapply(adapters, is.null, logical(1))]
adapters$stack = list(adapters$vertical, adapters$split)
cases = list(
  analytic = list(lens = "round-85"),
  petzval = list(lens = "petzval", film_size = 55, focal_distance = 3),
  blades = list(pupil = lens_pupil(shape = 6)),
  mask = list(
    pupil = lens_pupil(mask = matrix(seq(.2, 1, length.out = 256), 16))
  ),
  stopped = list(pupil = lens_pupil(f_number = 8)),
  tilt = list(pupil = lens_pupil(tilt = c(0, 3), shift = c(0, 1))),
  polynomial = list(ghosts = TRUE),
  traced = list(ghosts = lens_ghosts(method = "trace")),
  sensor = list(ghosts = lens_ghosts(sensor_reflectance = .02)),
  budget = list(ghosts = lens_ghosts(samples = 1024L)),
  sensor_trace = list(
    ghosts = lens_ghosts(method = "trace", sensor_reflectance = .02)
  ),
  vertical_trace = list(
    adapter = adapters$vertical,
    ghosts = lens_ghosts(method = "trace")
  )
)
for (id in names(adapters)) {
  cases[[id]] = list(adapter = adapters[[id]])
  cases[[paste0(id, "_ghosts")]] = list(adapter = adapters[[id]], ghosts = TRUE)
}

# Profile creation includes calibration (where needed) and saving the file.
# Interleave repeated frames and builds. Each round uses fresh profiles.
raw = system.file(
  "extdata/lenses/petzval-85mm.lens",
  package = "rayrender",
  mustWork = TRUE
)
#' @param id Name of a tested configuration.
#' @param trial Repetition number.
#' @param measure_read Default `FALSE`. Also time a separate warm read.
#' @return One timing record for profile preparation and rendering.
#' @keywords internal
time_case = function(id, trial, measure_read = FALSE) {
  gc()
  if (id == "prescription") {
    path = raw
    build_ms = NA_real_
  } else {
    config = cases[[id]]
    if (is.null(config$lens)) {
      config$lens = base
    }
    start = proc.time()[["elapsed"]]
    path = do.call(camera_lens, config)
    build_ms = round(1000 * (proc.time()[["elapsed"]] - start))
  }
  frame_ms = time_frame(path)
  row = data.frame(trial, id, build_ms, frame_ms, bytes = file.size(path))
  if (measure_read) {
    start = proc.time()[["elapsed"]]
    invisible(readRDS(path))
    row$read_ms = round(1000 * (proc.time()[["elapsed"]] - start))
  }
  message(trial, "  ", id, "  ", build_ms, " / ", frame_ms, " ms")
  row
}
rows = list()
for (trial in 1:5) {
  set.seed(100 + trial)
  for (id in sample(c(names(cases), "prescription"))) {
    rows[[length(rows) + 1L]] = time_case(id, trial)
  }
  write.csv(do.call(rbind, rows), output, row.names = FALSE)
}

# A larger light budget can amortize loading the sparse transfer table.
# Keep the long runs separate so they leave the small trials in the same order.
for (method in c("polynomial", "trace")) {
  cases[[paste0(method, "_large")]] = list(
    ghosts = lens_ghosts(method = method, samples = 262144)
  )
}
large = list()
for (trial in 1:5) {
  ids = c("polynomial_large", "trace_large")
  if (trial %% 2 == 0) {
    ids = rev(ids)
  }
  for (id in ids) {
    large[[length(large) + 1L]] = time_case(id, trial, measure_read = TRUE)
  }
}
write.csv(
  do.call(rbind, large),
  sub("[.]csv$", "-large.csv", output),
  row.names = FALSE
)
