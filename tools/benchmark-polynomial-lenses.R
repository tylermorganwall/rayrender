# Run with an installed build. Optional arguments: output.csv and mode (render or startup).
library(rayrender)

# This benchmark compares a fitted transfer against its raw spherical glass.
lenses = subset(camera_lenses_available(), model == "spherical glass")

# Lights at several field angles reveal vignetting, distortion and off-axis blur.
compare_render = function(settings, path, scene) {
  set.seed(2026)
  started = proc.time()[["elapsed"]]
  image = render_scene(
    scene,
    camera_description_file = path,
    aperture = settings$aperture,
    film_size = settings$film_size,
    camera_scale = if (settings$lens == "petzval") 2.6 else 1,
    lookfrom = c(0, 0, 0),
    lookat = c(0, 0, -3),
    focal_distance = 3,
    width = 72,
    height = 48,
    samples = 256,
    integrator_type = "nee",
    sample_method = "sobol",
    max_depth = 2,
    min_variance = 0,
    ambient_light = FALSE,
    backgroundhigh = "black",
    backgroundlow = "black",
    preview = FALSE,
    progress = FALSE,
    plot_scene = FALSE,
    bloom = FALSE,
    denoise = FALSE
  )
  list(seconds = proc.time()[["elapsed"]] - started, rgb = image[,, 1:3])
}

benchmark_render = function(i) {
  s = lenses[i, ]
  fit_s = system.time(
    profile <- camera_lens(s$lens, film_size = s$film_size)
  )[["elapsed"]]
  rx = s$film_size * 0.41 / s$focal_length * 8
  scene = do.call(
    rbind,
    lapply(seq(-0.85, 0.85, length.out = 7), function(u) {
      sphere(
        x = u * rx,
        y = 0.29 * rx * cos(5 * u),
        z = -8,
        radius = 0.035 * rx,
        material = light("white", intensity = 3)
      )
    })
  )
  glass = compare_render(s, s$lens, scene)
  fitted = compare_render(s, profile, scene)
  # Bin in 4x4 tiles to measure spatial agreement despite independent pupil samples.
  a = glass$rgb[,, 1]
  b = fitted$rgb[,, 1]
  tile = (row(a) - 1L) %/% 4L + nrow(a) * ((col(a) - 1L) %/% 4L)
  av = tapply(a, tile, mean)
  bv = tapply(b, tile, mean)
  result = data.frame(
    lens = s$lens,
    fit_s = fit_s,
    glass_s = glass$seconds,
    polynomial_s = fitted$seconds,
    relative_flux_error = abs(sum(b) / sum(a) - 1),
    tile_relative_rmse = sqrt(sum((av - bv)^2) / sum(av^2))
  )
  print(result, row.names = FALSE)
  result
}

# Time camera construction and conversion to native coefficient storage.
# Measure RDS loading independently. Reuse each saved fit for all trials.
benchmark_startup = function(i, trial, profile) {
  s = lenses[i, ]
  start = proc.time()[["elapsed"]]
  prescription = rayrender:::read_lens_prescription(profile)
  load_s = proc.time()[["elapsed"]] - start
  result = rayrender:::compare_polynomial_lens_rcpp(
    prescription,
    s$film_size,
    3,
    s$aperture,
    if (s$lens == "petzval") 2.6 else 1,
    10000L,
    time_reference = TRUE
  )
  data.frame(lens = s$lens, trial = trial, load_s = load_s, as.list(result))
}

args = commandArgs(trailingOnly = TRUE)
mode = if (length(args) >= 2) {
  match.arg(args[2], c("render", "startup"))
} else {
  "render"
}
if (mode == "startup") {
  profiles = Map(camera_lens, lenses$lens, film_size = lenses$film_size)
  results = lapply(seq_len(3), function(trial) {
    indices = seq_len(nrow(lenses))
    if (trial == 2) {
      indices = rev(indices)
    }
    do.call(
      rbind,
      lapply(indices, function(i) benchmark_startup(i, trial, profiles[[i]]))
    )
  })
} else {
  results = lapply(seq_len(nrow(lenses)), benchmark_render)
}
results = do.call(rbind, results)
print(results, row.names = FALSE)
if (length(args)) {
  utils::write.csv(results, args[1], row.names = FALSE)
}
if (mode == "render") {
  stopifnot(
    all(results$relative_flux_error < 0.03),
    all(results$tile_relative_rmse < 0.08)
  )
}
