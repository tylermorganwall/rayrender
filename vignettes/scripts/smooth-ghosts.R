# Run from the checkout root. The vignette also includes the first block.
# ---- isolate-ghosts
library(rayrender)
options(cores = 4L)
base = camera_lens("petzval", film_size = 55, focal_distance = 2.88)
# Use the same scene, lens, exposure, resolution and random sequence both times.
lamp = sphere(y = -0.27, radius = 0.14) |>
  add_light(point_light(c(0.22, 0.06, 1), intensity = 20))

raw_frame = function(profile) {
  set.seed(42)
  frame = render_scene(
    lamp,
    camera_description_file = profile,
    lookfrom = c(0, 0, 3),
    lookat = c(0, 0, 0),
    film_size = 55,
    focal_distance = 3,
    width = 360,
    height = 240,
    samples = 16,
    max_depth = 2,
    sample_method = "sobol",
    integrator_type = "nee",
    ambient_light = FALSE,
    tonemap = "raw",
    auto_exposure = FALSE,
    bloom = FALSE,
    denoise = FALSE,
    preview = FALSE,
    progress = FALSE,
    plot_scene = FALSE
  )
  frame[,, 1:3]
}

lit = camera_lens(
  base,
  ghosts = lens_ghosts(samples = 16384, reconstruction = "bilinear")
)
direct = raw_frame(base)
reflected = raw_frame(lit) - direct
result = raw_frame(camera_lens(
  lit,
  ghosts = lens_ghosts(reconstruction = "adaptive")
))
smoothed = result - direct

# ---- check-ghosts
reference = raw_frame(camera_lens(
  lit,
  ghosts = lens_ghosts(samples = 524288)
)) -
  direct
stopifnot(min(reflected) > -1e-6, max(reflected) > 0, max(direct) > 0)
for (x in list(reflected, smoothed)) {
  message(sprintf(
    "Linear RGB RMSE %.6f   summed RGB %.3f",
    sqrt(mean((x - reference)^2)),
    sum(x)
  ))
}
stopifnot(
  abs(sum(smoothed) / sum(reflected) - 1) < 1e-6,
  mean((smoothed - reference)^2) < mean((reflected - reference)^2)
)
# One neutral point source, one shared display scale. The direct pass is omitted.
sheet = do.call(
  cbind,
  lapply(list(reflected, smoothed, reference), function(x) x[,, 2])
)
display = sqrt(pmax(0, pmin(1, sheet / max(reference))))
dim(display) = dim(sheet)
png::writePNG(display, "vignettes/figures/lens-schematics/ghost-smoothing.png")
