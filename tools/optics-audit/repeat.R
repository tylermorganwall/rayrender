source("tools/optics-audit/bench.R")
options(cores = 8)
p = readRDS(make_profile("triplet", "horizontal"))
p$ghosts$strength = 0
p$coefficients[34:2337, 1] = 0
filename = tempfile(fileext = ".rrlens")
saveRDS(p, filename)
A = assembly(p, "horizontal")
d = 9 - (sensor_gap(p, 7) + tail(A[, 2], 1)) / 1000
s = sphere(
  x = -.173 * d,
  y = -.0865 * d,
  z = 9,
  radius = .002 * d,
  material = light("white", intensity = 1)
)
ref = readRDS(file.path(out, "finite-triplet-horizontal.rds"))$unequal
pix = expand.grid(y = seq_len(nrow(ref)), x = seq_len(ncol(ref)))
measure = function(a) mom(cbind(1, pix$x, pix$y, as.vector(a)))
u = measure(ref)
for (samples in c(512, 8192)) {
  set.seed(seed)
  im = if (samples == 512) {
    readRDS(file.path(out, "render-triplet-horizontal.rds"))$unequal_exact
  } else {
    render_scene(
      s,
      camera_description_file = filename,
      width = 120,
      height = 80,
      lookfrom = c(0, 0, 0),
      lookat = c(0, 0, 1),
      film_size = 40 * sqrt(2),
      focal_distance = 2.95,
      aperture = 7,
      iso = 100,
      samples = samples,
      sample_method = "sobol",
      integrator_type = "nee",
      clamp_value = Inf,
      ambient_light = FALSE,
      backgroundhigh = "black",
      backgroundlow = "black",
      max_depth = 2,
      denoise = FALSE,
      bloom = FALSE,
      progress = FALSE,
      preview = FALSE,
      plot_scene = FALSE,
      tonemap = "raw"
    )[,, 2]
  }
  v = measure(im)
  record(
    "image_convergence",
    samples = samples,
    centroid_px = sqrt(sum((v[2:3] - u[2:3])^2)),
    cov_rel = sqrt(
      sum(((v[4:6] - u[4:6]) * c(1, 1, sqrt(2)))^2) /
        sum((u[4:6] * c(1, 1, sqrt(2)))^2)
    ),
    flux_rel = abs(sum(im) / sum(ref) - 1),
    normalized_L1 = sum(abs(im / sum(im) - ref / sum(ref)))
  )
  if (samples == 8192) saveRDS(im, file.path(out, "triplet-repeat-linear.rds"))
}
flush_tables()
