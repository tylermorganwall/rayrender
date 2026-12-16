source("tools/optics-audit/bench.R")
options(cores = 6)
t = (c(9, 20) - .5) / 25
colors = c("#A8D5FF", "#FFCF8A")
scene = sphere(y = -100, radius = .01, material = diffuse("black"))
for (i in seq_along(t)) {
  scene = add_object(
    scene,
    sphere(
      x = -1.8 + 3.7 * t[i],
      y = 2.45 - .30 * t[i] - 4 * .44 * t[i] * (1 - t[i]) - .032,
      z = -2.2 - .4 * t[i],
      radius = .025,
      material = light(colors[i], intensity = 24000)
    )
  )
}
p = readRDS(camera_lens(
  "petzval",
  film_size = 55,
  adapter = lens_adapter_anamorphic("vertical"),
  ghosts = lens_ghosts(samples = 16384L)
))
exact = p
exact$coefficients[34:2337, 1] = 0
exact$ghosts["map"] = list(NULL)
film = sqrt(54.12^2 + 25.58^2)
aspect = 715 / 500 * squeeze
raw_width = film * aspect / sqrt(1 + aspect^2)
# Optical coordinates on the square-pixel display, centered at the middle of the frame.
pix = expand.grid(row = 1:500, col = 1:715)
x = (.5 - (pix$col - .5) / 715) * raw_width
y = ((pix$row - .5) / 500 - .5) * raw_width * 500 / 715
ref = read.csv(file.path(out, "portrait.csv"))
ref = ref[ref$n == 65536 & ref$target %in% c("cool", "warm"), ]
frames_rgb = list()
for (mode in c("exact", "hybrid")) {
  profile = if (mode == "exact") exact else p
  for (state in c("off", "on")) {
    profile$ghosts$strength = as.numeric(state == "on")
    path = tempfile(fileext = ".rrlens")
    saveRDS(profile, path)
    set.seed(42)
    im = render_scene(
      scene,
      camera_description_file = path,
      width = 715,
      height = 500,
      lookfrom = c(.1, 1.52, 3),
      lookat = c(.1, 1.41, 0),
      film_size = film,
      focal_distance = 2.95,
      aperture = 19.7,
      samples = 128,
      sample_method = "sobol",
      integrator_type = "nee",
      iso = 500,
      ambient_light = FALSE,
      backgroundlow = "black",
      backgroundhigh = "black",
      max_depth = 2,
      denoise = FALSE,
      bloom = FALSE,
      clamp_value = Inf,
      tonemap = "raw",
      progress = FALSE,
      preview = FALSE,
      plot_scene = FALSE
    )[,, 1:3, drop = FALSE]
    if (state == "off") {
      direct = im
      for (i in seq_len(nrow(ref))) {
        take = (x - ref$cx[i])^2 + (y - ref$cy[i])^2 < 3^2
        v = mom(cbind(1, x[take], y[take], as.vector(im[,, 2])[take]))
        record(
          "garland",
          mode = mode,
          target = ref$target[i],
          q = v[7],
          angle_deg = v[8],
          cx = v[2],
          cy = v[3],
          green_sum = v[1]
        )
      }
    }
    frames_rgb[[paste(mode, if (state == "off") "direct" else "ghost")]] =
      if (state == "off") direct else im - direct
  }
}
for (component in c("direct", "ghost")) {
  a = frames_rgb[[paste("exact", component)]]
  b = frames_rgb[[paste("hybrid", component)]]
  record(
    "garland_comparison",
    component = component,
    normalized_L1 = sum(abs(a / sum(a) - b / sum(b))),
    flux_rel = abs(sum(b) / sum(a) - 1),
    exact_sum = sum(a),
    hybrid_sum = sum(b)
  )
}
saveRDS(frames_rgb, file.path(out, "garland-linear.rds"))
flush_tables()
