source("tools/optics-audit/bench.R")
options(cores = 4)
for (base in c("triplet", "petzval")) {
  for (axis in c("none", "horizontal", "vertical")) {
    p = readRDS(make_profile(base, axis))
    D = desqueeze(axis)
    z = .9
    # Finite disk with sufficient angular area to measure the two independent backend samplers.
    subject = sphere(
      x = .001,
      y = -.0005,
      z = z,
      radius = .00055,
      material = light("white", intensity = 1)
    )
    for (mode in c("exact", "hybrid")) {
      variant = p
      variant$ghosts$strength = 0
      if (mode == "exact") {
        variant$coefficients[34:2337, 1] = 0
      }
      filename = tempfile(fileext = ".rrlens")
      saveRDS(variant, filename)
      images = list()
      for (backend in c("nee", "metal")) {
        set.seed(seed)
        im = render_scene(
          subject,
          camera_description_file = filename,
          width = as.integer(64 * D[1]),
          height = as.integer(64 * D[2]),
          film_size = 1.6 * sqrt(2),
          lookfrom = c(0, 0, 0),
          lookat = c(0, 0, 1),
          focal_distance = focus,
          aperture = 7,
          iso = 100,
          backgroundhigh = "black",
          backgroundlow = "black",
          ambient_light = FALSE,
          denoise = FALSE,
          bloom = FALSE,
          tonemap = "raw",
          progress = FALSE,
          plot_scene = FALSE,
          preview = FALSE,
          max_depth = 2,
          sample_method = "sobol",
          samples = 1024,
          integrator_type = backend
        )
        if (backend == "metal" && !isTRUE(attr(im, "wavefront")$used)) {
          stop("Metal hardware unavailable")
        }
        images[[backend]] = im[,, 2]
      }
      a = images$nee
      b = images$metal
      pix = expand.grid(y = seq_len(nrow(a)), x = seq_len(ncol(a)))
      measure = function(im) mom(cbind(1, pix$x, pix$y, as.vector(im)))
      u = measure(a)
      v = measure(b)
      record(
        "metal",
        base = base,
        axis = axis,
        mode = mode,
        centroid_px = sqrt(sum((u[2:3] - v[2:3])^2)),
        cov_rel = sqrt(
          sum(((u[4:6] - v[4:6]) * c(1, 1, sqrt(2)))^2) /
            sum((u[4:6] * c(1, 1, sqrt(2)))^2)
        ),
        flux_rel = abs(sum(b) / sum(a) - 1),
        normalized_L1 = sum(abs(a / sum(a) - b / sum(b))),
        q_cpu = u[7],
        q_metal = v[7]
      )
      saveRDS(
        images,
        file.path(out, paste("device", base, axis, mode, "rds", sep = "."))
      )
    }
    flush_tables()
  }
}
