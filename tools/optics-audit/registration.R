source("tools/optics-audit/bench.R")
for (base in c("triplet", "petzval")) {
  for (axis in c("none", "horizontal", "vertical")) {
    p = readRDS(make_profile(base, axis))
    lens = assembly(p, axis)
    D = desqueeze(axis)
    n = 65536L
    k = 0:(n - 1)
    r = lens[1, 5] / 2 * sqrt((k + .5) / n)
    phase = k * pi * (3 - sqrt(5))
    xy = cbind(r * cos(phase), r * sin(phase))
    slope = c(.0523, -.1041)
    if (axis == "vertical") {
      slope = as.numeric(R90 %*% slope)
    }
    ids = which(lens[, 4] > 0)
    pairs = combn(ids, 2)
    dims = as.integer(128 * D)
    pitch_raw = gate / dims
    buffer = list()
    for (ap in c(7, if (base == "petzval") 19.7)) {
      rear = sensor_gap(p, ap)
      Z = rear + tail(lens[, 2], 1)
      distance = 1e6 + Z
      ray = incident(lens, xy, slope, distance, Z)
      subject = add_light(
        sphere(y = -100, radius = .01, material = diffuse("black")),
        point_light(c(-1000 * slope, distance / 1000), intensity = 1000^2)
      )
      ref = matrix(0, dims[2], dims[1])
      grid = function(s) {
        use = which(s[, 1] > 0)
        # R coordinates at pixel centers; x is reversed and row increases with optical y.
        x = (.5 - s[use, 2] / gate) * dims[1] + .5
        y = (.5 + s[use, 3] / gate) * dims[2] + .5
        ix = floor(x)
        iy = floor(y)
        fx = x - ix
        fy = y - iy
        a = c(ix, ix + 1, ix, ix + 1)
        b = c(iy, iy, iy + 1, iy + 1)
        weight = c((1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy) *
          rep(s[use, 4], 4)
        valid = a >= 1 & b >= 1 & a <= dims[1] & b <= dims[2]
        as.matrix(Matrix::sparseMatrix(
          i = b[valid],
          j = a[valid],
          x = weight[valid],
          dims = rev(dims)
        ))
      }
      for (j in seq_len(ncol(pairs))) {
        m = audit_reference(
          lens,
          ray$input,
          visits(pairs[1, j], pairs[2, j], nrow(lens)),
          ap / 2
        )
        ref = ref + grid(spot(m, rear, ray$weight, TRUE)) / prod(pitch_raw)
      }
      for (mode in c("exact", "hybrid")) {
        variant = p
        variant$ghosts$samples = n
        if (mode == "exact") {
          variant$ghosts["map"] = list(NULL)
        }
        file = tempfile(fileext = ".rrlens")
        saveRDS(variant, file)
        set.seed(seed)
        img = render_scene(
          subject,
          camera_description_file = file,
          width = dims[1],
          height = dims[2],
          lookfrom = c(0, 0, 0),
          lookat = c(0, 0, 1),
          iso = 100,
          focal_distance = focus,
          film_size = gate * sqrt(2),
          aperture = ap,
          samples = 4,
          clamp_value = Inf,
          ambient_light = FALSE,
          backgroundhigh = "black",
          backgroundlow = "black",
          max_depth = 2,
          denoise = FALSE,
          bloom = FALSE,
          plot_scene = FALSE,
          preview = FALSE,
          progress = FALSE,
          tonemap = "raw",
          integrator_type = "nee"
        )[,, 1]
        pix = expand.grid(y = seq_len(nrow(ref)), x = seq_len(ncol(ref)))
        extract = function(im) mom(cbind(1, pix$x, pix$y, as.vector(im)))
        m = extract(ref)
        v = extract(img)
        record(
          "registration",
          base = base,
          axis = axis,
          ap = ap,
          mode = mode,
          centroid_px = sqrt(sum((v[2:3] - m[2:3])^2)),
          cov_rel = sqrt(
            sum(((v[4:6] - m[4:6]) * c(1, 1, sqrt(2)))^2) /
              sum((m[4:6] * c(1, 1, sqrt(2)))^2)
          ),
          flux_rel = abs(sum(img) / sum(ref) - 1),
          normalized_L1 = sum(abs(img / sum(img) - ref / sum(ref))),
          reference_flux = sum(ref) * prod(pitch_raw),
          image_flux = sum(img) * prod(pitch_raw)
        )
        buffer[[paste(ap, mode)]] = img
      }
      buffer[[paste(ap, "reference")]] = ref
    }
    saveRDS(
      buffer,
      file.path(out, paste0("registered-", base, "-", axis, ".rds"))
    )
    flush_tables()
  }
}
