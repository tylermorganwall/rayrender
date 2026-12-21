source("tools/optics-audit/bench.R")
options(cores = 4)
scene_iso = 100
backend = "nee"
for (base in c("triplet", "petzval")) {
  for (axis in c("none", "horizontal", "vertical")) {
    p = readRDS(make_profile(base, axis))
    lens = assembly(p, axis)
    Z = (sensor_gap(p, 7) + tail(lens[, 2], 1)) / 1000
    D = desqueeze(axis)
    imgs = list()
    for (mode in c("exact", "hybrid")) {
      variant = p
      variant$ghosts$strength = 0
      if (mode == "exact") {
        variant$coefficients[34:2337, 1] = 0
        variant$ghosts["map"] = list(NULL)
      }
      filename = tempfile(fileext = ".rrlens")
      saveRDS(variant, filename)
      photograph = function(subject, side, ap = 7, spp = 256, pixels = 80) {
        set.seed(seed)
        render_scene(
          subject,
          camera_description_file = filename,
          lookfrom = c(0, 0, 0),
          lookat = c(0, 0, 1),
          width = as.integer(pixels * D[1]),
          height = as.integer(pixels * D[2]),
          aperture = ap,
          film_size = side * sqrt(2),
          focal_distance = focus,
          iso = scene_iso,
          samples = spp,
          sample_method = "sobol",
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
          integrator_type = backend
        )[,, 1:3, drop = FALSE]
      }
      lamp = function(x, y, z, r) {
        sphere(
          x = x,
          y = y,
          z = z,
          radius = r,
          material = light("white", intensity = 1)
        )
      }
      for (target in c("near", "far", "dx", "dy", "unequal")) {
        near = target == "near"
        far = target == "far"
        offset = target == "unequal"
        depth = if (near) {
          .9
        } else if (far || offset) {
          9
        } else {
          focus
        }
        angle = switch(
          target,
          dx = c(.002, 0),
          dy = c(0, .002),
          unequal = c(.173, .0865),
          c(0, 0)
        )
        if (axis == "vertical" && offset) {
          angle = as.numeric(R90 %*% angle)
        }
        side = if (offset) {
          gate
        } else if (base == "petzval") {
          1.6
        } else {
          .8
        }
        # Unit-radiance sphere of angular radius 300 microradians, or 2 mrad for the full gate.
        radius = (depth - Z) * if (offset) .002 else .0003
        im = photograph(
          lamp(-angle[1] * (depth - Z), -angle[2] * (depth - Z), depth, radius),
          side,
          spp = if (offset) 512 else 1024
        )
        label = paste(target, mode, sep = "_")
        imgs[[label]] = im[,, 2]
        pixels = expand.grid(y = seq_len(nrow(im)), x = seq_len(ncol(im)))
        s = cbind(
          1,
          (.5 - (pixels$x - .5) / ncol(im)) * side,
          ((pixels$y - .5) / nrow(im) - .5) * side,
          as.numeric(im[,, 2])
        )
        v = mom(s)
        summarize(
          "public_primary",
          list(
            base = base,
            axis = axis,
            mode = mode,
            target = target,
            raw_gate_mm = side,
            radius_mm = radius * 1000
          ),
          setNames(
            c(v, mom(warp(s, diag(D)))[7]),
            c(
              "flux_sum",
              "cx",
              "cy",
              "Cxx",
              "Cyy",
              "Cxy",
              "q",
              "angle",
              "display_q"
            )
          )
        )
        if (mode == "hybrid") {
          other = imgs[[paste(target, "exact", sep = "_")]]
          record(
            "public_fit",
            base = base,
            axis = axis,
            target = target,
            normalized_L1 = sum(abs(
              other / sum(other) - im[,, 2] / sum(im[,, 2])
            )),
            flux_rel = abs(sum(other) / sum(im[,, 2]) - 1)
          )
        }
      }
    }
    # Physical collimated disk, normalized to unit integrated radiance, with an asymmetric RGB source.
    # A second seeded render isolates the ghost pass including its native bilinear projection.
    for (ap in c(7, if (base == "petzval") 19.7)) {
      u = c(.0523, -.1041)
      if (axis == "vertical") {
        u = as.numeric(R90 %*% u)
      }
      angle = .04
      solid = 4 * pi * sin(angle * pi / 180 / 4)^2
      rgb = if (ap == 7) c(0, 1, 0) else c(1, .65, .25)
      dark = sphere(y = -100, material = diffuse("black"))
      subject = add_infinite_light(
        dark,
        disk_light(
          color = rgb,
          intensity = 1 / solid,
          direction = c(-u, 1),
          angular_diameter = angle
        )
      )
      for (mode in c("exact", "hybrid")) {
        variant = p
        if (mode == "exact") {
          variant$ghosts["map"] = list(NULL)
        }
        variant$ghosts$samples = 65536L
        variant$ghosts$strength = 0
        saveRDS(variant, filename)
        off = photograph(subject, gate, ap, 4, pixels = 128)
        variant$ghosts$strength = 1
        saveRDS(variant, filename)
        on = photograph(subject, gate, ap, 4, pixels = 128)
        imgs[[paste("disk_direct", ap, mode, sep = "_")]] = off
        imgs[[paste("disk_ghost", ap, mode, sep = "_")]] = on - off
      }
    }
    saveRDS(imgs, file.path(out, paste0("render-", base, "-", axis, ".rds")))
    flush_tables()
    message("Finished renderer ", base, " ", axis)
  }
}
