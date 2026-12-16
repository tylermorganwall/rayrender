source("tools/optics-audit/bench.R")
# Integrate the solid angle of the same uniformly emissive sphere seen by each actual
# pupil position. Both entrance area and source solid angle contribute to absolute flux.
for (base in c("triplet", "petzval")) {
  for (axis in c("none", "horizontal", "vertical")) {
    p = readRDS(make_profile(base, axis))
    l = assembly(p, axis)
    gap = sensor_gap(p, 7)
    Z = gap + tail(l[, 2], 1)
    rendered = readRDS(file.path(
      out,
      paste0("render-", base, "-", axis, ".rds")
    ))
    buffers = list()
    for (n in c(262144L, 524288L)) {
      k = seq_len(n) - .5
      r = l[1, 5] / 2 * sqrt(k / n)
      t = k * pi * (3 - sqrt(5))
      xy = cbind(r * cos(t), r * sin(t))
      radial = (k * .7548776662466927) %% 1
      azimuth = (k * .5698402909980532) %% 1 * 2 * pi
      xx = if (axis == "vertical") 0 * xy[, 1] else xy[, 1]
      yy = if (axis == "horizontal") 0 * xy[, 2] else xy[, 2]
      radius = l[1, 1]
      root = sign(radius) * sqrt(radius^2 - xx^2 - yy^2)
      sag = (xx^2 + yy^2) / (radius + root)
      for (target in c("near", "far", "dx", "dy", "unequal")) {
        d = switch(target, near = 900, far = 9000, unequal = 9000, 2950) - Z
        f = switch(
          target,
          dx = c(.002, 0),
          dy = c(0, .002),
          unequal = c(.173, .0865),
          c(0, 0)
        )
        if (axis == "vertical" && target == "unequal") {
          f = as.vector(R90 %*% f)
        }
        a = d * if (target == "unequal") .002 else .0003
        dx = xy[, 1] + f[1] * d
        dy = xy[, 2] + f[2] * d
        dz = d + sag
        dist = sqrt(dx^2 + dy^2 + dz^2)
        w = cbind(dx, dy, dz) / dist
        # Orthonormal tangent vectors to the source cone.
        e = cbind(w[, 3], 0, -w[, 1]) / sqrt(w[, 3]^2 + w[, 1]^2)
        v = cbind(
          w[, 2] * e[, 3],
          w[, 3] * e[, 1] - w[, 1] * e[, 3],
          -w[, 2] * e[, 1]
        )
        sin2 = (a / dist)^2
        versine = sin2 / (1 + sqrt(1 - sin2))
        h = radial * versine
        ray = w *
          (1 - h) +
          (e * cos(azimuth) + v * sin(azimuth)) * sqrt(h * (2 - h))
        weight = pi *
          (l[1, 5] / 2)^2 /
          n *
          2 *
          pi *
          versine *
          (ray[, 3] - (xx * ray[, 1] + yy * ray[, 2]) / root)
        m = audit_reference(
          l,
          cbind(xy, ray[, 1:2] / ray[, 3]),
          seq_len(nrow(l)),
          3.5
        )
        s = spot(m, gap, weight)
        size = if (target == "unequal") {
          40
        } else if (base == "petzval") {
          1.6
        } else {
          .8
        }
        D = desqueeze(axis)
        pitch_display = size / 80
        pixel_area = pitch_display^2 / prod(D)
        # GenerateRay integrates uniform samples inside each pixel.
        nx = as.integer(80 * D[1])
        ny = as.integer(80 * D[2])
        ix = 1L + floor((.5 - s[, 2] / size) * nx)
        iy = 1L + floor((.5 + s[, 3] / size) * ny)
        valid = s[, 1] == 1 & ix >= 1 & ix <= nx & iy >= 1 & iy <= ny
        im = as.matrix(Matrix::sparseMatrix(
          i = iy[valid],
          j = ix[valid],
          x = s[valid, 4],
          dims = c(ny, nx)
        )) /
          pixel_area
        refsum = sum(im) * pixel_area
        if (n == 524288) {
          buffers[[target]] = im
        }
        for (mode in c("exact", "hybrid")) {
          native = rendered[[paste(target, mode, sep = "_")]]
          pix = expand.grid(y = seq_len(nrow(im)), x = seq_len(ncol(im)))
          measure = function(img) mom(cbind(1, pix$x, pix$y, as.vector(img)))
          u = measure(im)
          v = measure(native)
          record(
            "finite",
            base = base,
            axis = axis,
            target = target,
            mode = mode,
            n = n,
            reference_flux = refsum,
            rendered_flux = sum(native) * pixel_area,
            centroid_px = sqrt(sum((v[2:3] - u[2:3])^2)),
            flux_rel = abs(sum(native) / sum(im) - 1),
            cov_rel = sqrt(
              sum(((v[4:6] - u[4:6]) * c(1, 1, sqrt(2)))^2) /
                sum((u[4:6] * c(1, 1, sqrt(2)))^2)
            ),
            normalized_L1 = sum(abs(native / sum(native) - im / sum(im)))
          )
        }
      }
    }
    saveRDS(buffers, file.path(out, paste0("finite-", base, "-", axis, ".rds")))
    flush_tables()
  }
}
