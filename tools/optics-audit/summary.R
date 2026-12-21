source("tools/optics-audit/bench.R")
plates = readRDS(file.path(out, "plates-linear.rds"))
proj = read.csv(file.path(out, "projection.csv"))
for (base in c("triplet", "petzval")) {
  for (axis in c("none", "horizontal", "vertical")) {
    p = readRDS(make_profile(base, axis))
    l = assembly(p, axis)
    rear = sensor_gap(p, 7)
    O = if (axis == "vertical") R90 else I
    D = desqueeze(axis)
    for (n in c(262144L, 524288L)) {
      k = seq_len(n) - .5
      r = l[1, 5] / 2 * sqrt(k / n)
      ang = k * pi * (3 - sqrt(5))
      xy = turn(cbind(r * cos(ang), r * sin(ang)), O)
      q = numeric()
      for (target in c("near", "far")) {
        inc = incident(
          l,
          xy,
          c(0, 0),
          if (target == "near") 900 else 9000,
          rear + tail(l[, 2], 1)
        )
        m = audit_reference(l, inc$input, seq_len(nrow(l)), 3.5)
        s = spot(m, rear, inc$weight)
        raw = mom(s)
        v = mom(warp(s, diag(D)))
        q[target] = v[7]
        record(
          "convergence",
          base = base,
          axis = axis,
          n = n,
          target = target,
          flux = v[1],
          cx_px = v[2] / pitch,
          cy_px = v[3] / pitch,
          Cxx = v[4],
          Cyy = v[5],
          Cxy = v[6],
          raw_q = raw[7],
          display_q = v[7]
        )
      }
      if (n == 524288) {
        mag = proj[proj$base == base & proj$axis == axis, ]
        record(
          "six_configurations",
          base = base,
          axis = axis,
          raw_magnification = mag$raw_x_y,
          display_magnification = mag$display_x_y,
          near_display_q = q["near"],
          far_display_q = q["far"]
        )
      }
    }
    if (base == "petzval" && axis != "none") {
      stack = plates[[paste(base, axis)]]
      shapes = read.csv(file.path(out, "ghost_shapes.csv"))
      g = shapes[
        shapes$base == base &
          shapes$axis == axis &
          shapes$mode == "exact" &
          shapes$ap == 19.7 &
          shapes$pair == 3,
      ]
      stopifnot(nrow(g) == 1)
      # Fit a straight ridge to the brightest transverse pixel in each longitudinal slice.
      # Identical +-0.75 mm transverse / +-5 mm longitudinal window in the rotated frames.
      for (channel in c("flare_display", "pair3_display")) {
        im = as.matrix(stack[[channel]])
        if (axis == "horizontal") {
          im = t(im)
        }
        center = if (axis == "horizontal") c(g$cy, g$cx) else c(g$cx, g$cy)
        x = (seq_len(ncol(im)) - (ncol(im) + 1) / 2) * pitch
        y = (seq_len(nrow(im)) - (nrow(im) + 1) / 2) * pitch
        ix = which(abs(x - center[1]) < .75)
        iy = which(abs(y - center[2]) < 5)
        strip = im[iy, ix, drop = FALSE]
        peak = max.col(strip, ties.method = "first")
        weight = apply(strip, 1, max) - apply(strip, 1, median)
        good = weight > .1 * max(weight)
        slope = coef(lm(
          x[ix[peak[good]]] ~ y[iy[good]],
          weights = weight[good]
        ))[2]
        theta = if (axis == "horizontal") {
          atan(slope) * 180 / pi
        } else {
          atan2(1, slope) * 180 / pi
        }
        record(
          "streak",
          axis = axis,
          component = channel,
          slices = sum(good),
          ridge_deg = theta %% 180
        )
      }
    }
    maps = readRDS(file.path(out, paste0("direct-", base, "-", axis, ".rds")))
    for (target in c("near", "far", "unequal")) {
      raw = maps[[paste0(target, "_raw")]]
      display = maps[[paste0(target, "_display")]]
      record(
        "display_flux",
        base = base,
        axis = axis,
        target = target,
        relative = abs(sum(as.matrix(raw)) / sum(as.matrix(display)) - 1)
      )
    }
    im = readRDS(file.path(out, paste0("render-", base, "-", axis, ".rds")))
    for (ap in c(7, if (base == "petzval") 19.7)) {
      exact = im[[paste("disk_ghost", ap, "exact", sep = "_")]]
      hybrid = im[[paste("disk_ghost", ap, "hybrid", sep = "_")]]
      bands = apply(exact, 3, sum)
      record(
        "disk_rgb",
        base = base,
        axis = axis,
        ap = ap,
        R = bands[1] / bands[2],
        G = 1,
        B = bands[3] / bands[2],
        normalized_L1 = sum(abs(exact / sum(exact) - hybrid / sum(hybrid))),
        flux_rel = abs(sum(hybrid) / sum(exact) - 1)
      )
    }
  }
}
flush_tables()
