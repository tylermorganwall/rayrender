# From the repository root: Rscript --vanilla tools/optics-audit/group-order.R
source("tools/optics-audit/bench.R")
profile = list(
  prescription = as.matrix(read.table(
    "inst/extdata/petzval-portrait/petzval-85mm.lens"
  ))
)
front = assembly(profile, "vertical")
adapter = front[1:4, , drop = FALSE]
objective = front[-(1:4), , drop = FALSE]
objective[, "z"] = objective[, "z"] - objective[1, "z"]
adapter[, "z"] = adapter[, "z"] + tail(objective[, "z"], 1) + 3
mounts = list(front = front, rear = rbind(objective, adapter))
stopifnot(all.equal(tail(front[, "z"], 1), tail(mounts$rear[, "z"], 1)))
ap = 19.7
# Native Petzval sensor_gap(profile, 19.7), from the 2.95 m portrait camera.
# Retain the actual original camera position without requiring its private probe.
film = 52.380298614501953
film_z = film + tail(front[, "z"], 1)
D = desqueeze("vertical")
targets = rbind(
  near = c(0, 0, 900),
  subject = c(0, 0, 2950),
  far = c(0, 0, 9000),
  dx = c(.002, 0, 2950),
  dy = c(0, .002, 2950)
)
# Use the original camera pose and the center of the cool practical.
eye = c(.1, 1.52, 3)
look = c(.1, 1.41, 0)
forward = (look - eye) / sqrt(sum((look - eye)^2))
basis = cbind(c(-1, 0, 0), c(0, -forward[3], forward[2]), forward)
t = (9 - .5) / 25
center = c(
  -1.8 + 3.7 * t,
  2.45 - .30 * t - 4 * .44 * t * (1 - t) - .032,
  -2.2 - .4 * t
)
cool = as.numeric((center - eye) %*% basis) * 1000
targets = rbind(targets, cool = c(-cool[1:2] / (cool[3] - film_z), cool[3]))
images = list()
for (mount in names(mounts)) {
  l = mounts[[mount]]
  for (n in c(65536L, 262144L)) {
    # Equal-area spiral in an octant with matched reflections. The sampled disk
    # is the actual first surface of each system, so weight by its own area.
    k = seq_len(n / 8) - .5
    r = l[1, "diam"] / 2 * sqrt(k / (n / 8))
    phi = ((k * (3 - sqrt(5)) / 2) %% 1) * pi / 4
    subdisk = cbind(r * cos(phi), r * sin(phi))
    xy = rows(lapply(
      c(frames, lapply(frames, function(q) R90 %*% q)),
      function(q) turn(subdisk, q)
    ))
    shoot = function(target) {
      inc = incident(l, xy, target[1:2], target[3], film_z)
      m = audit_reference(l, inc$input, seq_len(nrow(l)), ap / 2)
      ray = m[, 1:5, drop = FALSE]
      list(ray = ray, w = inc$weight)
    }
    subject = shoot(targets["subject", ])
    live = subject$ray[, 1] == 1
    b = subject$ray[live, 2:3, drop = FALSE]
    d = subject$ray[live, 4:5, drop = FALSE]
    w = subject$w[live] / sum(subject$w[live])
    b = sweep(b, 2, colSums(b * w))
    d = sweep(d, 2, colSums(d * w))
    wd2 = colSums(d * d * w)
    wdb = colSums(d * b * w)
    # C(z) is exactly quadratic after the last glass. Minimize trace(C) with
    # one physical sensor, then minimize each meridian separately.
    best = -sum(wdb) / sum(wd2)
    best_xy = -wdb / wd2
    gaps = c(fixed = film, refocused = best)
    record(
      "group-order-focus",
      mount = mount,
      n = n,
      x_best_mm = best_xy[1],
      y_best_mm = best_xy[2],
      best_rms_mm = best,
      original_gap_mm = film
    )
    stopifnot(
      all(is.finite(c(best_xy, best))),
      best > min(best_xy),
      best < max(best_xy)
    )
    mag = list()
    for (target in rownames(targets)) {
      rays = if (target == "subject") subject else shoot(targets[target, ])
      for (state in names(gaps)) {
        gap = gaps[[state]]
        m = rays$ray
        s = cbind(
          m[, 1],
          m[, 2] + gap * m[, 4],
          m[, 3] + gap * m[, 5],
          m[, 1] * rays$w
        )
        raw = mom(s)
        display = mom(warp(s, diag(D)))
        if (target %in% c("dx", "dy")) {
          kaxis = if (target == "dx") 2L else 3L
          mag[[state]][target] = raw[kaxis] / .002
          next
        }
        record(
          "group-order",
          mount = mount,
          state = state,
          n = n,
          target = target,
          raw_q = raw[7],
          display_q = display[7],
          display_angle = display[8],
          flux = raw[1],
          raw_rms_radius_mm = sqrt(raw[4] + raw[5]),
          display_sigma_x_mm = sqrt(display[4]),
          display_sigma_y_mm = sqrt(display[5]),
          cx_mm = display[2],
          cy_mm = display[3]
        )
        if (n == 262144L && target %in% c("subject", "far", "cool")) {
          s[, 2] = s[, 2] - raw[2]
          s[, 3] = s[, 3] - raw[3]
          images[[paste(mount, state, target)]] = raster_spot(
            s,
            D,
            window = 16,
            step = .025
          )
        }
      }
    }
    for (state in names(gaps)) {
      g = mag[[state]]
      record(
        "group-order-projection",
        mount = mount,
        state = state,
        n = n,
        mx = g["dx"],
        my = g["dy"],
        raw_x_y = g["dx"] / g["dy"],
        display_x_y = g["dx"] / g["dy"] / 1.5
      )
    }
    if (n != 262144L) {
      next
    }
    # Compare physical surface identities, independent of their new row numbers.
    inside = if (mount == "front") c(2L, 3L) else nrow(objective) + c(2L, 3L)
    glass = which(l[, "nt"] > 0)
    pairs = combn(glass, 2)
    inc = incident(l, xy, c(.1041, .0523), Inf, film_z)
    for (j in seq_len(ncol(pairs))) {
      ij = pairs[, j]
      m = audit_reference(l, inc$input, visits(ij[1], ij[2], nrow(l)), ap / 2)
      for (state in names(gaps)) {
        s = spot(m, gaps[[state]], inc$weight, ghost = TRUE)
        im = raster_spot(s, D)
        key = paste(mount, state, "flare")
        images[[key]] = if (is.null(images[[key]])) im else images[[key]] + im
        inside_gate = s[, 1] > 0 &
          abs(s[, 2]) <= gate / 2 &
          abs(s[, 3]) <= gate / 2
        stat = mom(warp(s[inside_gate, , drop = FALSE], diag(D)))
        same = all(inside == ij)
        if (same) {
          images[[paste(mount, state, "pair")]] = im
        }
        record(
          "group-order-ghosts",
          mount = mount,
          state = state,
          i = ij[1],
          j = ij[2],
          adapter_inner_planes = same,
          gate_flux = sum(as.matrix(im)),
          q = stat[7],
          angle = stat[8],
          cx_mm = stat[2],
          cy_mm = stat[3]
        )
      }
    }
    stopifnot(sum(colSums(pairs == inside) == 2) == 1)
  }
}
flush_tables()
saveRDS(images, file.path(out, "group-order-linear.rds"))

# Viewing copy with one physical display scale per column and equal exposure
# within the direct and reflected panels, before any viewer rescaling.
library(grid)
panels = list()
states = c("front fixed", "rear fixed", "rear refocused")
components = c("subject", "cool", "flare", "pair")
for (state in states) {
  for (component in components) {
    key = paste(state, component)
    z = as.matrix(images[[key]])
    is_direct = component %in% c("subject", "cool")
    # Center the point images on their own centroids. Ghosts retain their
    # sensor coordinates and use black margins beyond the physical gate.
    side = 480L
    ys = seq_len(side) + floor((nrow(z) - side) / 2)
    xs = seq_len(side) + floor((ncol(z) - side) / 2)
    good_y = ys >= 1 & ys <= nrow(z)
    good_x = xs >= 1 & xs <= ncol(z)
    panel = matrix(0, side, side)
    panel[good_y, good_x] = z[ys[good_y], xs[good_x], drop = FALSE]
    if (is_direct) {
      stopifnot(sum(panel) / sum(z) > .999)
    }
    panels[[key]] = panel
  }
}
direct = grepl("subject|cool", names(panels))
peaks = c(
  direct = max(vapply(panels[direct], max, numeric(1))),
  ghost = max(vapply(panels[!direct], max, numeric(1)))
)
jpeg(
  file.path(out, "group-order.jpg"),
  width = 1430,
  height = 985,
  res = 120,
  quality = 94
)
grid.newpage()
label = function(
  s,
  x,
  y,
  size,
  bold = FALSE,
  just = "centre",
  col = "#243340"
) {
  grid.text(
    s,
    x = x,
    y = y,
    just = just,
    gp = gpar(
      fontsize = size,
      col = col,
      fontface = if (bold) "bold" else "plain"
    )
  )
}
label(
  "Moving the vertical converter behind the Petzval",
  .023,
  .965,
  21,
  TRUE,
  "left"
)
label(
  "19.7 mm stop   /   1.5× vertical display stretch in every panel   /   surface-by-surface trace",
  .023,
  .922,
  12,
  FALSE,
  "left"
)
x = c(.255, .457, .659, .86)
y = c(.702, .44, .178)
titles = c(
  "Subject at 2.95 m",
  "Garland point at 5.32 m",
  "All 55 ghost paths",
  "Adapter inner reflections"
)
for (j in seq_along(titles)) {
  label(titles[j], x[j], .863, 12, TRUE)
}
for (i in seq_along(states)) {
  label(
    c("Front converter", "Rear converter", "Rear converter")[i],
    .023,
    y[i] + .022,
    12,
    TRUE,
    "left"
  )
  label(
    c("Current sensor", "Same sensor", "Refocused sensor")[i],
    .023,
    y[i] - .009,
    10,
    FALSE,
    "left"
  )
  for (j in seq_along(components)) {
    panel = panels[[paste(states[i], components[j])]]
    peak = if (j <= 2) peaks["direct"] else peaks["ghost"]
    gain = if (j <= 2) 5500 else 120
    level = asinh(gain * panel / peak) / asinh(gain)
    intensity = as.raster(matrix(
      gray(pmax(0, pmin(1, level))),
      nrow = nrow(panel)
    ))
    grid.raster(
      intensity[nrow(panel):1, , drop = FALSE],
      x = x[j],
      y = y[i],
      width = unit(226 / 120, "in"),
      height = unit(226 / 120, "in"),
      interpolate = FALSE
    )
  }
}
label(
  "Direct panels span 12 mm around the point image. Ghost panels span 60 mm around the optical axis. Each pair of columns shares an intensity scale.",
  .023,
  .028,
  10,
  FALSE,
  "left"
)
dev.off()
