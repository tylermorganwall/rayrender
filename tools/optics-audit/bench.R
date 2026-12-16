# Run from the checkout root with the audit build on R_LIBS.
library(rayrender)
library(testthat)
Rcpp::sourceCpp("tools/optics-audit/reference.cpp")
out = "tools/optics-audit/results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
work = Sys.getenv("OPTICS_AUDIT_CACHE", unset = tempdir())
dir.create(work, recursive = TRUE, showWarnings = FALSE)
focus = 2.95
gate = 40
pitch = .125
stop_diameter = 7
squeeze = 1.5
sizes = c(4096L, 16384L)
seed = 27183L
I = diag(2)
R90 = rbind(c(0, -1), c(1, 0))
frames = list(I = I, X = diag(c(-1, 1)), Y = diag(c(1, -1)), XY = -I)
turn = function(x, Q) x %*% t(Q)
rows = function(x) do.call(rbind, x)
logs = new.env()
record = function(table, ...) {
  line = data.frame(..., check.names = FALSE)
  logs[[table]][[length(logs[[table]]) + 1L]] = line
}
flush_tables = function() {
  for (k in ls(logs)) {
    write.csv(
      rows(logs[[k]]),
      file.path(out, paste0(k, ".csv")),
      row.names = FALSE
    )
  }
}
profile_path = function(base, axis) {
  file.path(work, paste(base, axis, "rrlens", sep = "."))
}
make_profile = function(base, axis) {
  file = profile_path(base, axis)
  if (!file.exists(file)) {
    camera_lens(
      base,
      film_size = gate * sqrt(2),
      focal_distance = focus,
      filename = file,
      adapter = if (axis != "none") lens_adapter_anamorphic(axis),
      ghosts = lens_ghosts(samples = 16384L)
    )
  }
  file
}
assembly = function(p, axis) {
  glass = unname(p$prescription)
  where = match(axis, c("none", "horizontal", "vertical")) - 1L
  a = rep(0, nrow(glass))
  if (where) {
    glass = rbind(
      cbind(
        c(-30, 0, 0, -45),
        c(2, 30 - 8 / 1.5, 6, 3),
        c(1.5, 1, 1.5, 1),
        c(32, 32, 43, 43)
      ),
      glass
    )
    a = c(rep(where, 4), a)
  }
  medium = ifelse(glass[, 3] == 0, 1, glass[, 3])
  cbind(
    r = glass[, 1],
    z = c(0, head(cumsum(glass[, 2]), -1)),
    ni = c(1, head(medium, -1)),
    nt = glass[, 3],
    diam = glass[, 4],
    axis = a
  )
}
visits = function(i, j, n) {
  path = c(seq_len(j), seq(j - 1, i), seq(i + 1, n))
  reflect = c(j, 2 * j - i)
  path[reflect] = -path[reflect]
  path
}
pupil = function(n, radius) {
  # Nested independent uniform samples, repeated in the eight symmetries of a disk.
  set.seed(seed)
  z = matrix(runif(n / 4), ncol = 2, byrow = TRUE)
  r = radius * sqrt(z[, 1])
  a = pi * z[, 2] / 4
  xy = cbind(r * cos(a), r * sin(a))
  rows(lapply(c(frames, lapply(frames, function(q) R90 %*% q)), function(q) {
    turn(xy, q)
  }))
}
incident = function(lens, xy, angle, distance, filmZ) {
  r = lens[1, 1]
  axis = lens[1, 6]
  xx = if (axis == 2) 0 * xy[, 1] else xy[, 1]
  yy = if (axis == 1) 0 * xy[, 2] else xy[, 2]
  root = if (r) sign(r) * sqrt(r * r - xx^2 - yy^2) else rep(1, nrow(xy))
  sag = if (r) (xx^2 + yy^2) / (r + root) else 0
  # The source plane is measured from the film. angle is an incident slope at the vertex.
  d = distance - filmZ
  uv = if (is.infinite(d)) {
    matrix(angle, nrow(xy), 2, byrow = TRUE)
  } else {
    sweep(xy, 2, angle * d, "+") / (d + sag)
  }
  cosine = (1 - if (r) (xx * uv[, 1] + yy * uv[, 2]) / root else 0) /
    sqrt(1 + rowSums(uv^2))
  falloff = if (is.infinite(d)) 1 else d^2 / ((d + sag)^2 * (1 + rowSums(uv^2)))
  list(
    input = cbind(xy, uv),
    weight = pi * (lens[1, 5] / 2)^2 / nrow(xy) * cosine * falloff
  )
}
# psf columns contain the acceptance mask, film position (mm) and ray power.
spot = function(m, rear, w, ghost = FALSE, native = FALSE) {
  if (native) {
    m = m[, c(1, 3:8, 10), drop = FALSE]
  }
  cbind(
    ok = m[, 1],
    x = m[, 2] + rear * m[, 4],
    y = m[, 3] + rear * m[, 5],
    w = m[, 1] * w * if (ghost) m[, 8] else 1
  )
}
mom = function(s) {
  a = s[s[, 1] > 0 & s[, 4] > 0, , drop = FALSE]
  if (!nrow(a)) {
    return(rep(NA_real_, 8))
  }
  w = a[, 4] / sum(a[, 4])
  mx = sum(w * a[, 2])
  my = sum(w * a[, 3])
  x = a[, 2] - mx
  y = a[, 3] - my
  vx = sum(w * x * x)
  vy = sum(w * y * y)
  cross = sum(w * x * y)
  c(
    sum(a[, 4]),
    mx,
    my,
    vx,
    vy,
    cross,
    sqrt(vx / vy),
    if (vx + vy > 0 && sqrt((vx - vy)^2 + 4 * cross^2) / (vx + vy) > .05) {
      atan2(2 * cross, vx - vy) * 90 / pi
    } else {
      NA_real_
    }
  )
}
# Bilinear rasterization in integrated power. Sparse storage retains the full
# gate including zero pixels. Matrix indices increase along optical x and y.
raster_spot = function(s, scale = c(1, 1), window = gate, step = pitch) {
  dims = as.integer(round(window * scale / step))
  a = s[
    s[, 1] > 0 & abs(s[, 2]) <= window / 2 & abs(s[, 3]) <= window / 2,
    ,
    drop = FALSE
  ]
  px = (a[, 2] / window + .5) * dims[1] - .5
  py = (a[, 3] / window + .5) * dims[2] - .5
  ix = floor(px)
  iy = floor(py)
  # Renormalize pixel footprints at the physical edge for accepted rays.
  x0 = pmax(0, pmin(dims[1] - 1, ix))
  y0 = pmax(0, pmin(dims[2] - 1, iy))
  x1 = pmax(0, pmin(dims[1] - 1, ix + 1))
  y1 = pmax(0, pmin(dims[2] - 1, iy + 1))
  x = px - ix
  y = py - iy
  w = a[, 4]
  Matrix::sparseMatrix(
    i = 1 + c(y0, y0, y1, y1),
    j = 1 + c(x0, x1, x0, x1),
    x = c(w * (1 - x) * (1 - y), w * x * (1 - y), w * (1 - x) * y, w * x * y),
    dims = rev(dims)
  )
}
warp = function(s, Q) {
  s[, 2:3] = turn(s[, 2:3, drop = FALSE], Q)
  s
}
compare = function(a, b, Q = I, step = pitch) {
  a = warp(a, Q)
  ma = mom(a)
  mb = mom(b)
  # Differences of normalized shapes on the same raster, with its finite boundaries.
  ia = raster_spot(a, step = step)
  ib = raster_spot(b, step = step)
  sa = sum(ia)
  sb = sum(ib)
  c(
    centroid_px = sqrt(sum((ma[2:3] - mb[2:3])^2)) / pitch,
    cov_rel = sqrt(sum(((ma[4:6] - mb[4:6]) * c(1, 1, sqrt(2)))^2)) /
      sqrt(sum((ma[4:6] * c(1, 1, sqrt(2)))^2)),
    flux_rel = if (is.finite(ma[1]) && is.finite(mb[1])) {
      abs(mb[1] / ma[1] - 1)
    } else {
      NA_real_
    },
    clip_fraction = mean(a[, 1] != b[, 1]),
    normalized_L1 = if (sa > 0 && sb > 0) {
      sum(abs(ia / sa - ib / sb))
    } else {
      NA_real_
    }
  )
}
summarize = function(table, key, values) {
  do.call(record, c(list(table), key, as.list(values)))
}
desqueeze = function(axis) {
  switch(
    axis,
    none = c(1, 1),
    horizontal = c(squeeze, 1),
    vertical = c(1, squeeze)
  )
}

# FocusThickLens uses a paraxial test ray sized from the actual aperture.
# Read the native shooting distance at the tested stop rather than the open-stop calibration distance.
sensor_gap = function(p, ap) {
  desc = p$prescription
  attr(desc, "polynomial_optics") = p$coefficients
  attr(
    rayrender:::audit_primary(desc, matrix(0, 1, 4), focus, ap, 0L, FALSE),
    "rear_mm"
  )
}
