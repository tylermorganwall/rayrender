# Rscript inst/extdata/petzval-portrait/ghost-bench.R [output.png] [rays per path] [petzval|anamorphic]
# A monochromatic optical bench for the catalog Petzval and an optional cylindrical adapter.
# Coordinates and distances are in mm, with +Z pointing toward the sensor.

# Trace one specified sequence. "bounce" contains visit numbers, since the same
# glass surface may transmit on one visit and reflect on another.
trace_bundle = function(lens, sensor_z, origin, direction, flux, path, bounce) {
  step = 1L
  for (visit in seq_along(path)) {
    s = lens[path[visit], ]
    flat = s$radius == 0
    if (flat) {
      t = (s$z - origin[, 3]) / direction[, 3]
    } else {
      center = c(0, 0, s$z + s$radius)
      delta = sweep(origin, 2, center)
      # A cylinder is invariant along its unpowered meridian.
      unpowered = switch(s$power_axis, x = 2L, y = 1L, both = integer())
      delta[, unpowered] = 0
      a = 1 - rowSums(direction[, unpowered, drop = FALSE]^2)
      b = rowSums(delta * direction)
      discriminant = b^2 - a * (rowSums(delta^2) - s$radius^2)
      t = (-b - sign(direction[, 3] * s$radius) * sqrt(pmax(discriminant, 0))) /
        a
      t[discriminant < 0] = -1
    }
    hit = origin + direction * t
    valid = is.finite(t) &
      t > 0 &
      rowSums(hit[, 1:2, drop = FALSE]^2) <= (s$diameter / 2)^2
    if (!any(valid)) {
      return(NULL)
    }
    origin = hit[valid, , drop = FALSE]
    direction = direction[valid, , drop = FALSE]
    flux = flux[valid]
    if (s$after == 0) {
      next
    }
    if (flat) {
      normal = matrix(rep(c(0, 0, -1), each = nrow(origin)), ncol = 3)
    } else {
      normal = sweep(origin, 2, center) / abs(s$radius)
      normal[, unpowered] = 0
    }
    cos_i = -rowSums(direction * normal)
    normal[cos_i < 0, ] = -normal[cos_i < 0, , drop = FALSE]
    cos_i = pmin(1, abs(cos_i))
    eta = if (step == 1L) s$before / s$after else s$after / s$before
    sin2_t = eta^2 * (1 - cos_i^2)
    cos_t = sqrt(pmax(0, 1 - sin2_t))
    # Unpolarized Fresnel power at an uncoated, lossless interface.
    rs = (eta * cos_i - cos_t) / (eta * cos_i + cos_t)
    rp = (eta * cos_t - cos_i) / (eta * cos_t + cos_i)
    reflectance = (rs^2 + rp^2) / 2
    reflectance[sin2_t >= 1] = 1
    if (visit %in% bounce) {
      direction = direction + normal * (2 * cos_i)
      flux = flux * reflectance
      step = -step
    } else {
      valid = sin2_t < 1
      if (!any(valid)) {
        return(NULL)
      }
      direction = (eta * direction + normal * (eta * cos_i - cos_t))[
        valid,
        ,
        drop = FALSE
      ]
      flux = (flux * (1 - reflectance))[valid]
      origin = origin[valid, , drop = FALSE]
    }
  }
  t = (sensor_z - origin[, 3]) / direction[, 3]
  valid = t > 0
  data.frame(
    x = (origin[, 1] + t * direction[, 1])[valid],
    y = (origin[, 2] + t * direction[, 2])[valid],
    flux = flux[valid]
  )
}

# Deposit ray power on a 36 by 24 mm sensor; the same bins serve every pass.
sensor_image = function(rays, nx = 300L, ny = 200L) {
  image = matrix(0, ny, nx)
  if (is.null(rays)) {
    return(image)
  }
  ix = floor((rays$x / 36 + 0.5) * nx) + 1
  iy = floor((0.5 - rays$y / 24) * ny) + 1
  keep = ix >= 1 & ix <= nx & iy >= 1 & iy <= ny
  if (!any(keep)) {
    return(image)
  }
  bins = rowsum(
    rays$flux[keep],
    iy[keep] + (ix[keep] - 1) * ny,
    reorder = FALSE
  )
  image[as.integer(rownames(bins))] = bins[, 1]
  image
}

petzval_ghost_bench = function(
  prescription,
  degrees,
  count,
  power_axis = "none"
) {
  lens = utils::read.table(
    prescription,
    col.names = c("radius", "spacing", "after", "diameter")
  )
  lens$power_axis = "both"
  if (power_axis != "none") {
    # Illustrative afocal Galilean pair. The two powered surfaces have
    # focal lengths of -60 and +90 mm with a 30 mm reduced separation.
    adapter = data.frame(
      radius = c(-30, 0, 0, -45),
      spacing = c(2, 30 - 8 / 1.5, 6, 3),
      after = c(1.5, 1, 1.5, 1),
      diameter = c(32, 32, 43, 43),
      power_axis = power_axis
    )
    lens = rbind(adapter, lens)
  }
  n = nrow(lens)
  lens$z = c(0, head(cumsum(lens$spacing), -1))
  lens$before = c(1, head(ifelse(lens$after == 0, 1, lens$after), -1))
  sensor_z = sum(lens$spacing)
  theta = degrees * pi / 180
  front = lens$diameter[1] / 2
  sag = abs(lens$radius[1]) - sqrt(lens$radius[1]^2 - front^2)
  extent = front + abs(tan(theta)) * sag
  # A deterministic equal-area disk covering the projected front surface.
  k = seq_len(count) - 0.5
  r = extent * sqrt(k / count)
  a = pi * (3 - sqrt(5)) * k
  ahead = sag + 1
  origin = cbind(r * cos(a) - ahead * tan(theta), r * sin(a), -ahead)
  direction = matrix(rep(c(sin(theta), 0, cos(theta)), each = count), ncol = 3)
  flux = rep(pi * extent^2 * cos(theta) / count, count)
  direct = sensor_image(trace_bundle(
    lens,
    sensor_z,
    origin,
    direction,
    flux,
    seq_len(n),
    integer()
  ))
  pairs = combn(which(lens$after != 0), 2)
  ghosts = 0 * direct
  for (p in seq_len(ncol(pairs))) {
    i = pairs[1, p]
    j = pairs[2, p]
    path = c(seq_len(j), seq(j - 1L, i), seq(i + 1L, n))
    rays = trace_bundle(
      lens,
      sensor_z,
      origin,
      direction,
      flux,
      path,
      c(j, 2L * j - i)
    )
    ghosts = ghosts + sensor_image(rays)
  }
  list(direct = direct, ghosts = ghosts)
}

if (sys.nframe() == 0L) {
  script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  prescription = file.path(
    dirname(normalizePath(script)),
    "..",
    "lenses",
    "petzval-85mm.lens"
  )
  args = commandArgs(trailingOnly = TRUE)
  output = if (length(args)) args[1] else "petzval-ghosts.png"
  count = if (length(args) >= 2L) as.integer(args[2]) else 262144L
  stopifnot(is.finite(count), count > 0)
  mode = if (length(args) >= 3L) {
    match.arg(args[3], c("petzval", "anamorphic"))
  } else {
    "petzval"
  }
  cylinder = mode == "anamorphic"
  angles = if (cylinder) c(6, 6, 6) else c(3, 9, 14)
  axes = if (cylinder) c("none", "x", "y") else rep("none", 3)
  shots = Map(
    function(angle, axis) petzval_ghost_bench(prescription, angle, count, axis),
    angles,
    axes
  )
  direct_peak = max(vapply(shots, function(s) max(s$direct), numeric(1)))
  ghost_peak = max(vapply(shots, function(s) max(s$ghosts), numeric(1)))
  stopifnot(
    direct_peak > 0,
    ghost_peak > 0,
    cylinder || sum(shots[[3]]$direct) == 0,
    all(vapply(shots, function(s) sum(s$ghosts) > 0, logical(1)))
  )
  grDevices::png(output, width = 1320, height = 718, res = 120)
  par(
    mar = c(0, 0, 0, 0),
    bg = "#131518",
    fg = "#F6F5F1",
    family = "sans",
    xaxs = "i",
    yaxs = "i"
  )
  plot.new()
  plot.window(xlim = c(0, 1320), ylim = c(718, 0))
  title = if (cylinder) {
    "Petzval 85 mm   /   Rotating a 1.5× cylindrical adapter"
  } else {
    "Petzval 85 mm   /   Internal reflections"
  }
  text(24, 34, title, adj = 0, cex = 1.5)
  text(
    24,
    67,
    if (cylinder) {
      "One point light held 6° off axis. The same 36 × 24 mm sensor is shown before desqueeze."
    } else {
      "One distant point light moves across a 36 × 24 mm gate. Each column uses the same source power."
    },
    adj = 0,
    cex = 0.89,
    col = "#CAD0D5"
  )
  for (i in seq_along(shots)) {
    x = 24 + (i - 1) * 431
    text(
      x,
      108,
      if (cylinder) {
        c("Bare Petzval", "Horizontal squeeze", "Vertical squeeze")[i]
      } else {
        paste0(
          angles[i],
          "°   ",
          if (sum(shots[[i]]$direct) == 0) "Outside frame" else "Inside frame"
        )
      },
      adj = 0,
      cex = 1.06
    )
    for (pass in c("direct", "ghosts")) {
      direct = pass == "direct"
      z = shots[[i]][[pass]] / if (direct) direct_peak else ghost_peak
      # Identical logarithmic display curve in all columns, one exposure per row.
      gray = log1p(120 * pmax(z, 0)) / log1p(120)
      top = if (direct) 132 else 409
      rasterImage(
        as.raster(gray),
        x,
        top + 260,
        x + 390,
        top,
        interpolate = TRUE
      )
    }
  }
  text(
    24,
    697,
    "Direct light above. Ghosts below at one boosted exposure. Uncoated glass, monochromatic light.",
    adj = 0,
    cex = .82,
    col = "#CAD0D5"
  )
  invisible(dev.off())
  print(data.frame(
    angle_deg = angles,
    adapter_axis = axes,
    direct_flux = vapply(shots, function(s) sum(s$direct), numeric(1)),
    ghost_flux = vapply(shots, function(s) sum(s$ghosts), numeric(1))
  ))
}
