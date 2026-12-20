# Regenerate the optical plates from the checkout root. The vignette uses the saved PNGs.
library(rayrender)
source("vignettes/scripts/portrait-attachments.R", local = TRUE)
include = normalizePath("src/core")
withr::with_envvar(
  c(
    PKG_CPPFLAGS = paste(
      Sys.getenv("PKG_CPPFLAGS"),
      paste0("-I", shQuote(include))
    )
  ),
  Rcpp::sourceCpp("vignettes/scripts/schematic-samples.cpp")
)
out = "vignettes/figures/lens-schematics"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ink = "#233936"
muted = "#49635C"
paper = "#F7F7F1"
glass = "#B6DBD5"
edge = "#25685F"
ray = "#BD602C"
green = "#4B897C"
#' @param id Output image basename.
#' @param width Default `480`. Plate width in plotting coordinates.
#' @param height Default `267`. Plate height in plotting coordinates.
#' @return An open graphics device at double the plotting resolution.
#' @keywords internal
start_plate = function(id, width = 480, height = 267) {
  grDevices::png(
    file.path(out, paste0(id, ".png")),
    width = 2 * width,
    height = 2 * height,
    res = 144,
    bg = paper
  )
  par(
    mar = rep(0, 4),
    xaxs = "i",
    yaxs = "i",
    family = "sans",
    lend = "round",
    fg = ink
  )
  plot.new()
  plot.window(c(0, width), c(0, height))
}
#' @param x,y Label position in plate coordinates.
#' @param s Label text.
#' @param size Default `1`. Relative text size.
#' @param bold Default `FALSE`. Use the bold font face.
#' @param col Default `ink`. Text colour.
#' @param adj Default `0`. Horizontal alignment from left to right.
#' @return Draws text on the open plate.
#' @keywords internal
label = function(x, y, s, size = 1, bold = FALSE, col = ink, adj = 0) {
  text(
    x,
    y,
    s,
    adj = c(adj, .5),
    cex = size,
    col = col,
    font = if (bold) 2 else 1
  )
}
#' @param r Signed surface radius in mm. Zero selects a plane.
#' @param h Signed meridional height in mm.
#' @return Axial offset from the surface vertex in mm.
#' @keywords internal
sag = function(r, h) {
  if (r == 0) {
    return(0 * h)
  }
  h^2 / (r + sign(r) * sqrt(pmax(0, r^2 - h^2)))
}
#' @param split Split-field descriptor in mm and diopters.
#' @return A split diopter in the same field order as the other ideal plates.
#' @keywords internal
split_plate = function(split) {
  c(
    kind = 1,
    split[c("power", "angle", "offset")],
    size = 0,
    distance = split[["distance"]],
    magnification = 1,
    deviation = 0,
    facets = 0
  )
}
# Trace a meridional collimated ray from the scene through the full-open prescription.
#' @param lens Four-column prescription in scene-to-sensor order.
#' @param z Axial surface vertices in mm.
#' @param start Incident ray's axial position in mm.
#' @param height Incident ray's meridional height in mm.
#' @param sensor Paraxial infinity-focus film position in mm.
#' @param plate Default `NULL`. Ideal front attachment settings.
#' @param angle Default `0`. Section angle in degrees from positive x.
#' @param slope Default `0`. Incident height change per axial mm.
#' @param facet Default `0`. Axial rise per mm of the selected entrance facet.
#' @return A matrix of axial coordinates and heights, or NULL for a blocked ray.
#' @keywords internal
trace_fan = function(
  lens,
  z,
  start,
  height,
  sensor,
  plate = NULL,
  angle = 0,
  slope = 0,
  facet = 0
) {
  pos = c(start, height)
  path = matrix(pos, ncol = 2)
  n = 1
  if (!is.null(plate)) {
    plane = -plate[["distance"]]
    h = height + slope * (plane - start)
    hit = diagram_plate(plate, angle, h, slope)
    pos = c(plane, hit[1])
    slope = hit[2]
    path = rbind(path, c(plane, h), pos)
  }
  d = c(1, slope) / sqrt(1 + slope^2)
  for (i in seq_len(nrow(lens))) {
    r = lens[i, 1]
    if (i == 1 && facet != 0) {
      t = (z[i] + facet * pos[2] - pos[1]) / (d[1] - facet * d[2])
      normal = c(-1, facet) / sqrt(1 + facet^2)
    } else if (r == 0) {
      t = (z[i] - pos[1]) / d[1]
      normal = c(-1, 0)
    } else {
      center = c(z[i] + r, 0)
      q = pos - center
      b = sum(q * d)
      disc = b^2 - sum(q^2) + r^2
      if (disc < 0) {
        return(NULL)
      }
      t = -b - sign(r) * sqrt(disc)
      normal = (pos + t * d - center) / abs(r)
    }
    pos = pos + t * d
    if (t < -1e-6 || abs(pos[2]) > lens[i, 4] / 2) {
      return(NULL)
    }
    path = rbind(path, pos)
    next_n = lens[i, 3]
    if (next_n == 0) {
      next
    }
    if (sum(normal * d) > 0) {
      normal = -normal
    }
    ci = -sum(normal * d)
    eta = n / next_n
    ct2 = 1 - eta^2 * (1 - ci^2)
    if (ct2 <= 0) {
      return(NULL)
    }
    d = eta * d + (eta * ci - sqrt(ct2)) * normal
    n = next_n
  }
  rbind(path, pos + (sensor - pos[1]) / d[1] * d)
}
#' @param id Lens identifier from camera_lenses_available().
#' @param profile Loaded glass profile with its prescription and paraxial optics.
#' @param film Film diagonal in mm at unit camera scale.
#' @return Writes the lens section to a PNG.
#' @keywords internal
glass_plate = function(id, profile, film) {
  lens = profile$prescription
  z = c(0, head(cumsum(lens[, 2]), -1))
  sensor = tail(z, 1) + profile$optics[["back_focus"]]
  split = profile$split_diopter
  if (!is.null(split)) {
    split = split_plate(split)
  }
  start = if (is.null(split)) {
    -max(7, .12 * sensor)
  } else {
    -split[["distance"]] - 15
  }
  # Include the full rims, including the sag of negative front surfaces.
  start = min(start, sag(lens[1, 1], lens[1, 4] / 2) - 3)
  h = max(lens[, 4] / 2, film / 2)
  k = min(421 / (sensor - start), 130 / (2 * h))
  X = function(v) 240 + k * (v - (sensor + start) / 2)
  Y = function(v) 133 + k * v
  start_plate(paste0("lens-", id))
  on.exit(grDevices::dev.off())
  label(18, 243, "Glass prescription", 1.22, TRUE)
  label(462, 243, "Scene to sensor", .86, col = muted, adj = 1)
  segments(18, Y(0), 462, Y(0), col = "#9DAEA6", lty = 3)
  curves = lapply(seq_along(z), function(i) {
    y = seq(-lens[i, 4] / 2, lens[i, 4] / 2, length.out = 111)
    cbind(X(z[i] + sag(lens[i, 1], y)), Y(y))
  })
  for (i in which(lens[, 3] > 1)) {
    polygon(
      rbind(curves[[i]], curves[[i + 1]][nrow(curves[[i + 1]]):1, ]),
      col = glass,
      border = edge,
      lwd = 1.15
    )
  }
  for (i in which(lens[, 3] == 0)) {
    rim = lens[i, 4] / 2
    segments(
      X(z[i]),
      Y(c(-h * 1.05, rim)),
      X(z[i]),
      Y(c(-rim, h * 1.05)),
      lwd = 3,
      col = ink
    )
  }
  if (!is.null(split)) {
    segments(
      X(-split[["distance"]]),
      Y(split[["offset"]]),
      X(-split[["distance"]]),
      Y(h),
      col = green,
      lwd = 3,
      lty = 2
    )
  }
  segments(
    X(sensor),
    Y(-film / 2),
    X(sensor),
    Y(film / 2),
    col = "#57536F",
    lwd = 2.4
  )
  # Select symmetric incident heights within the actual transmitted aperture.
  heights = seq(0, lens[1, 4] / 2, length.out = 81)
  paths = lapply(heights, function(y) {
    trace_fan(lens, z, start, y, sensor, split)
  })
  good = which(lengths(paths) > 0)
  stopifnot(length(good) > 2)
  for (i in unique(round(seq(1, length(good) * .89, length.out = 4)))[-1]) {
    for (sign in c(-1, 1)) {
      p = trace_fan(lens, z, start, sign * heights[good[i]], sensor, split)
      if (!is.null(p)) lines(X(p[, 1]), Y(p[, 2]), col = ray, lwd = 1.12)
    }
  }
  units = c(1, 2, 5, 10, 20, 50, 100)
  bar = max(units[units * k <= 85])
  segments(20, 43, 20 + bar * k, 43, lwd = 1.7)
  segments(c(20, 20 + bar * k), 40, c(20, 20 + bar * k), 46, lwd = 1.3)
  label(20, 23, sprintf("%g mm", bar), .78)
  note = if (is.null(split)) {
    sprintf(
      "%d glass elements  ·  iris Ø %g mm",
      sum(lens[, 3] > 1),
      signif(lens[lens[, 3] == 0, 4], 3)
    )
  } else {
    sprintf(
      "Split field  ·  %+.2f D at %g mm",
      split[["power"]],
      split[["distance"]]
    )
  }
  label(461, 30, note, .88, col = muted, adj = 1)
}
# Deposit native rays on a uniform grid. Preserve Cartesian handedness in raster rows.
#' @param x,y Physical ray coordinates in mm.
#' @param weights Throughput of the samples.
#' @param half Half-width of the displayed square in mm.
#' @param cx,cy Tile centre in plate coordinates.
#' @return Adds a square-root density map to the open plate.
#' @keywords internal
density_tile = function(x, y, weights, half, cx, cy) {
  n = 128
  ix = floor((x / half + 1) * n / 2)
  iy = floor((y / half + 1) * n / 2)
  ok = ix >= 0 & ix < n & iy >= 0 & iy < n
  sums = rowsum(weights[ok], ix[ok] + n * iy[ok], reorder = FALSE)
  pixels = numeric(n * n)
  pixels[as.integer(rownames(sums)) + 1] = as.numeric(sums)
  limit = unname(quantile(pixels[pixels > 0], .995))
  palette = grDevices::colorRampPalette(c(
    "#E4EBE3",
    "#A3C6B8",
    "#528D7F",
    "#12574F"
  ))(128)
  colors = matrix(palette[1 + round(127 * pmin(1, sqrt(pixels / limit)))], n, n)
  rasterImage(
    as.raster(t(colors[, n:1])),
    cx - 65,
    cy - 65,
    cx + 65,
    cy + 65,
    interpolate = FALSE
  )
}
#' @param s One analytic lens row from the catalog.
#' @param p Loaded analytic pupil profile.
#' @return Writes the pupil and ray-footprint diagram to a PNG.
#' @keywords internal
pupil_plate = function(s, p) {
  start_plate(paste0("lens-", s$lens))
  on.exit(grDevices::dev.off())
  label(18, 243, "Analytic pupil", 1.22, TRUE)
  settings = p$pupil
  # Show the nonzero field, aberration and movement controls from this preset.
  keys = c(
    "tilt_x",
    "tilt_y",
    "shift_x",
    "shift_y",
    "swirl",
    "vignette",
    "curvature",
    "spherical",
    "obstruction",
    "apodization"
  )
  values = settings[keys][settings[keys] != 0]
  tags = paste(
    chartr("_", " ", names(values)),
    format(as.numeric(values), trim = TRUE)
  )
  if (settings[["squeeze"]] != 1) {
    tags = sprintf("%g× squeeze", settings[["squeeze"]])
  }
  label(
    462,
    243,
    if (length(values) || settings[["squeeze"]] != 1) {
      paste(tags, collapse = "  ·  ")
    } else {
      "Full aperture"
    },
    .82,
    col = muted,
    adj = 1
  )
  movement = any(settings[c("tilt_x", "tilt_y")] != 0)
  first_title = "Central pupil"
  first_detail = NULL
  centers = c(82, 240, 398)
  for (i in 1:2) {
    samples = diagram_pupil_samples(
      p$pupil,
      s$focal_length,
      s$aperture,
      s$film_size,
      c(0, .70)[i],
      160000L
    )
    samples = samples[samples[, 5] > 0, , drop = FALSE]
    half = s$aperture * .54 + max(abs(p$pupil[c("shift_x", "shift_y")]))
    if (i == 1 && movement) {
      axis = if (settings[["tilt_y"]] != 0) "y" else "x"
      angle = settings[[paste0("tilt_", axis)]] * pi / 180
      rise = settings[[paste0("shift_", axis)]]
      f = s$focal_length
      spacing = 2 * f / (1 + sqrt(1 - 4 * f / 3000))
      k = min(99 / spacing, 118 / max(s$film_size, s$aperture))
      z = centers[i] - k * spacing / 2
      h = c(-1, 1) * s$aperture / 2
      segments(18, 137, 145, 137, lty = 3, col = muted)
      segments(
        z,
        137 - k * s$film_size / 2,
        z,
        137 + k * s$film_size / 2,
        col = "#57536F",
        lwd = 2
      )
      segments(z + k * spacing, 81, z + k * spacing, 193, col = muted, lty = 2)
      lines(
        z + k * (spacing - h * sin(angle)),
        137 + k * (rise + h * cos(angle)),
        col = edge,
        lwd = 3
      )
      points(z + k * spacing, 137 + k * rise, pch = 16, col = ray, cex = .7)
      first_title = paste0(axis, "–z section")
      first_detail = sprintf("Tilt %g°  ·  shift %g mm", angle * 180 / pi, rise)
      next
    }
    density_tile(
      samples[, 1],
      samples[, 2],
      samples[, 5],
      half,
      centers[i],
      137
    )
  }
  x = samples[, 3] - weighted.mean(samples[, 3], samples[, 5])
  y = samples[, 4] - weighted.mean(samples[, 4], samples[, 5])
  spot_half = max(abs(c(x, y))) * 1.05
  density_tile(x, y, samples[, 5], spot_half, centers[3], 137)
  for (i in 1:3) {
    label(
      centers[i],
      54,
      c(first_title, "Off-axis pupil", "Off-axis spot")[i],
      .98,
      TRUE,
      adj = .5
    )
  }
  label(
    82,
    32,
    if (movement) first_detail else sprintf("%.1f mm wide", 2 * half),
    .79,
    col = muted,
    adj = .5
  )
  label(240, 32, "70% field radius", .79, col = muted, adj = .5)
  label(
    398,
    32,
    sprintf("%.1f mm wide", 2 * spot_half),
    .79,
    col = muted,
    adj = .5
  )
}
# Front view in attachment coordinates, x to the right and y up.
#' @param cx,cy Front-view centre in plate coordinates.
#' @param half Half-width of the displayed field in mm.
#' @param kind Adapter geometry or optical action.
#' @param a Direction of the powered meridian or first facet in radians.
#' @param width Default `0`. Strip width or central-hole diameter in mm.
#' @param offset Default `0`. Distance from the centre to the cut or strip midline in mm.
#' @param facets Default `0`. Number of wedge sectors.
#' @param finite Default `FALSE`. Draw a finite circular clear aperture.
#' @return Adds the front view and ray-deflection directions to the open plate.
#' @keywords internal
face_tile = function(
  cx,
  cy,
  half,
  kind,
  a,
  width = 0,
  offset = 0,
  facets = 0,
  finite = FALSE
) {
  v = seq(-half, half, length.out = 230)
  x = matrix(rep(v, times = length(v)), length(v))
  y = t(x)
  u = cos(a) * x + sin(a) * y - offset
  fills = c("#CEDED5", "#A6C9BC", "#87B7A6", "#B7D3C7", "#98C1B4")
  colors = matrix(glass, length(v), length(v))
  if (kind == "split") {
    colors[u < 0] = "#F1F1E9"
  }
  if (kind == "strip") {
    colors[abs(u) > width / 2] = "#F1F1E9"
  }
  if (kind == "halo") {
    colors[x^2 + y^2 < (width / 2)^2] = "#F1F1E9"
  }
  if (facets > 0) {
    sector = 2 * pi / facets
    region = floor((atan2(y, x) - a) / sector + .5) %% facets
    colors[] = fills[1 + region %% length(fills)]
  }
  if (finite) {
    colors[x * x + y * y > half^2] = paper
  }
  rasterImage(
    as.raster(t(colors[, ncol(colors):1])),
    cx - 71,
    cy - 71,
    cx + 71,
    cy + 71
  )
  if (finite) {
    symbols(cx, cy, circles = 71, inches = FALSE, add = TRUE, fg = edge)
  } else {
    rect(cx - 71, cy - 71, cx + 71, cy + 71, border = "#9EB5A7")
  }
  # Arrow lengths are illustrative. Directions match film-to-scene deflections.
  if (facets > 0) {
    for (j in 0:(facets - 1)) {
      theta = a + 2 * pi * j / facets
      b = theta + pi / facets
      extent = if (finite) 71 else 71 / max(abs(c(cos(b), sin(b))))
      segments(cx, cy, cx + extent * cos(b), cy + extent * sin(b), col = edge)
      if (!finite) {
        arrows(
          cx + 54 * cos(theta),
          cy + 54 * sin(theta),
          cx + 31 * cos(theta),
          cy + 31 * sin(theta),
          length = .072,
          col = ray,
          lwd = 1.5
        )
      }
    }
  } else if (kind %in% c("cylinder", "meridian")) {
    arrows(
      cx - 47 * cos(a),
      cy - 47 * sin(a),
      cx + 47 * cos(a),
      cy + 47 * sin(a),
      code = 3,
      length = .08,
      col = ray,
      lwd = 2
    )
  } else if (!finite) {
    for (i in c(-26, 0, 26)) {
      for (j in c(-26, 0, 26)) {
        dist = cos(a) * i + sin(a) * j - offset
        if (
          kind == "split" &&
            dist < 0 ||
            kind == "strip" && abs(dist) > width / 2 ||
            kind == "halo" && i^2 + j^2 < (width / 2)^2
        ) {
          next
        }
        dx = i - offset * cos(a)
        dy = j - offset * sin(a)
        magnitude = sqrt(dx^2 + dy^2)
        if (magnitude > 0) {
          arrows(
            cx + i * 71 / half,
            cy + j * 71 / half,
            cx + i * 71 / half - 12 * dx / magnitude,
            cy + j * 71 / half - 12 * dy / magnitude,
            length = .06,
            col = ray,
            lwd = 1.4
          )
        }
      }
    }
  }
}
#' @param id Portrait attachment identifier.
#' @param descriptor The attachment object used in the render.
#' @return Writes a front view, side section or afocal ray-transfer diagram to a PNG.
#' @keywords internal
adapter_plate = function(id, descriptor) {
  start_plate(paste0("adapter-", id))
  on.exit(grDevices::dev.off())
  optic = descriptor$front_optic
  split = descriptor$split_diopter
  physical = !is.null(descriptor$front_glass) ||
    !is.null(descriptor$adapter_axis)
  if (physical) {
    g = descriptor$front_glass
    cylinder = !is.null(descriptor$adapter_axis)
    if (cylinder) {
      section = cylindrical_surfaces(
        if (is.null(descriptor$adapter_squeeze)) {
          1.5
        } else {
          descriptor$adapter_squeeze
        }
      )
      powered = if (descriptor$adapter_axis == 1) "x" else "y"
      kind = "meridian"
      angle = if (powered == "x") 0 else pi / 2
      facets = 0
      label_text = paste0(powered, "–z section  ·  powered meridian")
    } else {
      section = rbind(
        c(g["front"], g["thickness"], g["ior"], g["diameter"]),
        c(g["back"], g["gap"], 1, g["diameter"])
      )
      kind = "glass"
      facets = g[["facets"]]
      angle = g[["angle"]] * pi / 180
      label_text = "x–z section  ·  scene to objective"
    }
    label(18, 243, "Glass attachment", 1.22, TRUE)
    face_tile(
      96,
      141,
      section[1, 4] / 2,
      kind,
      angle,
      facets = facets,
      finite = TRUE
    )
    label(
      96,
      46,
      sprintf("Front face  ·  Ø %g mm", section[1, 4]),
      .88,
      adj = .5
    )
    z = c(0, head(cumsum(section[, 2]), -1))
    end = sum(section[, 2])
    X = function(axial) 328 + k * (axial - end / 2)
    k = min(169 / (end + 12), 132 / max(section[, 4]))
    sections = lapply(seq_along(z), function(i) {
      h = seq(-section[i, 4] / 2, section[i, 4] / 2, length.out = 111)
      dz = sag(section[i, 1], h)
      if (!cylinder && facets > 0 && i == 1) {
        # The entrance height is the maximum over the facet planes.
        dz = apply(
          outer(h, cos(angle + 2 * pi * (seq_len(facets) - 1) / facets), "*"),
          1,
          max
        ) *
          tan(g[["face_angle"]] * pi / 180)
      }
      cbind(X(z[i] + dz), 141 + k * h)
    })
    segments(214, 141, 459, 141, lty = 3, col = muted)
    for (i in which(section[, 3] > 1)) {
      polygon(
        rbind(sections[[i]], sections[[i + 1]][nrow(sections[[i + 1]]):1, ]),
        col = glass,
        border = edge,
        lwd = 1.6
      )
    }
    segments(X(end), 73, X(end), 209, lty = 2, col = muted)
    label(328, 46, label_text, .87, adj = .5)
    label(
      328,
      24,
      sprintf("Dashed line at objective  ·  %g mm gap", tail(section[, 2], 1)),
      .77,
      col = muted,
      adj = .5
    )
    return(invisible(NULL))
  }
  kind = if (!is.null(split)) {
    "split"
  } else {
    c("closeup", "cylinder", "strip", "halo", "afocal", "prism")[
      optic[["kind"]] - 1
    ]
  }
  p = if (is.null(split)) optic else split
  if (kind == "afocal") {
    m = p[["magnification"]]
    label(18, 243, "Afocal transfer", 1.22, TRUE)
    label(462, 243, "Objective to scene", .86, col = muted, adj = 1)
    segments(35, 130, 449, 130, lty = 3, col = muted)
    segments(220, 50, 220, 210, lty = 2, col = edge, lwd = 1.5)
    for (j in c(-1, 1)) {
      lines(c(55, 220), 130 + j * c(11, 32), col = ray, lwd = 2)
      segments(220, 130 + j * 32, 220, 130 + j * m * 32, col = ray, lwd = 2)
      arrows(
        220,
        130 + j * m * 32,
        436,
        130 + j * (m * 32 + 216 * (32 - 11) / 165 / m),
        length = .07,
        col = ray,
        lwd = 2
      )
    }
    label(100, 31, sprintf("Ray height × %g", m), 1, TRUE, adj = .5)
    label(350, 31, sprintf("Ray slope ÷ %g", m), 1, TRUE, adj = .5)
    return(invisible(NULL))
  }
  details = switch(
    kind,
    split = c("Powered half-plane", sprintf("Cut at x = %g mm", p[["offset"]])),
    closeup = c("Full powered field", "Rays bend toward the centre"),
    cylinder = c(
      "One powered meridian",
      sprintf("Power at %g° from +x", p[["angle"]])
    ),
    strip = c(
      "Powered strip",
      sprintf("%g mm wide  ·  normal at %g°", p[["size"]], p[["angle"]])
    ),
    halo = c("Powered outer field", sprintf("Clear hole Ø %g mm", p[["size"]])),
    prism = c(
      sprintf("%g prism sectors", p[["facets"]]),
      sprintf("Deviation %g°  ·  rotation %g°", p[["deviation"]], p[["angle"]])
    )
  )
  label(
    18,
    243,
    if (kind == "prism") "Thin prism" else "Thin diopter",
    1.22,
    TRUE
  )
  face_tile(
    101,
    140,
    40,
    kind,
    p[["angle"]] * pi / 180,
    width = if (is.null(split)) p[["size"]] else 0,
    offset = p[["offset"]],
    facets = if (kind == "prism") p[["facets"]] else 0
  )
  label(101, 46, "80 mm field  ·  x right, y up", .79, col = muted, adj = .5)
  label(205, 177, details[1], 1.12, TRUE)
  label(205, 147, details[2], .95)
  label(
    205,
    119,
    sprintf("%g mm ahead of objective", p[["distance"]]),
    .9,
    col = muted
  )
  if (kind != "prism") {
    label(205, 91, sprintf("%+.2f D in green", p[["power"]]), .9, col = muted)
  }
}
source("vignettes/scripts/attachment-sections.R", local = TRUE)
if (!"--sections-only" %in% commandArgs(trailingOnly = TRUE)) {
  catalog = camera_lenses_available()
  for (i in seq_len(nrow(catalog))) {
    s = catalog[i, ]
    profile = readRDS(camera_lens(s$lens, film_size = s$film_size))
    if (is.null(profile$pupil)) {
      glass_plate(s$lens, profile, s$film_size)
    } else {
      pupil_plate(s, profile)
    }
  }
  for (id in names(adapters)[!vapply(adapters, is.null, logical(1))]) {
    adapter_plate(id, adapters[[id]])
  }
}
