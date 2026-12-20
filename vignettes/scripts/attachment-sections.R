# Sourced by lens-schematics.R. Match the gallery camera scale. Use a
# collimated test bundle and hold the film at the bare paraxial focus.
#' @param id Portrait attachment identifier.
#' @param adapter Descriptor used for the matching portrait.
#' @param base Bare Petzval profile.
#' @param cross Default `FALSE`. Slice perpendicular to the powered meridian.
#' @return Writes the mounted section and raw film intercepts to one PNG.
#' @keywords internal
mounted_section = function(id, adapter, base, cross = FALSE) {
  scale = 2.6
  lens = base$prescription
  lens[, c(1, 2, 4)] = scale * lens[, c(1, 2, 4)]
  z = c(0, head(cumsum(lens[, 2]), -1))
  film = tail(z, 1) + scale * base$optics[["back_focus"]]
  plate = adapter$front_optic
  if (!is.null(adapter$split_diopter)) {
    plate = split_plate(adapter$split_diopter)
  }
  g = adapter$front_glass
  glass_rows = matrix(numeric(), 0, 4)
  facet = 0
  facets = 0
  if (!is.null(plate)) {
    angle = plate[["angle"]]
    gap = plate[["distance"]]
    if (id %in% c("biprism", "triprism", "five")) facets = plate[["facets"]]
  } else {
    if (!is.null(g)) {
      angle = g[["angle"]]
      facets = g[["facets"]]
      facet = tan(g[["face_angle"]] * pi / 180)
      glass_rows = rbind(
        c(g["front"], g["thickness"], g["ior"], g["diameter"]),
        c(g["back"], g["gap"], 1, g["diameter"])
      )
    } else {
      angle = if (adapter$adapter_axis == 1) 0 else 90
      squeeze = if (is.null(adapter$adapter_squeeze)) {
        1.5
      } else {
        adapter$adapter_squeeze
      }
      glass_rows = cylindrical_surfaces(squeeze)
      if (cross) glass_rows[, 1] = 0
    }
    glass_rows[, c(1, 2, 4)] = scale * glass_rows[, c(1, 2, 4)]
    gap = sum(glass_rows[, 2])
  }
  if (cross) {
    angle = (angle + 90) %% 180
  }
  assembly = rbind(glass_rows, lens)
  vertices = c(-rev(cumsum(rev(glass_rows[, 2]))), z)
  # For prisms, stay on the radial centre line of a single facet. Rotating
  # that meridian through the other identical sectors gives the film pattern.
  field = if (id %in% c("wide", "tele", "horizontal", "vertical", "window")) {
    5
  } else {
    0
  }
  slope = tan(field * pi / 180)
  start = film - 671 / 1.17
  heights = if (facets) {
    seq(2, 34, length.out = 121)
  } else {
    seq(-34, 34, length.out = 241)
  }
  rays = lapply(heights, function(h) {
    incident = h + slope * (gap + start)
    bare = trace_fan(lens, z, start, incident, film, slope = slope)
    mounted = trace_fan(
      assembly,
      vertices,
      start,
      incident,
      film,
      plate,
      angle,
      slope,
      facet
    )
    if (!is.null(bare) && !is.null(mounted)) {
      list(bare = bare, mounted = mounted)
    }
  })
  rays = Filter(Negate(is.null), rays)
  stopifnot(length(rays) > 20)
  # Only draw a few rays in the section. The film inset uses all matched hits.
  fan = rays[round(seq(2, length(rays) - 1, length.out = if (facets) 5 else 8))]
  coords = function(key) {
    hits = vapply(rays, function(p) tail(p[[key]][, 2], 1), numeric(1))
    a = angle *
      pi /
      180 +
      if (facets) 2 * pi * (seq_len(facets) - 1) / facets else 0
    cbind(as.vector(outer(hits, cos(a))), as.vector(outer(hits, sin(a))))
  }
  ref = coords("bare")
  hit = coords("mounted")
  stopifnot(all(is.finite(hit)), max(abs(hit)) < scale * 55 / sqrt(13))
  if (cross && id == "cylinder") {
    stopifnot(max(abs(ref - hit)) < 1e-4)
  }
  if (id %in% c("wide", "tele", "vertical", "horizontal")) {
    ratio = mean(hit %*% c(cos(angle * pi / 180), sin(angle * pi / 180))) /
      mean(ref %*% c(cos(angle * pi / 180), sin(angle * pi / 180)))
    expected = if (!is.null(plate)) {
      plate[["magnification"]]
    } else if (cross) {
      1
    } else {
      1 / squeeze
    }
    stopifnot(abs(ratio - expected) < .04)
  }
  message(
    id,
    if (cross) " perpendicular" else "",
    "   ",
    length(rays),
    " rays   max film shift ",
    signif(max(sqrt(rowSums((ref - hit)^2))), 3),
    " mm"
  )

  file = paste0("section-", id, if (cross) "-cross" else "")
  start_plate(file, 960, 234)
  on.exit(grDevices::dev.off())
  k = 1.17
  X = function(v) 697 + k * (v - film)
  Y = function(h) 115 + k * h
  violet = "#64557D"
  blue = "#406395"
  copper = "#BC5120"
  highlight = "#FFE0A2"
  rule = "#AFBFB5"
  segments(25, Y(0), 702, Y(0), col = rule, lty = 3)
  # The Petzval has one cemented doublet, an iris and two rear elements.
  curves = lapply(seq_along(vertices), function(i) {
    h = seq(-1, 1, length.out = 101) * assembly[i, 4] / 2
    dz = sag(assembly[i, 1], h)
    if (i == 1 && facet > 0) {
      dz = facet * pmax(h, -h * cos(pi / facets))
    }
    cbind(X(vertices[i] + dz), Y(h))
  })
  for (i in which(assembly[, 3] > 1)) {
    attach = i <= nrow(glass_rows)
    polygon(
      rbind(curves[[i]], curves[[i + 1]][101:1, ]),
      col = if (attach) highlight else glass,
      border = if (attach) "#925325" else edge,
      lwd = 1.6
    )
  }
  iris = which(assembly[, 3] == 0)
  rim = assembly[iris, 4] / 2
  segments(
    X(vertices[iris]),
    Y(c(-50, rim)),
    X(vertices[iris]),
    Y(c(-rim, 50)),
    lwd = 4
  )
  segments(
    X(film),
    Y(-55 * scale / 2),
    X(film),
    Y(55 * scale / 2),
    col = violet,
    lwd = 4
  )
  if (!is.null(plate)) {
    ends = switch(
      id,
      split = c(plate[["offset"]], 53),
      strip = c(-1, 1) * plate[["size"]] / 2,
      halo = c(-53, -plate[["size"]] / 2, plate[["size"]] / 2, 53),
      c(-53, 53)
    )
    segments(X(-gap), Y(-53), X(-gap), Y(53), lty = 3, col = edge, lwd = 2)
    for (j in seq(1, length(ends), by = 2)) {
      segments(
        X(-gap),
        Y(ends[j]),
        X(-gap),
        Y(ends[j + 1]),
        col = "#BA7315",
        lwd = 7
      )
    }
  }
  for (key in c("bare", "mounted")) {
    for (p in fan) {
      path = p[[key]]
      lines(
        X(path[, 1]),
        Y(path[, 2]),
        col = if (key == "bare") blue else copper,
        lty = if (key == "bare") 2 else 1,
        lwd = if (key == "bare") 1.5 else 1.7
      )
    }
  }
  # Labels and the bracket stay separate from the rays, even for a flush plate.
  left = X(-gap)
  right = if (is.null(plate)) X(vertices[nrow(glass_rows)]) else left
  mid = (left + right) / 2
  segments(left, 198, right, 198, col = "#925325", lwd = 1.6)
  segments(c(left, right), 198, c(left, right), 195, col = "#925325", lwd = 1.6)
  label(
    mid - 5,
    211,
    if (is.null(plate)) "Front glass" else "Ideal plane",
    1.25,
    TRUE,
    "#8D491D",
    .5
  )
  label(X(vertices[iris]) + 10, 211, "Petzval", 1.25, TRUE, edge, .5)
  label(X(vertices[iris]), 26, "Iris", 1.15, TRUE, ink, .5)
  label(X(film), 211, "Film", 1.25, TRUE, violet, .5)
  label(23, 211, sprintf("Light at %g°", field), 1.18, TRUE)
  arrows(26, 190, 92, 190, length = .095, col = muted, lwd = 1.6)
  label(290, 24, sprintf("%g° section", angle), 1.1, col = muted)
  segments(25, 24, 60, 24, lty = 2, col = blue, lwd = 2)
  label(70, 24, "Bare", 1.12, TRUE, blue)
  segments(130, 24, 165, 24, col = copper, lwd = 2)
  label(175, 24, "Mounted", 1.12, TRUE, copper)
  # Preserve x and y in raw sensor coordinates, with one scale per inset.
  segments(741, 16, 741, 218, col = rule)
  label(849, 211, "Film hits", 1.25, TRUE, violet, .5)
  center = if (id == "window") colMeans(ref) else c(0, 0)
  half = max(.02, abs(sweep(rbind(ref, hit), 2, center)))
  unit = 10^floor(log10(2.3 * half))
  span = ceiling(2.3 * half / unit * 2) * unit / 2
  rect(775, 40, 923, 188, col = "#FFFFFF", border = rule)
  segments(775, 114, 923, 114, col = rule, lty = 3)
  segments(849, 40, 849, 188, col = rule, lty = 3)
  for (i in 1:2) {
    pts = sweep(if (i == 1) ref else hit, 2, center) * (148 / span)
    points(
      849 + pts[, 1],
      114 + pts[, 2],
      pch = 16,
      col = if (i == 1) blue else copper,
      cex = if (i == 1) 1.1 else .72
    )
  }
  label(849, 20, sprintf("%g mm across", span), 1.07, col = muted, adj = .5)
}
petzval = readRDS(camera_lens("petzval", film_size = 55))
for (id in names(adapters)) {
  if (is.null(adapters[[id]])) {
    next
  }
  mounted_section(id, adapters[[id]], petzval)
  if (id %in% c("cylinder", "horizontal", "vertical")) {
    mounted_section(id, adapters[[id]], petzval, cross = TRUE)
  }
}
