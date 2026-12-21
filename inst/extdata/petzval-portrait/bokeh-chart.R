# Rscript inst/extdata/petzval-portrait/bokeh-chart.R [directory] [samples]
# Three small emitters sample the center, the side and a diagonal field.
library(rayrender)
args = commandArgs(trailingOnly = TRUE)
output = if (length(args)) args[1] else "creative-gallery"
samples = if (length(args) > 1) as.integer(args[2]) else 3072L
stopifnot(is.finite(samples), samples > 0)
dir.create(output, showWarnings = FALSE, recursive = TRUE)
shots = subset(camera_lenses_available(), model == "analytic pupil")
tiles = vector("list", nrow(shots))
for (i in seq_len(nrow(shots))) {
  s = shots[i, ]
  profile = camera_lens(s$lens)
  p = readRDS(profile)$pupil
  # Hold focal length, gate, and point locations constant in scaled space.
  scale = 150 / s$focal_length
  film = .076
  f = .15
  focus = if (s$lens == "reflex-250") .9 else 1.35
  v = 2 * f / (1 + sqrt(1 - 4 * f / focus))
  z = 5.5
  width = round(360 * p["squeeze"])
  height = 240
  sx = film / sqrt(1 + (2 / 3)^2) / 2
  sy = sx * 2 / 3
  stop_x = p["shift_x"] * scale / 1000
  stop_y = p["shift_y"] * scale / 1000
  xx = stop_x + (z - v) / v * (stop_x + c(0, .68, -.60) * sx * p["squeeze"])
  yy = stop_y + (z - v) / v * (stop_y + c(0, 0, .47) * sy)
  # The LookAt basis maps lens X to -world X and lens Y to world Y.
  scene = do.call(
    rbind,
    lapply(1:3, function(j) {
      sphere(
        x = -xx[j],
        y = yy[j],
        z = -z,
        radius = .015,
        material = light(c("red", "green", "blue")[j], intensity = 12)
      )
    })
  )
  message(sprintf("[%d/%d] %s", i, nrow(shots), s$lens))
  set.seed(310)
  frame = render_scene(
    scene,
    camera_description_file = profile,
    film_size = film * 1000 / scale,
    camera_scale = scale,
    aperture = s$aperture,
    focal_distance = focus,
    lookfrom = c(0, 0, 0),
    lookat = c(0, 0, -1),
    width = width,
    height = height,
    samples = samples,
    sample_method = "sobol",
    min_variance = 0,
    max_depth = 2,
    ambient_light = FALSE,
    backgroundlow = "black",
    backgroundhigh = "black",
    bloom = FALSE,
    denoise = FALSE,
    preview = FALSE,
    plot_scene = FALSE,
    progress = FALSE,
    tonemap = "raw"
  )
  # Each emitter occupies its own color channel. Center equal-size crops on
  # their energy centroids and apply one display exposure to all three.
  crops = lapply(seq_len(3), function(j) {
    spot = frame[,, j]
    stopifnot(all(is.finite(spot)), sum(spot) > 0)
    x = round(sum(spot * col(spot)) / sum(spot))
    y = round(sum(spot * row(spot)) / sum(spot))
    crop = matrix(0, 101, 101)
    rows = y + (-50:50)
    cols = x + (-50:50)
    ry = rows >= 1 & rows <= nrow(spot)
    cx = cols >= 1 & cols <= ncol(spot)
    crop[ry, cx] = spot[rows[ry], cols[cx]]
    crop
  })
  strip = do.call(cbind, crops)
  white = as.numeric(stats::quantile(strip[strip > 0], .985))
  tiles[[i]] = as.raster(pmin(strip / white, 1)^(1 / 2.2))
}
tile = 345
panel_h = 146
height = 64 + ceiling(nrow(shots) / 3) * panel_h
grDevices::jpeg(
  file.path(output, "creative-points.jpg"),
  width = 3 * tile,
  height = height,
  quality = 97,
  bg = "#121517"
)
graphics::par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
graphics::plot.new()
graphics::plot.window(xlim = c(0, 3 * tile), ylim = c(height, 0))
graphics::text(
  10,
  19,
  "Point-light bokeh",
  col = "white",
  adj = c(0, .5),
  cex = 1.6
)
graphics::text(
  10,
  45,
  "Each triplet shows the center, side and diagonal field. All three share one display exposure.",
  col = "#CAD2D3",
  adj = c(0, .5),
  cex = 1.12
)
for (i in seq_along(tiles)) {
  x = ((i - 1) %% 3) * tile
  y = 64 + ((i - 1) %/% 3) * panel_h
  graphics::rasterImage(
    tiles[[i]],
    x + 3,
    y + 111,
    x + tile - 3,
    y,
    interpolate = FALSE
  )
  graphics::text(
    x + 8,
    y + 130,
    shots$design[i],
    col = "white",
    adj = c(0, .5),
    cex = 1.14
  )
}
invisible(grDevices::dev.off())
