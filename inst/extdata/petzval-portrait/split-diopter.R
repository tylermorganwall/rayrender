# Rscript inst/extdata/petzval-portrait/split-diopter.R [directory] [width] [samples]
# Requires rayrender, rayshader, tree3d and png.
library(rayrender)
script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(normalizePath(script)), "portrait.R"))
args = commandArgs(trailingOnly = TRUE)
output = if (length(args)) args[1] else "split-diopter"
width = if (length(args) >= 2) as.integer(args[2]) else 720L
samples = if (length(args) >= 3) as.integer(args[3]) else 512L
stopifnot(is.finite(width), width >= 96L, is.finite(samples), samples >= 1L)
height = round(width * 2 / 3)
dir.create(output, showWarnings = FALSE, recursive = TRUE)
base = camera_lens("petzval", film_size = 55, focal_distance = 5.33)
# At 2.6x camera scale the filter is about 0.5 m forward of the film.
# Its +0.21 D brings the face into focus with the main lens set on the lights.
split = camera_lens(
  base,
  adapter = lens_adapter_split(
    power = .21,
    angle = 0,
    offset = -12,
    distance = 200
  ),
  filename = file.path(output, "petzval-split.rrlens")
)
scene = petzval_portrait_scene()
views = c("near", "far", "split")
for (i in seq_along(views)) {
  message("Rendering ", views[i])
  render_petzval_portrait(
    scene,
    if (i == 3) split else base,
    file.path(output, paste0(views[i], ".png")),
    focus_distance = c(2.88, 5.33, 5.33)[i],
    width = width,
    height = height,
    samples = samples,
    aperture = 15,
    iso = 860
  )
}
tile = 440L
tile_height = round(tile * 2 / 3)
grDevices::jpeg(
  file.path(output, "split-diopter.jpg"),
  width = tile * 3,
  height = tile_height + 42,
  bg = "#17191A",
  quality = 95
)
graphics::par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i")
graphics::plot.new()
graphics::plot.window(xlim = c(0, 3 * tile), ylim = c(tile_height + 42, 0))
labels = c(
  "Face focus   |   2.88 m",
  "Lights focus   |   5.33 m",
  "Split field   |   +0.21 D on the right"
)
for (i in seq_along(views)) {
  x = (i - 1) * tile
  graphics::rasterImage(
    png::readPNG(file.path(output, paste0(views[i], ".png")), native = TRUE),
    x,
    tile_height,
    x + tile,
    0
  )
  graphics::text(
    x + 10,
    tile_height + 20,
    labels[i],
    adj = c(0, .5),
    col = "white",
    cex = 1.35
  )
}
invisible(grDevices::dev.off())
