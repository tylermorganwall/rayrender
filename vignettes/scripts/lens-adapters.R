# From the checkout root: Rscript vignettes/scripts/lens-adapters.R
# Optional arguments: output directory, image width, samples, CPU cores.
library(rayrender)
args = commandArgs(trailingOnly = TRUE)
output = if (length(args)) args[1] else "vignettes/figures/lens-adapters"
width = if (length(args) > 1L) as.integer(args[2]) else 540L
samples = if (length(args) > 2L) as.integer(args[3]) else 256L
options(cores = if (length(args) > 3L) as.integer(args[4]) else 8L)
dir.create(output, recursive = TRUE, showWarnings = FALSE)

source(system.file(
  "extdata/petzval-portrait/portrait.R",
  package = "rayrender",
  mustWork = TRUE
))
set.seed(42)
scene = petzval_portrait_scene()
base = camera_lens("petzval", film_size = 55, focal_distance = 2.88)
source("vignettes/scripts/portrait-attachments.R", local = TRUE)
adapters = adapters[seq_len(match("five", names(adapters)))]
for (i in seq_along(adapters)) {
  id = names(adapters)[i]
  focus = if (i <= 6L) 5.33 else 2.88
  message("Rendering ", id, " at ", focus, " m")
  camera = camera_lens(base, adapter = adapters[[i]])
  set.seed(42)
  render_scene(
    scene,
    filename = file.path(output, paste0(id, ".jpg")),
    camera_description_file = camera,
    lookfrom = c(.10, 1.52, 2.93),
    lookat = c(.10, 1.45, 0),
    focal_distance = focus,
    camera_scale = 2.6,
    film_size = 55,
    aperture = 19.7,
    width = width,
    height = round(width * 2 / 3),
    samples = samples,
    integrator_type = "nee",
    sample_method = "sobol",
    max_depth = 4,
    ambient_light = TRUE,
    backgroundhigh = "#397487",
    backgroundlow = "#456C63",
    iso = 500,
    tonemap = "hbd",
    bloom = FALSE,
    denoise = FALSE,
    preview = FALSE,
    plot_scene = FALSE,
    progress = FALSE
  )
}

# Label the full rendered frames at the same scale for side-by-side inspection.
labels = c(
  "Bare Petzval",
  "Close-up  +0.21 D",
  "Split field  +0.21 D",
  "Strip  35 mm",
  "Clear center  35 mm",
  "Cylinder  45°",
  "Bare Petzval",
  "Wide converter  0.7×",
  "Tele converter  1.4×",
  "Horizontal squeeze  1.5×",
  "Vertical squeeze  1.5×",
  "Biprism  3°",
  "Three facets  4°",
  "Five facets  5°"
)
tile = width
photo_height = round(tile * 2 / 3)
label_height = round(tile * .095)
heading = round(tile * .12)
row_height = photo_height + label_height
total_height = 5 * row_height + 2 * heading
grDevices::jpeg(
  file.path(output, "gallery.jpg"),
  width = 3 * tile,
  height = total_height,
  quality = 92,
  bg = "#192126"
)
graphics::par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i", family = "sans")
graphics::plot.new()
graphics::plot.window(c(0, 3 * tile), c(total_height, 0))
for (i in seq_along(adapters)) {
  x = ((i - 1) %% 3) * tile
  y = ((i - 1) %/% 3) * row_height + if (i <= 6) heading else 2 * heading
  if (i == 1 || i == 7) {
    title = if (i == 1) {
      "Focus attachments   /   5.33 m focus"
    } else {
      "Converters and prisms   /   2.88 m focus"
    }
    graphics::text(
      tile * .03,
      y - heading / 2,
      title,
      adj = c(0, .5),
      col = "#FFE2B2",
      font = 2,
      cex = tile / 230
    )
  }
  img = rayimage::ray_read_image(
    file.path(output, paste0(names(adapters)[i], ".jpg")),
    source_linear = TRUE,
    convert_to_array = TRUE
  )
  graphics::rasterImage(
    img,
    x,
    y + photo_height,
    x + tile,
    y,
    interpolate = FALSE
  )
  graphics::text(
    x + tile * .03,
    y + photo_height + label_height / 2,
    labels[i],
    adj = c(0, .5),
    col = "white",
    cex = tile / 300
  )
}
graphics::text(
  2 * tile + tile * .05,
  total_height - row_height / 2,
  "Petzval 85 mm\n55 mm film diagonal\nSame camera and exposure",
  adj = c(0, .5),
  col = "#D9E0DA",
  cex = tile / 310
)
invisible(grDevices::dev.off())
