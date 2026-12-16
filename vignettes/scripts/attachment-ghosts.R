# Rscript vignettes/scripts/attachment-ghosts.R [directory] [width] [camera spp] [ghost samples per light]
library(rayrender)
args = commandArgs(trailingOnly = TRUE)
output = if (length(args)) args[1] else "vignettes/figures/attachment-ghosts"
width = if (length(args) > 1L) as.integer(args[2]) else 420L
samples = if (length(args) > 2L) as.integer(args[3]) else 192L
budget = if (length(args) > 3L) as.integer(args[4]) else 2048L
height = round(width * 2 / 3)
options(cores = 8L)
dir.create(output, recursive = TRUE, showWarnings = FALSE)
source(system.file(
  "extdata/petzval-portrait/portrait.R",
  package = "rayrender",
  mustWork = TRUE
))
set.seed(42)
scene = petzval_portrait_scene()
# Two bright practical bulbs on the front strand illuminate both exposures.
for (i in 1:2) {
  t = (c(9, 20)[i] - .5) / 25
  scene = add_object(
    scene,
    sphere(
      x = -1.8 + 3.7 * t,
      y = 2.45 - .30 * t - 4 * .44 * t * (1 - t) - .032,
      z = -2.2 - .4 * t,
      radius = .025,
      material = light(c("#A8D5FF", "#FFCF8A")[i], intensity = 24000)
    )
  )
}
source("vignettes/scripts/portrait-attachments.R", local = TRUE)
base = camera_lens(
  "petzval",
  film_size = 55,
  focal_distance = 2.88,
  ghosts = lens_ghosts(samples = budget)
)
results = list()
for (i in seq_along(adapters)) {
  id = names(adapters)[i]
  message("Rendering ", id)
  focus = if (i <= 6L) 5.33 else 2.88
  on = camera_lens(base, adapter = adapters[[i]])
  off = camera_lens(on, ghosts = FALSE)
  frames = list()
  for (state in c("off", "on")) {
    set.seed(42)
    frame = render_scene(
      scene,
      camera_description_file = if (state == "on") on else off,
      lookfrom = c(.1, 1.52, 2.93),
      lookat = c(.1, 1.45, 0),
      focal_distance = focus,
      camera_scale = 2.6,
      film_size = 55,
      aperture = 19.7,
      width = width,
      height = height,
      samples = samples,
      integrator_type = "nee",
      sample_method = "sobol",
      max_depth = 4,
      ambient_light = TRUE,
      backgroundhigh = "#397487",
      backgroundlow = "#456C63",
      iso = 500,
      tonemap = "raw",
      bloom = FALSE,
      denoise = FALSE,
      preview = FALSE,
      plot_scene = FALSE,
      progress = FALSE
    )
    frames[[state]] = frame[,, 1:3]
    rayimage::ray_write_image(
      rayimage::render_tonemap(frame, method = "hbd"),
      file.path(output, paste0(id, "-", state, ".jpg"))
    )
  }
  delta = frames$on - frames$off
  stopifnot(all(is.finite(delta)), min(delta) >= -1e-7, max(delta) > 0)
  results[[i]] = data.frame(
    lens = id,
    label = labels[i],
    focus_m = focus,
    peak_added = max(delta),
    added_over_direct = sum(delta) / sum(frames$off),
    min_added = min(delta)
  )
  utils::write.csv(
    do.call(rbind, results),
    file.path(output, "linear-differences.csv"),
    row.names = FALSE
  )
}

# Two off/on comparisons per row with the full sensor and identical display curves.
pad = 16
caption = 42
top = 72
rows = ceiling(length(adapters) / 2)
cell = 2 * width + pad
row = height + caption + pad
w = 2 * cell + pad
h = top + rows * row
grDevices::jpeg(
  file.path(output, "contact-sheet.jpg"),
  width = w,
  height = h,
  quality = 93,
  bg = "#192126"
)
graphics::par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i", family = "sans")
graphics::plot.new()
graphics::plot.window(c(0, w), c(h, 0))
graphics::text(
  pad,
  top / 2,
  "Petzval portrait   /   Internal reflections",
  adj = c(0, .5),
  col = "#FFE2B2",
  cex = 2.4,
  font = 2
)
for (i in seq_along(adapters)) {
  x = pad + ((i - 1) %% 2) * cell
  y = top + ((i - 1) %/% 2) * row
  graphics::text(
    x,
    y + caption / 2,
    labels[i],
    adj = c(0, .5),
    col = "white",
    cex = 1.55,
    font = 2
  )
  for (j in 0:1) {
    state = c("off", "on")[j + 1]
    px = x + j * width
    py = y + caption
    img = rayimage::ray_read_image(
      file.path(output, paste0(names(adapters)[i], "-", state, ".jpg")),
      source_linear = TRUE,
      convert_to_array = TRUE
    )
    graphics::rasterImage(
      img,
      px,
      py + height,
      px + width,
      py,
      interpolate = FALSE
    )
    graphics::rect(px, py, px + 52, py + 26, col = "#192126", border = NA)
    graphics::text(
      px + 26,
      py + 13,
      toupper(state),
      col = "white",
      cex = 1.1,
      font = 2
    )
  }
}
invisible(grDevices::dev.off())
