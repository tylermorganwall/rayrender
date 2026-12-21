# Rscript inst/extdata/petzval-portrait/lens-gallery.R [output-directory] [width] [samples]
# Requires rayrender, rayshader, tree3d and png.
library(rayrender)
script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(normalizePath(script)), "portrait.R"))
args = commandArgs(trailingOnly = TRUE)
output = if (length(args)) args[1] else "lens-gallery"
width = if (length(args) >= 2) as.integer(args[2]) else 600L
samples = if (length(args) >= 3) as.integer(args[3]) else 256L
stopifnot(is.finite(width), width >= 96L, is.finite(samples), samples >= 1L)
height = round(2 * width / 3)
dir.create(output, recursive = TRUE, showWarnings = FALSE)

#' @param shots Portrait settings, in left-to-right reading order.
#' @param output Directory containing the rendered PNGs.
#' @param filename Contact sheet filename within the output directory.
#' @param caption Description of the comparison.
#' @return Invisibly returns NULL after writing the JPEG.
#' @keywords internal
write_lens_sheet = function(shots, output, filename, caption) {
  tile_w = 420
  tile_h = 280
  header = 40
  height = header + ceiling(nrow(shots) / 3) * (tile_h + 36)
  grDevices::jpeg(
    file.path(output, filename),
    width = 3 * tile_w,
    height = height,
    quality = 94,
    bg = "#161819"
  )
  on.exit(grDevices::dev.off())
  graphics::par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i")
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 3 * tile_w), ylim = c(height, 0))
  graphics::text(
    10,
    header / 2,
    caption,
    adj = c(0, .5),
    col = "white",
    cex = 1.32
  )
  for (i in seq_len(nrow(shots))) {
    x = (i - 1L) %% 3L * tile_w
    y = header + (i - 1L) %/% 3L * (tile_h + 36)
    img = png::readPNG(file.path(output, shots$image[i]), native = TRUE)
    graphics::rasterImage(img, x, y + tile_h, x + tile_w, y, interpolate = TRUE)
    label = sprintf(
      "%s   %g mm   f/%.1f",
      shots$design[i],
      shots$focal_length[i],
      shots$f_number[i]
    )
    graphics::text(
      x + 10,
      y + tile_h + 18,
      label,
      adj = c(0, .5),
      col = "white",
      cex = 1.32
    )
  }
}

catalog = camera_lenses_available()
primes = c(
  "fisheye",
  "wide",
  "triplet",
  "50mm",
  "fast-normal",
  "tessar",
  "petzval",
  "meniscus",
  "telephoto"
)
settings = rbind(
  data.frame(lens = primes, target_mm = NA_real_, target_f_number = NA_real_),
  data.frame(
    lens = "zoom",
    target_mm = c(31, 52, 87),
    target_f_number = NA_real_
  ),
  data.frame(
    lens = "petzval",
    target_mm = c(60, 110),
    target_f_number = NA_real_
  ),
  data.frame(
    lens = "meniscus",
    target_mm = NA_real_,
    target_f_number = c(5.6, 8)
  )
)
ids = settings$lens
shots = catalog[
  match(ids, catalog$lens),
  c("lens", "design", "focal_length", "film_size")
]
# Dolly the primes along the portrait sightline. Both focal-length series have
# a fixed camera and film, as does the meniscus aperture comparison.
framing_mm = ifelse(ids == "zoom", 52, shots$focal_length)
distance_factor = (framing_mm / shots$film_size) / (85 / 55)
shots$focus_m = 2.88 * distance_factor
shots$camera_y = 1.45 + .07 * distance_factor
shots$camera_z = 2.93 * distance_factor
target_mm = settings$target_mm
vary = !is.na(target_mm)
shots$focal_length[vary] = target_mm[vary]
keys = ifelse(vary, paste0(ids, "-", target_mm, "mm"), ids)
shots$profile = file.path("profiles", paste0(keys, ".rrlens"))
target_f_number = settings$target_f_number
image_keys = ifelse(
  is.na(target_f_number),
  keys,
  paste0(keys, "-f", target_f_number)
)
shots$image = paste0(image_keys, ".png")
shots$scale = 2.6
shots$samples = ifelse(ids == "meniscus", 4L * samples, samples)
shots$width = width
shots$height = height
dir.create(file.path(output, "profiles"), showWarnings = FALSE)
first_use = !duplicated(shots$profile)
scene = petzval_portrait_scene()
for (i in seq_len(nrow(shots))) {
  s = shots[i, ]
  message(sprintf("[%d/%d] %s", i, nrow(shots), s$image))
  lens = file.path(output, s$profile)
  if (first_use[i]) {
    camera_lens(
      s$lens,
      filename = lens,
      film_size = s$film_size,
      focal_distance = s$focus_m,
      focal_length = if (vary[i]) target_mm[i] else NULL
    )
  }
  optics = readRDS(lens)$optics
  f_number = if (is.na(target_f_number[i])) {
    optics[["f_number"]]
  } else {
    target_f_number[i]
  }
  aperture = optics[["aperture"]] * optics[["f_number"]] / f_number
  iso = round(500 * (f_number / 3.40)^2)
  image = render_petzval_portrait(
    scene,
    lens,
    file.path(output, s$image),
    s$focus_m,
    width = width,
    height = height,
    samples = s$samples,
    bokeh_scale = s$scale,
    film_size = s$film_size,
    aperture = aperture,
    iso = iso,
    lookfrom = c(.10, s$camera_y, s$camera_z)
  )
  shots$f_number[i] = f_number
  shots$aperture[i] = aperture
  shots$iso[i] = iso
  shots$backend[i] = if (isTRUE(attr(image, "wavefront")$used)) {
    "Metal"
  } else {
    "CPU"
  }
}
utils::write.csv(shots, file.path(output, "settings.csv"), row.names = FALSE)
main = c(
  "fisheye",
  "wide",
  "triplet",
  "50mm",
  "fast-normal",
  "tessar",
  "petzval",
  "meniscus-f5.6",
  "telephoto",
  "zoom-31mm",
  "zoom-52mm",
  "zoom-87mm"
)
controls = c(
  "petzval-60mm",
  "petzval",
  "petzval-110mm",
  "meniscus",
  "meniscus-f5.6",
  "meniscus-f8"
)
write_lens_sheet(
  shots[match(paste0(main, ".png"), shots$image), ],
  output,
  "lens-gallery.jpg",
  "Portrait lens comparison   |   Nominal focal lengths, 2.6x lens and film scale. The zoom row uses a fixed camera."
)
write_lens_sheet(
  shots[match(paste0(controls, ".png"), shots$image), ],
  output,
  "lens-controls.jpg",
  "Fixed camera   |   Petzval focal length at f/3.4 (top) and meniscus aperture at 100 mm (bottom)."
)
