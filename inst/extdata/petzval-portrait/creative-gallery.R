# Rscript inst/extdata/petzval-portrait/creative-gallery.R [directory] [width at 3:2] [samples]
# Uses the installed rayrender, rayshader, tree3d and png packages.
library(rayrender)
script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(normalizePath(script)), "portrait.R"))
args = commandArgs(trailingOnly = TRUE)
output = if (length(args)) args[1] else "creative-gallery"
width = if (length(args) > 1L) as.integer(args[2]) else 720L
samples = if (length(args) > 2L) as.integer(args[3]) else 512L
stopifnot(is.finite(width), width >= 96, is.finite(samples), samples > 0)
dir.create(output, recursive = TRUE, showWarnings = FALSE)
shots = subset(camera_lenses_available(), model != "spherical glass")
# List the split-field attachment after the directly sampled pupils.
shots = shots[order(shots$model != "analytic pupil"), ]
scene = petzval_portrait_scene()
for (i in seq_len(nrow(shots))) {
  s = shots[i, ]
  profile = camera_lens(s$lens)
  lens = readRDS(profile)
  p = lens$pupil
  if (is.null(p)) {
    p = c(squeeze = 1)
  }
  f_number = lens$optics[["f_number"]]
  iso = portrait_lens_iso(lens, f_number)
  factor = (s$focal_length / s$film_size) / (85 / 55)
  shots$focus_m[i] = 2.88 * factor
  if (s$lens == "split-petzval") {
    # Focus the clear side on the trees and the covered side on the face.
    shots$focus_m[i] = 5.33
    shots$aperture[i] = 15
    f_number = f_number * s$aperture / shots$aperture[i]
    iso = 860
  }
  shots$width[i] = round(width * p["squeeze"])
  shots$height[i] = round(width / 1.5)
  shots$iso[i] = iso
  shots$f_number[i] = f_number
  shots$image[i] = paste0(s$lens, ".png")
  message(sprintf("[%d/%d] %s", i, nrow(shots), shots$image[i]))
  img = render_petzval_portrait(
    scene,
    profile,
    file.path(output, shots$image[i]),
    shots$focus_m[i],
    width = shots$width[i],
    height = shots$height[i],
    samples = samples,
    bokeh_scale = 2.6,
    film_size = s$film_size,
    aperture = shots$aperture[i],
    iso = iso,
    lookfrom = c(.1, 1.45 + .07 * factor, 2.93 * factor)
  )
  shots$backend[i] = if (isTRUE(attr(img, "wavefront")$used)) "Metal" else "CPU"
}
shots$samples = samples
shots$camera_scale = 2.6
utils::write.csv(shots, file.path(output, "settings.csv"), row.names = FALSE)

#' @param ids Catalog IDs in reading order.
#' @param title Sheet heading.
#' @param filename JPEG filename.
#' @return Invisibly returns NULL after writing the contact sheet.
#' @keywords internal
sheet = function(ids, title, filename) {
  selected = shots[match(ids, shots$lens), ]
  tile = 440
  panel_h = 350
  height = 52 + ceiling(nrow(selected) / 3) * panel_h
  grDevices::jpeg(
    file.path(output, filename),
    width = 3 * tile,
    height = height,
    quality = 94,
    bg = "#141719"
  )
  on.exit(grDevices::dev.off())
  graphics::par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 3 * tile), ylim = c(height, 0))
  graphics::text(10, 26, title, adj = c(0, .5), col = "white", cex = 1.55)
  for (i in seq_len(nrow(selected))) {
    s = selected[i, ]
    x = ((i - 1) %% 3) * tile
    y = 52 + ((i - 1) %/% 3) * panel_h
    img = png::readPNG(file.path(output, s$image), native = TRUE)
    h = tile * s$height / s$width
    top = y + (290 - h) / 2
    graphics::rasterImage(img, x, top + h, x + tile, top)
    graphics::text(
      x + 10,
      y + 306,
      s$design,
      adj = c(0, .5),
      col = "white",
      cex = 1.4
    )
    graphics::text(
      x + 10,
      y + 330,
      sprintf("%s   |   %g mm  f/%g", s$lens, s$focal_length, s$f_number),
      adj = c(0, .5),
      col = "#B8C4C7",
      cex = 1.06
    )
  }
}
sheet(
  c(
    "round-85",
    "biotar-swirl-58",
    "projector-swirl-75",
    "cat-eye-85",
    "petzval-vortex-85",
    "bubble-triplet-100",
    "anamorphic-133",
    "anamorphic-160",
    "anamorphic-2x"
  ),
  "Swirl, bright rims and anamorphic bokeh",
  "creative-swirl.jpg"
)
sheet(
  c(
    "tilt-shift-45",
    "swing-90",
    "sweet-spot-50",
    "soft-focus-85",
    "smooth-focus-100",
    "reflex-250",
    "split-petzval"
  ),
  "Focus planes and pupil transmission",
  "creative-focus.jpg"
)
sheet(
  c(
    "triangle-50",
    "hexagon-50",
    "diamond-50",
    "star-80",
    "heart-80",
    "sieve-90"
  ),
  "Iris blades and aperture plates",
  "creative-plates.jpg"
)

# Full-size renders and the references that motivated each optical model.
cards = vapply(
  seq_len(nrow(shots)),
  function(i) {
    s = shots[i, ]
    sprintf(
      paste0(
        '<figure><a href="%s"><img src="%s" loading="lazy" alt="%s"></a>',
        '<figcaption><h2>%s</h2><code>%s</code> &middot; %g mm &middot; f/%.1f',
        '<p>%s</p><a href="%s">Optical reference</a></figcaption></figure>'
      ),
      s$image,
      s$image,
      s$design,
      s$design,
      s$lens,
      s$focal_length,
      s$f_number,
      s$look,
      s$reference
    )
  },
  character(1)
)
writeLines(
  c(
    '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Rayrender creative lenses</title>',
    '<style>body{font:16px/1.45 system-ui,sans-serif;background:#171a1b;color:#f4f4ef;margin:3vw}main{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,330px),1fr));gap:2rem}figure{margin:0}img{width:100%;height:auto;display:block}h2{font-size:1.18rem;margin:.7rem 0 .2rem}a{color:#9dd7dd}code{font-size:.95em}p{max-width:70ch}figcaption p{margin:.4rem 0}header{margin-bottom:1.5rem}</style>',
    '<header><h1>Rayrender creative lenses</h1><p>The same flat-shaded rayperson, trees and Christmas lights through each lens. Select a portrait for its full-size render.</p><a href="settings.csv">Render settings</a></header><main>',
    cards,
    '</main></html>'
  ),
  file.path(output, "index.html")
)
