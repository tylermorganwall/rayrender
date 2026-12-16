# Run from the checkout root to regenerate the catalog portraits in the vignette.
library(rayrender)
source(system.file(
  "extdata/petzval-portrait/portrait.R",
  package = "rayrender",
  mustWork = TRUE
))
output = "vignettes/figures/lens-catalog"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
options(cores = 8L)
set.seed(42)
scene = petzval_portrait_scene()
catalog = camera_lenses_available()
requested = commandArgs(trailingOnly = TRUE)
if (length(requested)) {
  stopifnot(all(requested %in% catalog$lens))
  catalog = catalog[match(requested, catalog$lens), ]
}
for (i in seq_len(nrow(catalog))) {
  s = catalog[i, ]
  factor = (s$focal_length / s$film_size) / (85 / 55)
  focus = if (s$lens == "split-petzval") 5.33 else 2.88 * factor
  lens = camera_lens(
    s$lens,
    film_size = s$film_size,
    focal_distance = focus
  )
  profile = readRDS(lens)
  squeeze = if (is.null(profile$pupil)) 1 else profile$pupil[["squeeze"]]
  message(i, "/", nrow(catalog), "  ", s$lens)
  set.seed(42)
  render_scene(
    scene,
    camera_description_file = lens,
    filename = file.path(output, paste0(s$lens, ".jpg")),
    width = round(480 * squeeze),
    height = 320,
    samples = if (s$lens == "meniscus") 1536 else 192,
    aperture = s$aperture,
    film_size = s$film_size,
    focal_distance = focus,
    camera_scale = 2.6,
    lookfrom = c(.10, 1.45 + .07 * factor, 2.93 * factor),
    lookat = c(.10, 1.45, 0),
    iso = portrait_lens_iso(profile),
    sample_method = "sobol",
    integrator_type = "nee",
    max_depth = 4,
    ambient_light = TRUE,
    backgroundhigh = "#397487",
    backgroundlow = "#456C63",
    tonemap = "hbd",
    bloom = FALSE,
    denoise = FALSE,
    plot_scene = FALSE,
    preview = FALSE,
    progress = FALSE
  )
}
