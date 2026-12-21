# Rscript inst/extdata/petzval-portrait/ghost-portrait.R [output directory] [camera samples] [integrator]
library(rayrender)
script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(normalizePath(script)), "portrait.R"))
args = commandArgs(trailingOnly = TRUE)
output = if (length(args)) args[1] else "."
camera_samples = if (length(args) > 1L) as.integer(args[2]) else 512L
integrator = if (length(args) > 2L) args[3] else "auto"
dir.create(output, recursive = TRUE, showWarnings = FALSE)

# Model a cool and a warm practical on the front garland. They illuminate the scene
# and reach the sensor through both the direct and reflected optical paths.
scene = petzval_portrait_scene()
t = (c(9, 20) - 0.5) / 25
colors = c("#A8D5FF", "#FFCF8A")
for (i in seq_along(t)) {
  scene = add_object(
    scene,
    sphere(
      x = -1.8 + 3.7 * t[i],
      y = 2.45 - .30 * t[i] - 4 * .44 * t[i] * (1 - t[i]) - .032,
      z = -2.2 - .4 * t[i],
      radius = .025,
      material = light(colors[i], intensity = 24000)
    )
  )
}
on = camera_lens(
  "petzval",
  film_size = 55,
  adapter = lens_adapter_anamorphic("vertical"),
  ghosts = lens_ghosts(samples = 16384L)
)
off = camera_lens(on, ghosts = FALSE)
for (state in c("off", "on")) {
  set.seed(42)
  render_scene(
    scene,
    filename = file.path(output, paste0("ghost-portrait-", state, ".jpg")),
    camera_description_file = if (state == "on") on else off,
    film_size = sqrt(54.12^2 + 25.58^2),
    aperture = 19.7,
    width = 715,
    height = 500,
    lookfrom = c(.1, 1.52, 3),
    lookat = c(.1, 1.41, 0),
    focal_distance = 2.95,
    iso = 500,
    ambient_light = TRUE,
    backgroundhigh = "#397487",
    backgroundlow = "#456C63",
    samples = camera_samples,
    integrator_type = integrator,
    sample_method = "sobol",
    max_depth = 4,
    preview = FALSE,
    plot_scene = FALSE,
    progress = FALSE,
    tonemap = "hbd",
    denoise = has_denoiser(),
    bloom = FALSE
  )
}
