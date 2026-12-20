# From the checkout root, run source("inst/extdata/petzval-portrait/interactive-ghosts.R").
# Requires rayrender, rayshader and tree3d.
# Left-click the face to aim and focus both the Petzval and its converter.
# Right-click to reframe at the same focus distance. R resets the camera.
# Press G to toggle ghosts and N to toggle scene denoising.
# Ghosts use wavelet reconstruction independently of scene denoising.
# Use 1/2 for focus, left/right for aperture, [/] for exposure.
# Shift+Enter saves a snapshot. Esc closes the preview.
library(rayrender)

source("inst/extdata/petzval-portrait/portrait.R")

set.seed(42)
scene = petzval_portrait_scene()
# Brighten two bulbs on the nearest strand to reveal the ghost paths.
for (t in c(.34, .78)) {
  scene = add_object(
    scene,
    sphere(
      x = -1.8 + 3.7 * t,
      y = 2.45 - .30 * t - 4 * .44 * t * (1 - t) - .032,
      z = -2.2 - .4 * t,
      radius = .025,
      material = light(if (t < .5) "#A8D5FF" else "#FFCF8A", intensity = 24000)
    )
  )
}

lens = camera_lens(
  "petzval",
  film_size = 55,
  adapter = lens_adapter_anamorphic("vertical"),
  ghosts = lens_ghosts(
    samples = 4096L,
    strength = 2,
    reconstruction = "wavelet"
  )
)

frame = render_scene(
  scene,
  camera_description_file = lens,
  width = 715,
  height = 500,
  lookfrom = c(.1, 1.52, 3),
  lookat = c(.1, 1.41, 0),
  focal_distance = 2.95,
  film_size = sqrt(54.12^2 + 25.58^2),
  aperture = 19.7,
  iso = 500,
  ambient_light = TRUE,
  backgroundhigh = "#397487",
  backgroundlow = "#456C63",
  samples = 64,
  max_depth = 4,
  integrator_type = "metal",
  preview = TRUE,
  interactive = TRUE,
  deferred_render = TRUE,
  denoise = TRUE,
  bloom = FALSE,
  plot_scene = FALSE
)
