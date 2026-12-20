test_that("progressive physical camera previews preserve the view and composite ghosts once", {
  # Use the renderer's headless RGBA snapshot path to inspect linear-to-display
  # conversion without opening a desktop window.
  withr::local_options(list(cores = 3L))
  withr::local_envvar(c(
    DISPLAY = "",
    RAYRENDER_VOLUME_SNAPSHOT = tempfile(fileext = ".png")
  ))
  shots = list()
  local_mocked_bindings(
    has_gui_capability = function() FALSE,
    save_preview_snapshot = function(image, filename) {
      shots[[length(shots) + 1L]] <<- image
    },
    .package = "rayrender"
  )
  scene = sphere(y = -100, radius = .01, material = diffuse("black")) |>
    add_light(point_light(c(80, 20, -1000), intensity = 5e7))
  lens = camera_lens(
    "petzval",
    film_size = 55,
    ghosts = lens_ghosts(method = "trace", samples = 8195L)
  )
  render = function(profile, preview, samples) {
    set.seed(42)
    render_scene(
      scene,
      camera_description_file = profile,
      camera_flip_x = TRUE,
      film_size = 55,
      width = 83,
      height = 59,
      samples = samples,
      max_depth = 2,
      ambient_light = FALSE,
      lookfrom = c(0, 0, 0),
      lookat = c(0, 0, -1),
      focal_distance = 3,
      aperture = 19.7,
      transparent_background = TRUE,
      tonemap = "raw",
      bloom = FALSE,
      auto_exposure = FALSE,
      denoise = FALSE,
      preview = preview && .Platform$OS.type != "windows",
      interactive = preview,
      plot_scene = FALSE,
      progress = FALSE,
      integrator_type = "nee",
      backgroundhigh = "black",
      backgroundlow = "black"
    )
  }
  reference = render(lens, FALSE, 12)
  live = render(lens, TRUE, 12)
  render(camera_lens(lens, ghosts = FALSE), TRUE, 12)
  expect_length(shots, 3L)
  expect_gt(sum(reference[,, 1:3]), 0)
  expect_identical(live[,, 1:3], reference[,, 1:3])
  expect_identical(shots[[2]], shots[[1]])
  expect_gt(sum(shots[[2]][,, 1:3]), sum(shots[[3]][,, 1:3]))
  expect_identical(shots[[2]][,, 4], shots[[3]][,, 4])
  expect_identical(as.numeric(shots[[2]][,, 4]), as.numeric(live[,, 4]))
  # Preview snapshots use sqrt display encoding truncated to eight bits.
  expected = pmin(1, sqrt(live[,, 1:3]))
  expect_lte(max(abs(shots[[2]][,, 1:3] - expected)), 1 / 255 + 1e-6)
  # All modes use the same rays and conserve the RGB energy of the film.
  raw = camera_lens(lens, ghosts = lens_ghosts(reconstruction = "bilinear"))
  unfiltered = render(raw, FALSE, 12)
  expect_identical(render(raw, TRUE, 12)[,, 1:3], unfiltered[,, 1:3])
  expect_equal(
    colSums(reference[,, 1:3], dims = 2),
    colSums(unfiltered[,, 1:3], dims = 2),
    tolerance = 1e-6
  )
  expect_gt(max(unfiltered[,, 1]), max(reference[,, 1]))
  # A single batch still has an estimate from two groups of incoming rays.
  wavelet = camera_lens(lens, ghosts = lens_ghosts(reconstruction = "wavelet"))
  filtered = render(wavelet, FALSE, 12)
  expect_identical(render(wavelet, TRUE, 12)[,, 1:3], filtered[,, 1:3])
  expect_true(all(is.finite(filtered)) && min(filtered) >= 0)
  expect_equal(
    colSums(filtered[,, 1:3], dims = 2),
    colSums(unfiltered[,, 1:3], dims = 2),
    tolerance = 1e-6
  )
  expect_gt(max(abs(filtered[,, 1:3] - unfiltered[,, 1:3])), 0)
  expect_gt(max(abs(filtered[,, 1:3] - reference[,, 1:3])), 0)
})

test_that("ghost reconstruction inherits the profile setting and keeps the optical fit", {
  expect_error(lens_ghosts(reconstruction = "unknown"))
  lens = camera_lens("petzval", ghosts = TRUE)
  raw = camera_lens(lens, ghosts = lens_ghosts(reconstruction = "bilinear"))
  edited = camera_lens(raw, ghosts = lens_ghosts(samples = 112))
  expect_identical(readRDS(edited)$ghosts$reconstruction, "bilinear")
  expect_identical(readRDS(edited)$ghosts$map, readRDS(lens)$ghosts$map)
  reset = camera_lens(raw, ghosts = lens_ghosts(reconstruction = "adaptive"))
  expect_identical(readRDS(reset), readRDS(lens))
  wavelet = camera_lens(raw, ghosts = lens_ghosts(reconstruction = "wavelet"))
  edited = camera_lens(wavelet, ghosts = lens_ghosts(samples = 112))
  expect_identical(readRDS(edited)$ghosts$reconstruction, "wavelet")
  expect_identical(readRDS(edited)$ghosts$map, readRDS(lens)$ghosts$map)
  reset = camera_lens(
    wavelet,
    ghosts = lens_ghosts(reconstruction = "adaptive")
  )
  expect_identical(readRDS(reset), readRDS(lens))
})

test_that("starting a tilted preview preserves emitter sampling and the final ghost pass", {
  skip_on_os("windows")
  withr::local_envvar(c(DISPLAY = ""))
  withr::local_options(list(cores = 3L))
  local_mocked_bindings(
    has_gui_capability = function() FALSE,
    .package = "rayrender"
  )
  # Two area emitters require more batches than the four primary samples.
  # Finishing the remaining batches must reproduce a standalone exposure.
  scene = sphere(
    x = .42,
    y = 1.55,
    z = -2,
    radius = .021,
    material = light("white", intensity = 1e4)
  ) |>
    add_object(sphere(
      x = -.49,
      y = 1.42,
      z = -2.1,
      radius = .016,
      material = light("orange", intensity = 2e4)
    ))
  lens = camera_lens(
    "petzval",
    film_size = 55,
    ghosts = lens_ghosts(samples = 150003L, method = "trace")
  )
  render = function(preview) {
    set.seed(136)
    render_scene(
      scene,
      camera_description_file = lens,
      film_size = 55,
      width = 82,
      height = 57,
      samples = 4,
      max_depth = 2,
      lookfrom = c(.1, 1.52, 3),
      lookat = c(.1, 1.41, 0),
      focal_distance = 2.95,
      aperture = 19.7,
      ambient_light = FALSE,
      tonemap = "raw",
      bloom = FALSE,
      denoise = FALSE,
      preview = preview,
      interactive = TRUE,
      plot_scene = FALSE,
      progress = FALSE,
      integrator_type = "nee",
      backgroundlow = "black",
      backgroundhigh = "black"
    )
  }
  reference = render(FALSE)
  expect_gt(sum(reference[,, 1:3]), 0)
  expect_identical(render(TRUE)[,, 1:3], reference[,, 1:3])
  lens = camera_lens(lens, ghosts = lens_ghosts(reconstruction = "wavelet"))
  filtered = render(FALSE)
  expect_identical(render(TRUE)[,, 1:3], filtered[,, 1:3])
  expect_equal(
    colSums(filtered[,, 1:3], dims = 2),
    colSums(reference[,, 1:3], dims = 2),
    tolerance = 1e-6
  )
})
