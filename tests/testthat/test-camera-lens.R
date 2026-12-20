test_that("the complete catalog resolves under extdata/lenses", {
  catalog = camera_lenses_available()
  expect_true(all(startsWith(catalog$file, "lenses/")))
  extdata = system.file("extdata", package = "rayrender", mustWork = TRUE)
  paths = vapply(
    catalog$lens,
    resolve_lens_file,
    character(1),
    USE.NAMES = FALSE
  )
  expect_identical(
    normalizePath(paths, mustWork = TRUE),
    normalizePath(file.path(extdata, catalog$file), mustWork = TRUE)
  )
})

test_that("camera_lens uses the catalog gate and preserves a saved calibration size", {
  path = camera_lens("petzval")
  expect_identical(
    readRDS(path),
    readRDS(camera_lens("petzval", film_size = 55))
  )
  custom = camera_lens("petzval", film_size = 34)
  scaled = readRDS(camera_lens(custom, focal_length = 100))
  expect_equal(scaled$coefficients[1, 2] * 2000, 34, tolerance = 1e-6)
  expect_equal(scaled$optics[["focal_length"]], 100)
  expect_identical(
    readRDS(camera_lens(path, pupil = lens_pupil())),
    readRDS(path)
  )
  expect_error(camera_lens("round-85", pupil = list()), "lens_pupil")
  expect_error(camera_lens(path, ghosts = list(samples = 32L)), "lens_ghosts")
})

test_that("glass iris edits preserve calibration, adapters and all other settings", {
  original = camera_lens("split-petzval")
  shaped = camera_lens(original, pupil = lens_pupil(shape = "hexagon"))
  expect_identical(readRDS(shaped)$coefficients, readRDS(original)$coefficients)
  expect_equal(attr(read_lens_prescription(shaped), "iris_shape"), 6)
  scaled = camera_lens(shaped, focal_length = 105)
  expect_equal(attr(read_lens_prescription(scaled), "iris_shape"), 6)
  expect_identical(
    readRDS(camera_lens(shaped, pupil = lens_pupil(shape = "round"))),
    readRDS(original)
  )
  expect_error(
    camera_lens(original, pupil = lens_pupil(shape = 3, swirl = 2)),
    "analytic pupil"
  )
  expect_equal(
    readRDS(camera_lens(original, pupil = lens_pupil(f_number = 4)))$f_number,
    4
  )
  expect_error(
    camera_lens(original, pupil = lens_pupil(squeeze_axis = "vertical")),
    "adapter"
  )
  invalid = readRDS(shaped)
  invalid$iris_shape = 2
  saveRDS(invalid, shaped)
  expect_error(read_lens_prescription(shaped), "iris shape")
  invalid$iris_shape = 6
  invalid$prescription = invalid$prescription[invalid$prescription[, 1] != 0, ]
  saveRDS(invalid, shaped)
  expect_error(read_lens_prescription(shaped), "missing aperture stop")
})

test_that("pupil overrides compose with focal length and a front attachment", {
  pupil = lens_pupil(
    shape = "heart",
    f_number = 2,
    tilt = c(-1, 2),
    shift = c(3, 4),
    squeeze = 1.5,
    squeeze_axis = "vertical",
    swirl = 8,
    vignette = .4,
    curvature = -.02,
    spherical = .01,
    apodization = 2,
    obstruction = .1
  )
  path = camera_lens(
    "round-85",
    focal_length = 90,
    pupil = pupil,
    adapter = lens_adapter_split(power = .5)
  )
  p = readRDS(path)
  expect_equal(
    p$optics,
    c(focal_length = 90, back_focus = 90, f_number = 2, aperture = 45)
  )
  expect_equal(
    p$pupil,
    c(
      squeeze = 1.5,
      swirl = 8,
      vignette = .4,
      spherical = .01,
      curvature = -.02,
      apodization = 2,
      obstruction = .1,
      shape = -2,
      tilt_x = -1,
      tilt_y = 2,
      shift_x = 3,
      shift_y = 4
    )
  )
  expect_equal(p$split_diopter[["power"]], .5)
  expect_equal(
    attr(read_lens_prescription(path), "pupil_optics")[["squeeze"]],
    1 / 1.5
  )
  expect_identical(readRDS(camera_lens(path, pupil = lens_pupil())), p)
  changed = camera_lens(path, pupil = lens_pupil(shape = 9, swirl = 0))
  p$pupil[c("shape", "swirl")] = c(9, 0)
  expect_identical(readRDS(changed), p)
})

test_that("pupil shape names reproduce catalog plates and reject invalid settings", {
  plates = c(
    circle = 0,
    round = 0,
    triangle = 3,
    diamond = 4,
    hexagon = 6,
    star = -1,
    heart = -2,
    sieve = -3
  )
  for (name in names(plates)) {
    p = readRDS(camera_lens("round-85", pupil = lens_pupil(shape = name)))
    expect_equal(p$pupil[["shape"]], plates[[name]])
  }
  expect_error(lens_pupil(shape = "other"), "shape")
  expect_error(lens_pupil(shape = 4.5), "settings")
  expect_error(lens_pupil(f_number = 0), "f_number")
  expect_error(lens_pupil(obstruction = 1), "settings")
  expect_error(lens_pupil(apodization = -1), "settings")
  expect_error(lens_pupil(curvature = c(1, 2)), "curvature")
})

test_that("ghost settings distinguish omitted controls from explicit defaults", {
  options = lens_ghosts(128L, 0, 95, "trace")
  path = camera_lens("petzval", ghosts = options)
  saved = readRDS(path)
  expect_null(saved$ghosts$map)
  expect_identical(readRDS(camera_lens(path, ghosts = TRUE)), saved)
  expect_identical(readRDS(camera_lens(path, ghosts = lens_ghosts())), saved)
  edited = camera_lens(path, ghosts = lens_ghosts(strength = 1))
  saved$ghosts$strength = 1
  expect_identical(readRDS(edited), saved)
  bare = camera_lens(edited, ghosts = lens_ghosts(coating_nm = 0))
  saved$ghosts$coating_nm[] = 0
  expect_identical(readRDS(bare), saved)
  expect_error(lens_ghosts(samples = 1.5), "sample count")
  expect_error(lens_ghosts(strength = -1), "strength")
  expect_error(lens_ghosts(coating_nm = -1), "coating")
  expect_error(lens_ghosts(method = "unknown"), "arg")
  expect_error(
    camera_lens(path, ghosts = lens_ghosts(coating_nm = 1:2)),
    "thickness"
  )
})
