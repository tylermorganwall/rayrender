test_that("split attachments reuse the saved fit and round-trip independently", {
  base = camera_lens("50mm")
  original = readRDS(base)
  path = camera_lens(
    base,
    adapter = lens_adapter_split(.5, angle = -90, offset = 6)
  )
  filter = readRDS(path)
  expect_identical(filter$coefficients, original$coefficients)
  expect_identical(readRDS(base), original)
  expect_equal(
    attr(read_lens_prescription(path), "split_diopter"),
    c(power = .5, angle = 270, offset = 6, distance = 50)
  )
  other = camera_lens(path, adapter = lens_adapter_split(1, distance = 100))
  expect_equal(
    readRDS(other)$split_diopter,
    c(power = 1, angle = 0, offset = 0, distance = 100)
  )
  expect_identical(readRDS(camera_lens(path)), filter)
  expect_identical(readRDS(camera_lens(path, adapter = NULL)), original)
  expect_error(lens_adapter_split(-1), "nonnegative")
  expect_error(lens_adapter_split(offset = NA_real_), "finite")
  expect_error(lens_adapter_split(angle = 1:2), "scalar")
  expect_error(lens_adapter_anamorphic("diagonal"), "horizontal")
  expect_error(
    camera_lens(base, adapter = list(power = 1)),
    "lens_adapter_split"
  )
  filter$split_diopter = c(1, 0, 0, 50)
  saveRDS(filter, path)
  expect_error(read_lens_prescription(path), "diopter")
})

test_that("exchanging front attachments preserves the objective and its calibration", {
  base = camera_lens("petzval", film_size = 55)
  front = camera_lens(
    base,
    adapter = lens_adapter_anamorphic("vertical"),
    ghosts = lens_ghosts(method = "trace")
  )
  filter = lens_adapter_split(.25, angle = 90)
  inherited = readRDS(camera_lens(front, adapter = filter))
  expect_equal(inherited$ghosts$axis, 0L)
  expect_equal(
    length(inherited$ghosts$coating_nm),
    nrow(inherited$prescription)
  )
  split = camera_lens(front, adapter = filter, ghosts = FALSE)
  expect_identical(
    readRDS(split),
    readRDS(camera_lens(base, adapter = filter))
  )
  expect_null(attr(read_lens_prescription(split), "adapter_axis"))
  restored = camera_lens(
    split,
    adapter = lens_adapter_anamorphic("vertical"),
    ghosts = lens_ghosts(method = "trace")
  )
  expect_identical(readRDS(restored), readRDS(front))
  expect_null(attr(read_lens_prescription(restored), "split_diopter"))
})

# Two identical near red points and two distant green points. Each image
# half contains one of each, so the blur on one side is its own control.
render_diopter_points = function(profile, backend = "nee") {
  scene = do.call(
    rbind,
    lapply(c(-1, 1), function(side) {
      sphere(
        x = side * .34,
        y = .13,
        z = -2,
        radius = .008,
        material = light("red", intensity = 3)
      ) |>
        add_object(sphere(
          x = side * 1.02,
          y = -.39,
          z = -6,
          radius = .024,
          material = light("green", intensity = 3)
        ))
    })
  )
  set.seed(414)
  render_scene(
    scene,
    camera_description_file = profile,
    film_size = 55,
    camera_scale = 2.6,
    aperture = 16,
    lookfrom = c(0, 0, 0),
    lookat = c(0, 0, -1),
    focal_distance = 6,
    width = 120,
    height = 80,
    samples = 128,
    sample_method = "sobol",
    max_depth = 2,
    min_variance = 0,
    integrator_type = backend,
    ambient_light = FALSE,
    backgroundhigh = "black",
    backgroundlow = "black",
    preview = FALSE,
    progress = FALSE,
    plot_scene = FALSE,
    tonemap = "raw",
    denoise = FALSE,
    bloom = FALSE
  )
}

diopter_spot_radii = function(image) {
  halves = split(
    seq_len(dim(image)[2]),
    rep(c("left", "right"), each = dim(image)[2] / 2)
  )
  vapply(
    1:2,
    function(channel) {
      vapply(
        halves,
        function(columns) {
          spot = image[, columns, channel]
          weights = spot / sum(spot)
          dx = col(spot) - sum(weights * col(spot))
          dy = row(spot) - sum(weights * row(spot))
          sqrt(sum(weights * (dx^2 + dy^2)))
        },
        numeric(1)
      )
    },
    numeric(2)
  )
}

test_that("the near and far spots resolve on opposite sides and rotate with the filter", {
  base = camera_lens("petzval", film_size = 55)
  reference = render_diopter_points(base)
  bare = diopter_spot_radii(reference)
  right_lens = camera_lens(
    base,
    adapter = lens_adapter_split(.48, distance = 220)
  )
  left_lens = camera_lens(
    base,
    adapter = lens_adapter_split(.48, angle = 180, distance = 220)
  )
  right = diopter_spot_radii(render_diopter_points(right_lens))
  left = diopter_spot_radii(render_diopter_points(left_lens))
  expect_equal(right[1, ], bare[1, ], tolerance = .02)
  expect_equal(left[2, ], bare[2, ], tolerance = .02)
  expect_lt(right[2, 1], .75 * bare[2, 1])
  expect_lt(left[1, 1], .75 * bare[1, 1])
  expect_gt(right[2, 2], 1.6 * bare[2, 2])
  expect_gt(left[1, 2], 1.6 * bare[1, 2])
  for (profile in c(
    camera_lens(base, adapter = lens_adapter_split(0)),
    camera_lens(base, adapter = lens_adapter_split(.48, offset = 10000))
  )) {
    expect_equal(
      as.numeric(render_diopter_points(profile)),
      as.numeric(reference),
      tolerance = 0
    )
  }
})

test_that("Metal resolves both split-diopter focus planes", {
  skip_on_cran()
  skip_on_os(c("linux", "windows"))
  lens = camera_lens(
    "petzval",
    film_size = 55,
    adapter = lens_adapter_split(.48, distance = 220)
  )
  gpu = suppressWarnings(render_diopter_points(lens, "metal"))
  if (!isTRUE(attr(gpu, "wavefront")$used)) {
    skip("Metal unavailable")
  }
  cpu = render_diopter_points(lens)
  expect_lt(max(abs(diopter_spot_radii(gpu) - diopter_spot_radii(cpu))), .2)
  expect_equal(attr(gpu, "wavefront")$discarded_paths, 0)
})
