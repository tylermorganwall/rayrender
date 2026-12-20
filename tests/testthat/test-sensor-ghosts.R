test_that("each glass pair survives enabling sensor reflections", {
  for (mounted in c(FALSE, TRUE)) {
    lens = camera_lens(
      "petzval",
      adapter = if (mounted) lens_adapter_anamorphic("vertical"),
      ghosts = lens_ghosts(method = "trace")
    )
    p = readRDS(lens)
    n = if (mounted) 11L else 7L
    count = choose(n, 2)
    glass = p$prescription
    sensor = c(52, 46, 30)
    sample = matrix(c(0, 0, 0, 0), 1)
    probe = function(spec, pair) {
      ghost_transfers_rcpp(glass, spec, sample, pair, 9.85, sensor)
    }
    spec = readRDS(camera_lens(
      lens,
      ghosts = lens_ghosts(sensor_reflectance = .02)
    ))$ghosts
    for (i in seq_len(count)) {
      original = probe(p$ghosts, i)
      expect_gt(original[1, 9], 0)
      expect_identical(probe(spec, i), original)
    }
    expect_error(probe(p$ghosts, count + 1), "Invalid ghost ray")
    for (i in seq_len(n)) {
      hit = probe(spec, count + i)
      expect_equal(as.numeric(hit[1, 1:2]), c(1, 0))
      expect_gt(hit[1, 9], 0)
    }
    expect_error(probe(spec, count + n + 1), "Invalid ghost ray")
  }
})

test_that("sensor returns preserve RGB power and follow the finite film at the working focus", {
  window = rbind(c(0, 2, 1.5, 40), c(0, 10, 1, 40))
  reflectance = c(.01, .02, .04)
  spec = list(
    version = 1L,
    axis = 0L,
    samples = 1L,
    strength = 1,
    coating_nm = c(0, 0),
    map = NULL,
    sensor_reflectance = reflectance
  )
  probe = function(pair, x = 0, slope = 0, rear = 10, width = 20) {
    ghost_transfers_rcpp(
      window,
      spec,
      matrix(c(x, 0, slope, 0), 1),
      pair,
      10,
      c(rear, width, 20)
    )
  }
  # Return from the farther face crosses the rear face twice more.
  expect_equal(
    as.numeric(probe(2)[1, 9:11]),
    reflectance * .04 * .96^4,
    tolerance = 1e-10
  )
  expect_equal(
    as.numeric(probe(3)[1, 9:11]),
    reflectance * .04 * .96^2,
    tolerance = 1e-10
  )
  expect_equal(probe(3, x = 1.01, width = 2)[1, 1], 0)
  expect_equal(probe(3, x = .99, width = 2)[1, 1], 1)
  # Plane reflections preserve the x slope. The round trip moves the
  # second rear-plane hit by twice the film spacing times that slope.
  a = probe(3, slope = .04, rear = 10)
  b = probe(3, slope = .04, rear = 15)
  expect_equal(b[1, 3] - a[1, 3], .4, tolerance = 1e-10)
  expect_equal(a[1, 5], .04, tolerance = 1e-10)
  angle = 3 * pi / 180
  attr(window, "iris_controls") = c(1, 0, 0, 0, 0, 0, tan(angle), 0, 0, 0)
  tilted = probe(3)
  expect_equal(tilted[1, 5], tan(2 * angle), tolerance = 1e-6)
  expect_equal(tilted[1, 3], 10 * tan(2 * angle), tolerance = 1e-6)
  attr(window, "iris_controls") = c(1, 0, 0, 0, 0, 0, 0, 0, 2, 0)
  expect_equal(probe(3, width = 2)[1, 1], 0)
  expect_equal(probe(3, x = -2, width = 2)[1, 1], 1)
})

test_that("each crossing on a sensor path applies iris transmission", {
  plate = rbind(c(0, 5, 1.5, 40), c(0, 5, 0, 20), c(0, 10, 1, 40))
  spec = list(
    version = 1L,
    axis = 0L,
    samples = 1L,
    strength = 1,
    coating_nm = numeric(3),
    map = NULL,
    sensor_reflectance = .03
  )
  probe = function(i) {
    ghost_transfers_rcpp(plate, spec, matrix(0, 1, 4), i, 10, c(10, 20, 20))[
      1,
      9
    ]
  }
  clear = vapply(2:3, probe, numeric(1))
  attr(plate, "iris_mask") = matrix(.5, 2, 2)
  expect_equal(vapply(2:3, probe, numeric(1)) / clear, c(.5^3, .5))
})

test_that("sensor settings are optional, validated and independent of glass fits", {
  for (value in list(-1, Inf, NA_real_, c(0, 1), c(1, 0, 2), matrix(1), NULL)) {
    expect_error(lens_ghosts(sensor_reflectance = value), "sensor_reflectance")
  }
  original = camera_lens("petzval", ghosts = TRUE)
  path = camera_lens(original, ghosts = lens_ghosts(sensor_reflectance = .02))
  expect_identical(readRDS(path)$ghosts$map, readRDS(original)$ghosts$map)
  edited = camera_lens(path, ghosts = lens_ghosts(samples = 128))
  expect_equal(readRDS(edited)$ghosts$sensor_reflectance, .02)
  expect_identical(
    readRDS(camera_lens(path, ghosts = lens_ghosts(sensor_reflectance = 0))),
    readRDS(original)
  )
  expect_identical(readRDS(camera_lens(path, ghosts = TRUE)), readRDS(path))
})

test_that("the rendered sensor pass adds to the glass image in linear light", {
  withr::local_options(list(cores = 2L))
  lens = camera_lens("petzval", ghosts = lens_ghosts(samples = 4096L))
  scene = sphere(y = -100, radius = .01) |>
    add_light(point_light(c(80, 20, -1000), intensity = 1e6))
  render = function(reflectance, method = "polynomial", engine = "nee") {
    set.seed(912)
    path = camera_lens(
      lens,
      ghosts = lens_ghosts(sensor_reflectance = reflectance, method = method)
    )
    render_scene(
      scene,
      camera_description_file = path,
      lookfrom = c(0, 0, 0),
      lookat = c(0, 0, -1),
      focal_distance = 2.88,
      film_size = 55,
      width = 48,
      height = 32,
      samples = 4,
      max_depth = 2,
      integrator_type = engine,
      ambient_light = FALSE,
      backgroundlow = "black",
      backgroundhigh = "black",
      tonemap = "raw",
      bloom = FALSE,
      denoise = FALSE,
      preview = FALSE,
      progress = FALSE,
      plot_scene = FALSE
    )
  }
  glass = render(0)[,, 1:3]
  extra = render(c(.02, 0, .01))[,, 1:3] - glass
  expect_gt(sum(glass), 0)
  expect_gt(sum(extra[,, 1]), 0)
  expect_equal(sum(abs(extra[,, 2])), 0)
  expect_equal(
    as.numeric(extra[,, 1]),
    2 * as.numeric(extra[,, 3]),
    tolerance = 1e-6
  )
  exact = render(c(.02, 0, .01), "trace")[,, 1:3] - render(0, "trace")[,, 1:3]
  expect_equal(as.numeric(extra), as.numeric(exact), tolerance = 1e-6)
  device = suppressWarnings(render(c(.02, 0, .01), engine = "metal"))
  if (!isTRUE(attr(device, "wavefront")$used)) {
    skip("Metal runtime unavailable")
  }
  expect_equal(
    as.numeric(device[,, 1:3]),
    as.numeric(glass + extra),
    tolerance = 1e-6
  )
})
