test_that("polynomial transport follows the original lens at held-out film and pupil samples", {
  stops = c(
    "50mm" = 17.1,
    wide = 8.756,
    fisheye = 6.08,
    telephoto = 40.5,
    petzval = 19.7
  )
  for (name in names(stops)) {
    diagonal = if (name == "petzval") 55 else 22
    path = camera_lens(name, film_size = diagonal)
    lens = read_lens_prescription(path)
    # Reuse one calibration at full aperture, stopped down, and at a larger
    # film diagonal and optical scale. The last setting exercises extrapolation.
    for (i in 1:3) {
      stats = compare_polynomial_lens_rcpp(
        lens,
        diagonal * c(1, 1, 1.25)[i],
        c(10, 2.88, 5.33)[i],
        stops[[name]] * c(1, .45, 1)[i],
        c(1, 1, 2.6)[i],
        100000L
      )
      expect_equal(unname(stats["mismatches"]), 0, info = name)
      expect_gt(stats["fitted"] / stats["transmitted"], .25)
      expect_lt(stats["max_direction"], 6e-5)
      expect_lt(stats["max_position"], 5e-6)
      if (i == 2) expect_gt(stats["blocked"], 0)
    }
  }
})

test_that("glass masks stay fixed in camera coordinates on held-out rays", {
  base = camera_lens("telephoto", film_size = 43.3)
  probe = function(shape, diameter) {
    path = camera_lens(base, pupil = lens_pupil(shape = shape))
    stats = compare_polynomial_lens_rcpp(
      read_lens_prescription(path),
      43.3,
      3.535,
      diameter,
      1.15,
      30000L
    )
    expect_equal(unname(stats["mismatches"]), 0, info = shape)
    expect_gt(stats["fitted"] / stats["transmitted"], .25)
    unname(stats["transmitted"])
  }
  for (diameter in c(40.5, 24.3)) {
    circle = probe("circle", diameter)
    for (shape in c(
      "triangle",
      "diamond",
      "hexagon",
      "heart",
      "star",
      "sieve"
    )) {
      ratio = probe(shape, diameter) / circle
      expect_lt(ratio, .95)
      expect_gt(ratio, .3)
      # At the smaller stop nearly all of the regular hexagon is clear.
      if (shape == "hexagon" && diameter == 24.3) {
        expect_lt(abs(ratio - 3 * sqrt(3) / (2 * pi)), .025)
      }
    }
  }
})

test_that("a saved custom polynomial profile is self-contained", {
  source = tempfile(fileext = ".lens")
  file.copy(resolve_lens_file("petzval"), source)
  path = camera_lens(source)
  unlink(source)
  expect_equal(ncol(read_lens_prescription(path)), 4L)
  expect_error(camera_lens("wide", film_size = 0))
  expect_error(camera_lens("wide", filename = tempfile()), "rrlens")
  profile = readRDS(path)
  profile$coefficients[1, 1] = NaN
  saveRDS(profile, path)
  expect_error(
    compare_polynomial_lens_rcpp(
      read_lens_prescription(path),
      22,
      10,
      1,
      1,
      5L
    ),
    "Invalid version"
  )
  saveRDS(list(version = 99L), path)
  expect_error(read_lens_prescription(path), "Invalid polynomial")
})

test_that("animation uses saved polynomial optics across a focus change", {
  profile = camera_lens("petzval", film_size = 55)
  motion = generate_camera_motion(
    list(c(0, 0, 4), c(0, 0, 4)),
    frames = 2,
    type = "linear",
    progress = FALSE
  )
  motion$focal = c(4, 6)
  motion$aperture = c(19.7, 8)
  frames = render_animation(
    sphere(material = light("white")),
    camera_motion = motion,
    camera_description_file = profile,
    film_size = 55,
    width = 24,
    height = 24,
    samples = 8,
    integrator_type = "nee",
    max_depth = 2,
    preview = FALSE,
    progress = FALSE,
    plot_scene = FALSE,
    bloom = FALSE,
    denoise = FALSE
  )
  expect_length(frames, 2)
  expect_true(all(vapply(
    frames,
    function(frame) all(is.finite(frame)) && max(frame[,, 1]) > 0,
    logical(1)
  )))
})

test_that("Metal evaluates the same polynomial optic as the CPU", {
  skip_on_cran()
  skip_on_os(c("linux", "windows"))
  profile = camera_lens("petzval", film_size = 55)
  args = list(
    scene = sphere(x = -.4, radius = .3, material = light("white")) |>
      add_object(sphere(x = .5, z = -4, radius = .31, material = light("red"))),
    lookfrom = c(0, 0, 4),
    lookat = c(0, 0, 0),
    focal_distance = 3,
    camera_description_file = profile,
    aperture = 19.7,
    camera_scale = 2.6,
    film_size = 55,
    width = 48,
    height = 32,
    samples = 256,
    plot_scene = FALSE,
    preview = FALSE,
    progress = FALSE,
    bloom = FALSE,
    denoise = FALSE,
    ambient_light = FALSE,
    backgroundhigh = "black",
    backgroundlow = "black"
  )
  set.seed(123)
  gpu = suppressWarnings(do.call(
    render_scene,
    c(args, list(integrator_type = "metal"))
  ))
  if (!isTRUE(attr(gpu, "wavefront")$used)) {
    skip("Metal unavailable")
  }
  set.seed(123)
  cpu = do.call(render_scene, c(args, list(integrator_type = "nee")))
  expect_lt(abs(sum(gpu[,, 1:3]) / sum(cpu[,, 1:3]) - 1), .04)
  expect_equal(attr(gpu, "wavefront")$discarded_paths, 0)
})

test_that("CPU and Metal produce the same off-axis shaped glass highlight", {
  skip_on_cran()
  skip_if_not(cpp_has_metal(), "Metal unavailable")
  # An off-axis triangle reveals a rotated or mirrored stop even when
  # the transmitted flux is unchanged.
  path = camera_lens(
    "telephoto",
    film_size = 45,
    focal_distance = 5,
    pupil = lens_pupil(shape = "triangle")
  )
  spot = function(backend) {
    set.seed(211)
    image = render_scene(
      sphere(
        x = .24,
        y = .11,
        z = -8,
        radius = .021,
        material = light("white")
      ),
      camera_description_file = path,
      aperture = 40.5,
      film_size = 43.3,
      camera_scale = 1.15,
      lookfrom = c(0, 0, 0),
      lookat = c(0, 0, -1),
      focal_distance = 3.535,
      width = 96,
      height = 64,
      samples = 512,
      sample_method = "sobol",
      min_variance = 0,
      max_depth = 2,
      integrator_type = backend,
      ambient_light = FALSE,
      backgroundhigh = "black",
      backgroundlow = "black",
      denoise = FALSE,
      bloom = FALSE,
      tonemap = "raw",
      plot_scene = FALSE,
      preview = FALSE,
      progress = FALSE
    )
    if (backend == "metal") {
      expect_true(attr(image, "wavefront")$used)
    }
    image[,, 1]
  }
  cpu = spot("nee")
  gpu = spot("metal")
  expect_lt(abs(sum(gpu) / sum(cpu) - 1), .05)
  # Total variation compares normalized spots independently of exposure.
  expect_lt(sum(abs(gpu / sum(gpu) - cpu / sum(cpu))) / 2, .1)
})

test_that("glass catalog designs resolve with their full-open stop and nominal focal length", {
  catalog = camera_lenses_available()
  expect_equal(anyDuplicated(catalog$lens), 0L)
  catalog = catalog[catalog$model == "spherical glass", ]
  for (i in seq_len(nrow(catalog))) {
    p = read_lens_prescription(resolve_lens_file(catalog$lens[i]))
    expect_equal(
      unname(p[p[, 1] == 0, 4]),
      catalog$aperture[i],
      tolerance = 1e-6
    )
    expect_lt(
      abs(paraxial_lens(p)[["focal_length"]] - catalog$focal_length[i]),
      .5
    )
  }
})

test_that("zoom changes air gaps while a scaled prime preserves its relative aperture", {
  native = read_lens_prescription(resolve_lens_file("zoom"))
  for (f in c(31, 38.5, 52, 70, 87)) {
    profile = readRDS(camera_lens("zoom", focal_length = f))
    zoom = profile$prescription
    expect_equal(unname(profile$optics["aperture"]), 13.8)
    expect_equal(unname(profile$optics["focal_length"]), f, tolerance = 1e-8)
    expect_equal(
      unname(paraxial_lens(zoom)["focal_length"]),
      f,
      tolerance = 1e-8
    )
    expect_identical(zoom[, c(1, 3, 4)], native[, c(1, 3, 4)])
    fixed = setdiff(seq_len(nrow(zoom)), c(4L, 10L, nrow(zoom)))
    expect_identical(zoom[fixed, 2], native[fixed, 2])
    expect_gt(min(zoom[, 2]), 0)
  }
  expect_error(camera_lens("zoom", focal_length = 90), "31 to 87")
  expect_error(camera_lens("zoom", focal_length = NA_real_), "finite")
  prime = readRDS(camera_lens("petzval", focal_length = 135))$prescription
  original = read_lens_prescription(resolve_lens_file("petzval"))
  expect_equal(paraxial_lens(prime)[["focal_length"]], 135)
  expect_equal(
    paraxial_lens(prime)[["f_number"]],
    paraxial_lens(original)[["f_number"]]
  )
  expect_equal(prime[, 3], original[, 3])
})

test_that("new primes and three zoom settings agree with independently traced glass rays", {
  catalog = camera_lenses_available()
  types = c("triplet", "fast-normal", "tessar", "meniscus", rep("zoom", 3))
  for (i in seq_along(types)) {
    s = catalog[match(types[i], catalog$lens), ]
    path = camera_lens(
      s$lens,
      film_size = s$film_size,
      focal_distance = 3,
      focal_length = if (s$lens == "zoom") c(31, 52, 87)[i - 4L] else NULL
    )
    p = read_lens_prescription(path)
    for (fraction in c(1, .5)) {
      a = compare_polynomial_lens_rcpp(
        p,
        s$film_size,
        if (fraction == 1) 3 else 5.33,
        s$aperture * fraction,
        2.6,
        50000L
      )
      expect_equal(unname(a["mismatches"]), 0, info = s$lens)
      expect_gt(a["fitted"], 0)
      expect_lt(a["max_direction"], 6e-5)
      expect_lt(a["max_position"], 1e-5)
    }
  }
})
