test_that("two reflections through a plane glass plate follow Fresnel power", {
  glass = rbind(c(0, 2, 1.5, 20), c(0, 10, 1, 20))
  spec = list(
    version = 1L,
    axis = 0L,
    samples = 1L,
    strength = 1,
    coating_nm = c(0, 0),
    map = NULL
  )
  axial = matrix(c(1, 2, 0, 0), nrow = 1)
  probe = function(glass, spec) {
    ghost_transfers_rcpp(glass, spec, axial, 1L, Inf)
  }
  bare = probe(glass, spec)
  expect_equal(as.numeric(bare[1, 1:6]), c(1, 0, 1, 2, 0, 0))
  expect_equal(
    as.numeric(bare[1, 9:11]),
    rep(.96^2 * .04^2, 3),
    tolerance = 1e-11
  )
  spec$coating_nm[] = 550 / (4 * 1.38)
  coated = probe(glass, spec)[1, 9:11]
  reflectance = ((1.5 - 1.38^2) / (1.5 + 1.38^2))^2
  expect_equal(
    coated[2],
    (1 - reflectance)^2 * reflectance^2,
    tolerance = 1e-10
  )
  expect_lt(coated[2], min(coated[c(1, 3)]))
  glass[1, 3] = 1
  spec$coating_nm[] = 0
  expect_equal(as.numeric(probe(glass, spec)[1, 9:11]), numeric(3))
})

test_that("a shaped iris clips every crossing of a double reflection", {
  # Parallel faces at 0 and 10 mm. Snell's law gives the entrance slope
  # needed to advance x by d mm in each 5 mm segment of the plate.
  plate = rbind(c(0, 5, 1.5, 40), c(0, 5, 0, 20), c(0, 10, 1, 40))
  slope = function(d) 1.5 * d / sqrt(25 - 1.25 * d^2)
  rays = rbind(
    c(3, 0, slope(1), 0), # 4, 6, 8 mm
    c(-2, 0, slope(2), 0), # 0, 4, 8 mm
    c(9, 0, -slope(1), 0), # 8, 6, 4 mm
    c(7, 0, 0, 0),
    c(0, 0, 0, 0)
  )
  spec = list(
    version = 1L,
    axis = 0L,
    samples = 1L,
    strength = 1,
    coating_nm = numeric(3),
    map = NULL
  )
  transfer = function() ghost_transfers_rcpp(plate, spec, rays, 1L, 10)[, 1]
  expect_equal(transfer(), rep(1, 5))
  # Only 4 mm falls in the opaque band between the central and outer holes.
  attr(plate, "iris_shape") = -3
  expect_equal(transfer(), c(0, 0, 0, 1, 1))
})

test_that("saved Petzval and cylindrical ghost transfers agree with traced rays", {
  set.seed(292)
  n = 512
  theta = runif(n, 0, 2 * pi)
  radius = sqrt(runif(n)) * 13
  rays = cbind(
    radius * cos(theta),
    radius * sin(theta),
    runif(n, -.16, .16),
    runif(n, -.16, .16)
  )
  for (axis in c("none", "vertical")) {
    path = camera_lens(
      "petzval",
      film_size = 55,
      adapter = if (axis != "none") lens_adapter_anamorphic(axis),
      ghosts = TRUE
    )
    p = readRDS(path)
    exact = p$ghosts
    exact["map"] = list(NULL)
    fitted_count = 0
    # Include reflections in the stationary rear cylinder and objective.
    # Pairs returning to either moving front surface must use exact tracing.
    pairs = c(1L, 3L, 7L, 14L, 21L)
    if (axis == "vertical") {
      pairs = c(pairs, 6L, 10L, 20L, 55L)
      expect_identical(p$ghosts$map$first_surface, 2L)
    }
    for (pair in pairs) {
      a = ghost_transfers_rcpp(p$prescription, p$ghosts, rays, pair, 9.85)
      b = ghost_transfers_rcpp(p$prescription, exact, rays, pair, 9.85)
      if (axis == "vertical" && pair %in% c(1L, 3L, 7L)) {
        expect_identical(a, b)
      }
      expect_equal(a[, 1], b[, 1])
      keep = a[, 1] == 1
      fitted_count = fitted_count + sum(a[keep, 2])
      if (any(keep)) {
        expect_lt(max(abs(a[keep, 3:4] - b[keep, 3:4])), .05)
        expect_lt(max(abs(a[keep, 5:6] - b[keep, 5:6])), .0006)
        expect_lt(
          sum(abs(a[keep, 9:11] - b[keep, 9:11])) / sum(b[keep, 9:11]),
          .004
        )
      }
    }
    expect_gt(fitted_count, 0)
    if (axis == "vertical") {
      # A saved whole-converter fit has different inputs. Loading it must
      # use the geometric path until the profile is recalibrated.
      legacy = p$ghosts
      legacy$map$first_surface = NULL
      expect_identical(
        ghost_transfers_rcpp(p$prescription, legacy, rays, 6L, 9.85),
        ghost_transfers_rcpp(p$prescription, exact, rays, 6L, 9.85)
      )
    }
    shaped = camera_lens(path, pupil = lens_pupil(shape = "triangle"))
    expect_identical(readRDS(shaped)$ghosts$map, p$ghosts$map)
    glass = read_lens_prescription(shaped)
    for (pair in c(1L, 7L, 14L)) {
      a = ghost_transfers_rcpp(glass, p$ghosts, rays, pair, 9.85)
      b = ghost_transfers_rcpp(glass, exact, rays, pair, 9.85)
      expect_equal(a[, 1], b[, 1])
    }
    # Outside the calibrated angular domain the geometric path is evaluated.
    oblique = matrix(c(1, 1, .7, -.6), nrow = 1)
    expect_identical(
      ghost_transfers_rcpp(p$prescription, p$ghosts, oblique, 1, 9.85),
      ghost_transfers_rcpp(p$prescription, exact, oblique, 1, 9.85)
    )
    if (axis == "none") {
      changed = readRDS(camera_lens(
        path,
        ghosts = lens_ghosts(samples = 64, strength = 0)
      ))
      expect_identical(changed$ghosts$map, p$ghosts$map)
      expect_equal(changed$ghosts$samples, 64)
      expect_equal(changed$ghosts$strength, 0)
      split = readRDS(camera_lens(path, adapter = lens_adapter_split()))
      expect_identical(split$ghosts$map, p$ghosts$map)
    }
  }
  expect_error(
    camera_lens("anamorphic-160", ghosts = TRUE),
    "glass prescription"
  )
  split = camera_lens("petzval", adapter = lens_adapter_split())
  expect_equal(readRDS(camera_lens(split, ghosts = TRUE))$ghosts$axis, 0L)
})

test_that("the front attachment survives disabling ghosts and loading legacy profiles", {
  base = camera_lens("petzval", film_size = 55)
  front = camera_lens(base, adapter = lens_adapter_anamorphic("vertical"))
  controls = lens_ghosts(
    method = "trace",
    coating_nm = 95,
    strength = 0,
    samples = 64L
  )
  fitted = camera_lens(front, ghosts = controls)
  expect_identical(
    readRDS(fitted),
    readRDS(camera_lens(
      base,
      adapter = lens_adapter_anamorphic("vertical"),
      ghosts = controls
    ))
  )
  expect_identical(readRDS(front)$coefficients, readRDS(base)$coefficients)
  expect_null(readRDS(front)$ghosts)
  expect_error(
    camera_lens(base, ghosts = list(budget = 2)),
    "lens_ghosts"
  )
  expect_error(camera_lens(base, ghosts = NA), "TRUE, FALSE")
  expect_error(
    camera_lens("round-85", adapter = lens_adapter_anamorphic("vertical")),
    "glass prescription"
  )

  # Profiles written before adapter_axis stored the orientation in the reflection table.
  legacy = readRDS(fitted)
  legacy$adapter_axis = NULL
  old = tempfile(fileext = ".rrlens")
  saveRDS(legacy, old)
  off = camera_lens(old, ghosts = FALSE)
  expect_identical(readRDS(off), readRDS(front))
  rotated = camera_lens(old, adapter = lens_adapter_anamorphic("horizontal"))
  expect_identical(readRDS(rotated)$ghosts$coating_nm, legacy$ghosts$coating_nm)
  unmounted = camera_lens(rotated, adapter = NULL)
  base_coatings = legacy$ghosts$coating_nm[-(1:4)]
  expect_identical(readRDS(unmounted)$ghosts$coating_nm, base_coatings)
  remounted = camera_lens(
    unmounted,
    adapter = lens_adapter_anamorphic("vertical")
  )
  expect_identical(
    readRDS(remounted)$ghosts$coating_nm,
    c(rep(0, 4), base_coatings)
  )
  bare = camera_lens(off, adapter = NULL)
  expect_identical(readRDS(bare), readRDS(base))

  # The same off-axis emitter must land on the same pixels in all three vertical assemblies.
  scene = sphere(x = .32, y = -.12, radius = .15, material = light("white"))
  photograph = function(path) {
    set.seed(214)
    image = render_scene(
      scene,
      camera_description_file = path,
      lookfrom = c(0, 0, 3),
      lookat = c(0, 0, 0),
      focal_distance = 3,
      film_size = 55,
      aperture = 19.7,
      width = 48,
      height = 48,
      samples = 32,
      integrator_type = "nee",
      ambient_light = FALSE,
      backgroundlow = "black",
      backgroundhigh = "black",
      tonemap = "raw",
      bloom = FALSE,
      denoise = FALSE,
      parallel = FALSE,
      max_depth = 2,
      progress = FALSE,
      plot_scene = FALSE,
      preview = FALSE
    )
    image[,, 1]
  }
  direct = photograph(front)
  expect_gt(sum(direct), 0)
  expect_identical(photograph(old), direct)
  expect_identical(photograph(off), direct)
  expect_gt(sum(abs(photograph(bare) - direct)), .01 * sum(direct))
})

test_that("off-screen lights produce ghosts that obey visibility and follow focus", {
  eye = c(0, 0, 1)
  lamp = eye + c(-100 * tan(14 * pi / 180), 0, -100)
  backdrop = sphere(y = -100, radius = .01, material = diffuse("black"))
  scene = add_light(backdrop, point_light(lamp, intensity = 10000))
  lens = camera_lens(
    "petzval",
    film_size = 55,
    ghosts = lens_ghosts(method = "trace")
  )
  off = camera_lens(lens, ghosts = FALSE)
  common = list(
    scene = scene,
    width = 60,
    height = 40,
    samples = 4,
    max_depth = 2,
    film_size = sqrt(36^2 + 24^2),
    ambient_light = FALSE,
    backgroundhigh = "black",
    backgroundlow = "black",
    integrator_type = "nee",
    preview = FALSE,
    plot_scene = FALSE,
    progress = FALSE,
    denoise = FALSE,
    bloom = FALSE,
    tonemap = "raw"
  )
  still = function(cam, subject = scene, focus = 4) {
    args = common
    args$scene = subject
    args$camera_description_file = cam
    do.call(
      render_scene,
      c(
        args,
        list(
          lookfrom = eye,
          lookat = c(0, 0, 0),
          aperture = 19.7,
          focal_distance = focus
        )
      )
    )[,, 1:3]
  }
  first = still(lens)
  expect_gt(sum(first), 0)
  expect_lt(max(abs(still(off))), 1e-12)
  midway = (eye + lamp) / 2
  blocker = sphere(
    x = midway[1],
    y = midway[2],
    z = midway[3],
    radius = 2,
    material = diffuse("black")
  )
  expect_lt(max(abs(still(lens, add_object(scene, blocker)))), 1e-12)
  motion = generate_camera_motion(
    list(eye, eye),
    frames = 2,
    type = "linear",
    progress = FALSE
  )
  motion$focal = c(4, 2)
  motion$aperture = 19.7
  args = c(common, list(camera_motion = motion, camera_description_file = lens))
  movie = do.call(render_animation, args)
  expect_equal(
    as.numeric(movie[[1]][,, 1:3]),
    as.numeric(first),
    tolerance = 1e-7
  )
  expect_equal(
    as.numeric(movie[[2]][,, 1:3]),
    as.numeric(still(lens, focus = 2)),
    tolerance = 1e-7
  )
  expect_gt(sum(abs(movie[[1]] - movie[[2]])), .01 * sum(first))
  output = tempfile("ghost-frames-")
  dir.create(output)
  on.exit(unlink(output, recursive = TRUE))
  file_pattern = file.path(output, "frame-%02d.png")
  do.call(
    render_animation,
    c(args, list(filename = file_pattern, async_write = TRUE))
  )
  reference = file.path(output, "still.png")
  rayimage::ray_write_image(movie[[2]], reference)
  expect_identical(
    unname(tools::md5sum(sprintf(file_pattern, 2))),
    unname(tools::md5sum(reference))
  )
})

test_that("a saved ghost-enabled zoom keeps its moving lens groups", {
  profile = camera_lens(
    "zoom",
    film_size = 43.3,
    ghosts = lens_ghosts(method = "trace", coating_nm = 95)
  )
  zoomed = readRDS(camera_lens(profile, focal_length = 70))
  reference = readRDS(camera_lens("zoom", focal_length = 70))
  expect_equal(zoomed$prescription, reference$prescription)
  expect_equal(zoomed$ghosts, readRDS(profile)$ghosts)
})

test_that("finite emissive instances and sky disks reach the reflected sensor image", {
  lens = camera_lens(
    "petzval",
    film_size = 55,
    adapter = lens_adapter_anamorphic("vertical"),
    ghosts = lens_ghosts(method = "trace")
  )
  off = camera_lens(lens, ghosts = FALSE)
  direction = c(-tan(14 * pi / 180), 0, -1)
  # Ghost tracing must also find emitters explicitly excluded from CPU direct-light sampling.
  lamp = create_instances(
    sphere(
      radius = .022,
      material = light("red", intensity = 3000, importance_sample = FALSE)
    ),
    x = direction[1] * 4,
    y = 0,
    z = -4
  )
  disk = add_infinite_light(
    sphere(y = -100, radius = .01),
    disk_light(
      color = "red",
      intensity = 1e4,
      direction = direction,
      angular_diameter = .5
    )
  )
  photograph = function(subject, camera) {
    set.seed(111)
    render_scene(
      subject,
      camera_description_file = camera,
      lookfrom = c(0, 0, 0),
      lookat = c(0, 0, -1),
      focal_distance = 4,
      film_size = 43.3,
      aperture = 19.7,
      width = 56,
      height = 40,
      samples = 4,
      max_depth = 2,
      preview = FALSE,
      plot_scene = FALSE,
      progress = FALSE,
      denoise = FALSE,
      ambient_light = FALSE,
      backgroundhigh = "black",
      backgroundlow = "black",
      integrator_type = "nee",
      tonemap = "raw",
      bloom = FALSE
    )
  }
  for (subject in list(lamp, disk)) {
    difference = photograph(subject, lens) - photograph(subject, off)
    expect_gt(sum(difference[,, 1]), 0)
    expect_equal(max(abs(difference[,, 2:3])), 0)
  }
})

test_that("rotating the adapter exchanges both meridians of the reflected ray", {
  glass = read_lens_prescription(resolve_lens_file("petzval"))
  ray = rbind(c(2, 3, .1, .05), c(0, 2, .01, .08), c(-2, 1, .02, -.03))
  spec = list(
    version = 1L,
    axis = 1L,
    samples = 1L,
    strength = 1,
    coating_nm = rep(95, nrow(glass) + 4),
    map = NULL
  )
  rotated = spec
  rotated$axis = 2L
  seen = 0
  for (pair in c(1L, 3L, 6L, 12L, 21L, 35L, 55L)) {
    x = ghost_transfers_rcpp(glass, spec, ray, pair, 9.85)
    y = ghost_transfers_rcpp(glass, rotated, ray[, c(2, 1, 4, 3)], pair, 9.85)
    expect_equal(x[, 1], y[, 1])
    keep = x[, 1] == 1
    seen = seen + sum(keep)
    expect_equal(
      x[keep, , drop = FALSE],
      y[keep, c(1, 2, 4, 3, 6, 5, 7:11), drop = FALSE],
      tolerance = 1e-9
    )
  }
  expect_gt(seen, 0)
})

test_that("a Metal frame with the sideways adapter agrees with CPU glass", {
  skip_on_cran()
  skip_on_os(c("linux", "windows"))
  scene = add_object(
    sphere(x = -.4, radius = .3, material = light("white")),
    sphere(x = .5, z = -4, radius = .31, material = light("red"))
  )
  lens = camera_lens(
    "petzval",
    film_size = 55,
    adapter = lens_adapter_anamorphic("vertical"),
    ghosts = lens_ghosts(method = "trace")
  )
  off = camera_lens(lens, ghosts = FALSE)
  photograph = function(cam, backend) {
    set.seed(28)
    render_scene(
      scene,
      lookfrom = c(0, 0, 4),
      lookat = c(0, 0, 0),
      focal_distance = 3,
      camera_description_file = cam,
      aperture = 19.7,
      film_size = 55,
      width = 80,
      height = 56,
      samples = 256,
      plot_scene = FALSE,
      preview = FALSE,
      progress = FALSE,
      bloom = FALSE,
      denoise = FALSE,
      ambient_light = FALSE,
      backgroundhigh = "black",
      backgroundlow = "black",
      tonemap = "raw",
      integrator_type = backend
    )
  }
  gpu = suppressWarnings(photograph(lens, "metal"))
  if (!isTRUE(attr(gpu, "wavefront")$used)) {
    skip("Metal unavailable")
  }
  cpu = photograph(lens, "nee")
  expect_lt(abs(sum(gpu[,, 1:3]) / sum(cpu[,, 1:3]) - 1), .04)
  expect_equal(attr(gpu, "wavefront")$discarded_paths, 0)
  cpu_ghosts = cpu[,, 1:3] - photograph(off, "nee")[,, 1:3]
  gpu_ghosts = gpu[,, 1:3] - photograph(off, "metal")[,, 1:3]
  expect_gt(sum(cpu_ghosts), 0)
  expect_lt(sum(abs(cpu_ghosts - gpu_ghosts)) / sum(cpu_ghosts), .002)
})

test_that("changing a prime focal length refits its saved reflection paths", {
  original = camera_lens(
    "meniscus",
    film_size = 55,
    ghosts = lens_ghosts(coating_nm = 95, samples = 64)
  )
  before = readRDS(original)
  after = readRDS(camera_lens(original, focal_length = 135))
  expect_equal(after$optics[["focal_length"]], 135)
  expect_false(identical(before$ghosts$map, after$ghosts$map))
  expect_identical(before$ghosts$coating_nm, after$ghosts$coating_nm)
  rays = cbind(c(1, 2, 3), c(3, -2, 1), c(0, .02, -.06), c(-.01, .03, 0))
  reference = after$ghosts
  reference["map"] = list(NULL)
  fit = ghost_transfers_rcpp(after$prescription, after$ghosts, rays, 1, Inf)
  exact = ghost_transfers_rcpp(after$prescription, reference, rays, 1, Inf)
  expect_true(all(fit[, 1] == 1))
  expect_true(any(fit[, 2] == 1))
  expect_equal(fit[, 3:4], exact[, 3:4], tolerance = 1e-4)
})
