test_that("glass IDs fit once and explicit prescription files remain traceable", {
  available = camera_lenses_available()
  expect_true(all(is.finite(available$f_number)))
  for (i in which(available$model == "spherical glass")) {
    id = available$lens[i]
    raw = resolve_lens_file(id)
    path = render_lens_file(id)
    expect_identical(render_lens_file(raw), raw)
    expect_identical(render_lens_file(id), path)
    profile = read_lens_profile(path)
    expect_equal(
      profile$optics[["f_number"]],
      available$f_number[i],
      tolerance = 1e-7
    )
    expect_equal(
      lens_stop_diameter(profile, available$f_number[i]),
      available$aperture[i]
    )
    expect_true(is.matrix(attr(
      read_lens_prescription(path),
      "polynomial_optics"
    )))
  }
})

test_that("the f-number uses the objective entrance pupil and explicit aperture wins", {
  lens = camera_lens("telephoto", pupil = lens_pupil(f_number = 8))
  frame = function(...) {
    camera_frame_args(resolve_camera_optics(camera(
      camera_description_file = lens,
      ...
    )))
  }
  expect_equal(frame()$aperture, 27.45618, tolerance = 1e-6)
  expect_equal(
    frame(f_number = 16, camera_scale = 4)$aperture,
    27.45618 / 2,
    tolerance = 1e-6
  )
  expect_equal(frame(aperture = 32)$aperture, 32)
  expect_error(frame(f_number = 1), "full-open")
  expect_error(frame(aperture = 20, f_number = 8), "either")
  expect_error(
    resolve_camera_optics(camera(f_number = 4)),
    "camera_description_file"
  )
  expect_equal(
    resolve_camera_optics(camera(
      camera_description_file = "round-85",
      f_number = 4
    ))$motion$aperture,
    85 / 4
  )
  expect_equal(
    readRDS(camera_lens(lens, film_size = 34))$coefficients[1, 2] * 2000,
    34,
    tolerance = 1e-6
  )
})

test_that("a rotated curved iris on a tilted and shifted sensor agrees with surface tracing", {
  lens = camera_lens(
    "telephoto",
    pupil = lens_pupil(
      shape = 5,
      rotation = 17,
      tilt = c(8, -4),
      shift = c(3, -1),
      blade_curvature = .32,
      apodization = .4,
      obstruction = .11
    ),
    film_size = 43.3
  )
  stats = compare_polynomial_lens_rcpp(
    read_lens_prescription(lens),
    43.3,
    3.535,
    30,
    1.15,
    50000L
  )
  expect_gt(stats["fitted"], 5000)
  expect_equal(unname(stats["mismatches"]), 0)
  expect_lt(stats["max_direction"], .0002)
  expect_error(lens_pupil(mask = matrix(c(1, -.1), 1)), "mask")
  expect_error(lens_pupil(blade_curvature = 2), "blade_curvature")
  expect_error(lens_pupil(rotation = NA_real_), "rotation")
  expect_error(lens_adapter_anamorphic(squeeze = 1), "squeeze")
})

test_that("photographic keyframes interpolate and override only selected channels", {
  path = generate_camera_motion(
    rbind(c(0, 0, 6), c(1, 0, 6)),
    frames = 3,
    focal_lengths = c(40, 50),
    f_numbers = c(6, 8),
    isos = c(100, 200)
  )
  cam = camera(
    motion = path,
    camera_description_file = "zoom",
    focal_distance = 6,
    ortho_dimensions = c(5, 4)
  )
  expect_equal(cam$motion$focal, rep(6, 3))
  expect_equal(cam$motion$orthox, rep(5, 3))
  expect_equal(cam$motion$iso, c(100, 150, 200))
  expect_equal(cam$motion$f_number, 6:8)
  selected = resolve_camera_optics(cam)
  expect_equal(
    vapply(
      selected$frame_lenses,
      function(p) readRDS(p)$optics[["focal_length"]],
      numeric(1),
      USE.NAMES = FALSE
    ),
    c(40, 45, 50),
    tolerance = 1e-5
  )
  expect_equal(camera_frame_args(selected, 2)$iso, 150)
  expect_equal(camera_frame_args(selected, 2)$lookfrom[1], path$x[2])
  snapshot = camera_at_scene_times(cam, .25, 1, c(0, 0))
  expect_equal(snapshot$motion$f_number, 6.25)
  expect_equal(snapshot$motion$focal_length, 41.25)
  expect_equal(snapshot$motion$iso, 112.5)
  closed = generate_camera_motion(
    rbind(c(0, 0, 6), c(1, 0, 6), c(0, 1, 6)),
    frames = 4,
    type = "linear",
    closed = TRUE,
    isos = c(100, 200)
  )
  expect_equal(closed$iso, c(100, 150, 200, 150))
  manual = generate_camera_motion(
    rbind(c(0, 0, 6), c(1, 0, 6)),
    type = "manual",
    apertures = c(2, 4),
    fovs = c(10, 20)
  )
  expect_equal(manual$aperture, c(2, 4))
  expect_equal(manual$fov, c(10, 20))
})

test_that("the same stop and exposure reach still and moving cameras", {
  withr::local_options(list(cores = 2L))
  scene = sphere(material = light(intensity = 1))
  args = list(
    scene = scene,
    width = 32,
    height = 24,
    samples = 32,
    preview = FALSE,
    plot_scene = FALSE,
    progress = FALSE,
    denoise = FALSE,
    bloom = FALSE,
    ambient_light = FALSE,
    backgroundlow = "black",
    backgroundhigh = "black",
    integrator_type = "nee",
    tonemap = "raw"
  )
  cam = camera(
    lookfrom = c(0, 0, 6),
    camera_description_file = "50mm",
    iso = 150,
    focal_distance = 3
  )
  set.seed(912)
  override = do.call(
    render_scene,
    c(args, list(camera = cam, focal_distance = 6, f_number = 4))
  )
  set.seed(912)
  direct = do.call(
    render_scene,
    c(
      args,
      list(
        lookfrom = c(0, 0, 6),
        camera_description_file = "50mm",
        iso = 150,
        focal_distance = 6,
        f_number = 4
      )
    )
  )
  expect_equal(as.numeric(override), as.numeric(direct))
  expect_gt(mean(override[,, 1]), .001)
  motion = generate_camera_motion(
    rbind(c(0, 0, 6), c(0, 0, 6)),
    frames = 2,
    isos = c(100, 200)
  )
  images = do.call(
    render_animation,
    c(
      args,
      list(
        camera_motion = motion,
        camera_description_file = "50mm",
        focal_distance = 6,
        f_number = 4,
        camera_flip_x = TRUE,
        shutter_speed = 4
      )
    )
  )
  expect_equal(
    mean(images[[2]][,, 1]) / mean(images[[1]][,, 1]),
    2,
    tolerance = .01
  )
})

test_that("stacked adapters trace ghosts through each plate and attenuating mask", {
  stack = list(
    lens_adapter_anamorphic("vertical", 1.3),
    lens_adapter_split(power = .4)
  )
  lens = camera_lens(
    "petzval",
    pupil = lens_pupil(shift = c(1, 0)),
    adapter = stack,
    ghosts = lens_ghosts(samples = 2048L)
  )
  p = read_lens_profile(lens)
  expect_identical(p$stack, stack)
  expect_length(p$ghosts$coating_nm, nrow(p$prescription) + 4)
  expect_null(readRDS(camera_lens(lens, adapter = NULL))$stack)
  args = list(
    scene = sphere(y = -100, radius = .01) |>
      add_light(point_light(c(130, 0, -1000), intensity = 1e6)),
    lookfrom = c(0, 0, 0),
    lookat = c(0, 0, -1),
    focal_distance = 4,
    film_size = 55,
    width = 32,
    height = 24,
    samples = 8,
    max_depth = 2,
    integrator_type = "nee",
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
  flux = function(t) {
    path = camera_lens(lens, pupil = lens_pupil(mask = matrix(t, 2, 3)))
    sum(do.call(render_scene, c(args, list(camera_description_file = path)))[,,
      1
    ])
  }
  open = flux(1)
  expect_gt(open, 0)
  expect_lt(flux(.5), .51 * open)
  expect_equal(flux(0), 0)
})


test_that("tilted, attenuated and stacked lenses agree on CPU and Metal", {
  withr::local_options(list(cores = 2L))
  iris = lens_pupil(
    shape = 5,
    blade_curvature = .35,
    rotation = 9,
    tilt = c(7, -5),
    shift = c(1, .5),
    vignette = .5,
    obstruction = .12,
    apodization = .8,
    mask = matrix(c(1, .5, .2, .25, .5, 1), 2, 3)
  )
  lens = camera_lens(
    "50mm",
    pupil = iris,
    adapter = list(
      lens_adapter_anamorphic("vertical", squeeze = 1.35),
      lens_adapter_split(power = .15)
    )
  )
  render = function(backend, profile = lens) {
    set.seed(219)
    render_scene(
      sphere(x = .1, material = light(intensity = 4)),
      lookfrom = c(0, 0, 5),
      camera_description_file = profile,
      f_number = 3.2,
      camera_scale = 1.5,
      width = 48,
      height = 32,
      samples = 128,
      preview = FALSE,
      plot_scene = FALSE,
      progress = FALSE,
      denoise = FALSE,
      bloom = FALSE,
      ambient_light = FALSE,
      backgroundlow = "black",
      backgroundhigh = "black",
      integrator_type = backend,
      tonemap = "raw"
    )
  }
  cpu = render("nee")
  expect_gt(mean(cpu[,, 1]), .001)
  dark = camera_lens(lens, pupil = lens_pupil(mask = matrix(0, 2, 2)))
  expect_equal(sum(render("nee", dark)[,, 1]), 0)
  device = suppressWarnings(render("metal"))
  if (!isTRUE(attr(device, "wavefront")$used)) {
    skip("Metal runtime unavailable")
  }
  expect_lt(abs(sum(device[,, 1]) / sum(cpu[,, 1]) - 1), .06)
  expect_lt(mean(abs(cpu[,, 1] - device[,, 1])) / mean(cpu[,, 1]), .13)
})

test_that("timed zoom and iris changes integrate the same light in stills and animations", {
  withr::local_options(list(cores = 2L))
  motion = generate_camera_motion(
    rbind(c(0, 0, 6), c(.25, 0, 6)),
    type = "linear",
    frames = 2,
    focal_distances = c(5, 7),
    f_numbers = c(8, 11),
    focal_lengths = c(40, 60),
    isos = c(100, 320)
  )
  lens = camera_lens(
    "zoom",
    pupil = lens_pupil(
      tilt = c(0, 2),
      shape = 7,
      rotation = 15,
      blade_curvature = .2
    ),
    adapter = list(
      lens_adapter_anamorphic("vertical", 1.3),
      lens_adapter_split(.21)
    ),
    ghosts = lens_ghosts(samples = 256L)
  )
  shot = camera(motion = motion, camera_description_file = lens)
  summary = capture.output(print(shot))
  expect_true(any(grepl("f-number: 8 to 11", summary, fixed = TRUE)))
  args = list(
    scene = sphere(
      x = .2,
      radius = .8,
      material = light(color = "#ecad4a", intensity = 6)
    ) |>
      add_light(point_light(c(-.6, .5, -5), intensity = 80)),
    camera = shot,
    preview = FALSE,
    plot_scene = FALSE,
    progress = FALSE,
    samples = 17,
    max_depth = 3,
    film_size = 32,
    ambient_light = FALSE,
    backgroundlow = "black",
    backgroundhigh = "black",
    denoise = FALSE,
    width = 48,
    height = 32,
    tonemap = "raw",
    bloom = FALSE,
    fps = 1,
    shutter_offsets = c(-.1, .1),
    integrator_type = "nee",
    sample_method = "sobol"
  )
  set.seed(912)
  still = do.call(render_scene, c(args, list(time = .5)))
  set.seed(912)
  frames = do.call(render_animation, c(args, list(times = c(.5, 1, .5))))
  expect_gt(mean(still[,, 1]), .001)
  expect_equal(as.numeric(still), as.numeric(frames[[1]]), tolerance = 1e-6)
  expect_identical(as.numeric(frames[[1]]), as.numeric(frames[[3]]))
  expect_gt(mean(abs(frames[[1]][,, 1] - frames[[2]][,, 1])), .001)
})
