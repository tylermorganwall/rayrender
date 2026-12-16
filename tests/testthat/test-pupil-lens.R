pupil_points = function(
  lens,
  backend = "nee",
  points = rbind(c(0, 0, -6), c(.86, 0, -6), c(0, .58, -6)),
  focus = 2.4
) {
  s = readRDS(lens)
  vertical = identical(s$squeeze_axis, "vertical")
  squeeze = s$pupil[["squeeze"]]
  colors = c("red", "green", "blue")
  scene = do.call(
    rbind,
    lapply(seq_len(nrow(points)), function(i) {
      sphere(
        x = points[i, 1],
        y = points[i, 2],
        z = points[i, 3],
        radius = .013,
        material = light(colors[i], intensity = 4)
      )
    })
  )
  set.seed(421)
  render_scene(
    scene,
    camera_description_file = lens,
    film_size = 55,
    camera_scale = 2.6,
    aperture = s$optics[["aperture"]],
    lookfrom = c(0, 0, 0),
    lookat = c(0, 0, -1),
    focal_distance = focus,
    width = if (vertical) 144 else round(144 * squeeze),
    height = if (vertical) round(96 * squeeze) else 96,
    samples = 256,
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
spot_geometry = function(frame) {
  vapply(
    1:3,
    function(i) {
      z = frame[,, i]
      w = z / sum(z)
      mx = sum(w * col(w))
      my = sum(w * row(w))
      dx = col(w) - mx
      dy = row(w) - my
      c(
        x = mx,
        y = my,
        sx = sqrt(sum(w * dx^2)),
        sy = sqrt(sum(w * dy^2)),
        core = sum(w[dx^2 + dy^2 < 4]),
        power = sum(z)
      )
    },
    numeric(6)
  )
}

test_that("every creative catalog ID resolves to a reusable self-contained lens", {
  catalog = subset(camera_lenses_available(), model == "analytic pupil")
  expect_gt(nrow(catalog), 15)
  for (i in seq_len(nrow(catalog))) {
    id = catalog$lens[i]
    saved = camera_lens(id)
    profile = readRDS(saved)
    expect_equal(
      read_lens_prescription(saved),
      read_lens_prescription(resolve_lens_file(id))
    )
    expect_equal(
      unname(profile$optics[c("focal_length", "aperture")]),
      c(catalog$focal_length[i], catalog$aperture[i])
    )
  }
  lens = camera_lens(
    "tilt-shift-45",
    focal_length = 90,
    pupil = lens_pupil(tilt = c(0, 7), shift = c(2, -3))
  )
  p = readRDS(lens)
  expect_equal(
    unname(p$pupil[c("tilt_x", "tilt_y", "shift_x", "shift_y")]),
    c(0, 7, 2, -3)
  )
  expect_equal(p$optics[["aperture"]], 90 / 2.8)
  attached = camera_lens(lens, adapter = lens_adapter_split(.3))
  expect_equal(read_lens_prescription(attached)[1, 2], 90)
  expect_identical(readRDS(attached)$pupil, p$pupil)
  expect_identical(readRDS(camera_lens(attached, adapter = NULL)), p)
  from_id = camera_lens(
    "round-85",
    focal_length = 90,
    adapter = lens_adapter_split(.3)
  )
  expect_equal(read_lens_prescription(from_id)[1, 2], 90)
  expect_equal(readRDS(from_id)$split_diopter[["power"]], .3)
  expect_equal(
    readRDS(camera_lens(
      attached,
      pupil = lens_pupil(swirl = 1)
    ))$split_diopter[["power"]],
    .3
  )
  expect_error(camera_lens("round-85", pupil = lens_pupil(tilt = 2)), "tilt")
  expect_error(
    camera_lens("round-85", pupil = lens_pupil(shift = c(1, NA))),
    "shift"
  )
  expect_error(
    camera_lens("round-85", pupil = lens_pupil(squeeze = -2)),
    "settings"
  )
  expect_error(
    camera_lens("round-85", pupil = lens_pupil(swirl = Inf)),
    "swirl"
  )
  p$pupil["shape"] = 2
  saveRDS(p, lens)
  expect_error(read_lens_prescription(lens), "settings")
})

test_that("a standalone text pupil describes the same rays as its catalog lens", {
  original = resolve_lens_file("projector-swirl-75")
  file = tempfile(fileext = ".pupil")
  expect_true(file.copy(original, file))
  expect_identical(
    read_lens_prescription(file),
    read_lens_prescription(camera_lens("projector-swirl-75"))
  )
  writeLines(c("focal_length 50", "f_number 2", "shape -1", "shape -2"), file)
  expect_error(camera_lens(file), "Invalid fields")
  writeLines(c("focal_length 50", "swirl 4"), file)
  expect_error(camera_lens(file), "Invalid fields")
})

test_that("circular, swirling and anamorphic pupils resolve different point shapes", {
  bare = spot_geometry(pupil_points(camera_lens("round-85")))
  swirl = spot_geometry(pupil_points(camera_lens(
    "projector-swirl-75",
    focal_length = 85
  )))
  oval = spot_geometry(pupil_points(camera_lens(
    "anamorphic-2x",
    focal_length = 85
  )))
  aspect = function(spots) unname(spots["sy", ] / spots["sx", ])
  expect_lt(max(abs(aspect(bare) - 1)), .12)
  expect_lt(abs(aspect(swirl)[1] - 1), .1)
  expect_gt(aspect(swirl)[2], 2.7)
  expect_lt(aspect(swirl)[3], .6)
  expect_lt(max(abs(aspect(oval) - 2)), .2)
  # Desqueezing doubles the gate width while leaving square-pixel scene geometry intact.
  expect_lt(abs(diff(oval["x", 1:2]) - diff(bare["x", 1:2])), .6)
  expect_lt(abs(diff(oval["y", c(1, 3)]) - diff(bare["y", c(1, 3)])), .6)
})

test_that("a sideways anamorphic widens defocus and desqueezes the gate vertically", {
  vertical = camera_lens(
    "anamorphic-2x",
    focal_length = 85,
    pupil = lens_pupil(squeeze_axis = "vertical")
  )
  expect_identical(
    readRDS(camera_lens(vertical, pupil = lens_pupil(swirl = 0)))$squeeze_axis,
    "vertical"
  )
  expect_error(
    camera_lens(vertical, pupil = lens_pupil(squeeze_axis = "diagonal")),
    "arg"
  )
  oval = spot_geometry(pupil_points(vertical))
  round = spot_geometry(pupil_points(camera_lens("round-85")))
  expect_lt(max(abs(oval["sx", ] / oval["sy", ] - 2)), .2)
  expect_lt(abs(diff(oval["x", 1:2]) - diff(round["x", 1:2])), .6)
  expect_lt(abs(diff(oval["y", c(1, 3)]) - diff(round["y", c(1, 3)])), .6)
})

test_that("tilt moves the focus plane and shift reframes the field", {
  points = rbind(c(-.31, 0, -2.9), c(.31, 0, -2.9), c(0, 0, -2.4))
  positive = spot_geometry(pupil_points(
    camera_lens("round-85", pupil = lens_pupil(tilt = c(6, 0))),
    points = points
  ))
  negative = spot_geometry(pupil_points(
    camera_lens("round-85", pupil = lens_pupil(tilt = c(-6, 0))),
    points = points
  ))
  expect_lt(positive["sx", 2], .75 * positive["sx", 1])
  expect_lt(negative["sx", 1], .75 * negative["sx", 2])
  shifted = spot_geometry(pupil_points(
    camera_lens("round-85", pupil = lens_pupil(shift = c(3, 0))),
    points = points
  ))
  expect_gt(abs(shifted["x", 3] - negative["x", 3]), 6)
  expect_lt(abs(shifted["y", 3] - negative["y", 3]), .4)
})

test_that("CPU and Metal agree on pupil transport and transmission", {
  skip_on_cran()
  skip_on_os(c("linux", "windows"))
  lenses = c(
    vapply(
      c("projector-swirl-75", "anamorphic-2x", "tilt-shift-45", "sieve-90"),
      camera_lens,
      character(1),
      focal_length = 85
    ),
    camera_lens(
      "anamorphic-2x",
      focal_length = 85,
      pupil = lens_pupil(squeeze_axis = "vertical")
    )
  )
  for (lens in lenses) {
    gpu = suppressWarnings(pupil_points(lens, "metal"))
    if (!isTRUE(attr(gpu, "wavefront")$used)) {
      skip("Metal unavailable")
    }
    a = spot_geometry(gpu)
    b = spot_geometry(pupil_points(lens))
    expect_lt(
      max(abs(a[c("x", "y", "sx", "sy"), ] - b[c("x", "y", "sx", "sy"), ])),
      .65
    )
    expect_lt(max(abs(a["power", ] / b["power", ] - 1)), .28)
    expect_equal(attr(gpu, "wavefront")$discarded_paths, 0)
  }
})

test_that("an annular pupil has a dark core and apodization softens the rim", {
  # A close focus makes the reflex annulus many pixels wide, even at f/5.6.
  reflex = spot_geometry(pupil_points(
    camera_lens("reflex-250", focal_length = 85),
    focus = 1.04
  ))
  apod = spot_geometry(pupil_points(camera_lens(
    "smooth-focus-100",
    focal_length = 85
  )))
  clear = spot_geometry(pupil_points(camera_lens("round-85")))
  expect_lt(reflex["core", 1], .04)
  expect_gt(reflex["sx", 1], 2)
  expect_gt(apod["core", 1], 2 * clear["core", 1])
  expect_lt(apod["power", 1], .35 * clear["power", 1])
})

test_that("the split-field catalog preset retains its filter when the prime is scaled", {
  path = resolve_lens_file("split-petzval")
  expect_identical(readRDS(camera_lens("split-petzval")), readRDS(path))
  scaled = camera_lens("split-petzval", focal_length = 92)
  expect_equal(readRDS(scaled)$optics[["focal_length"]], 92)
  expect_identical(readRDS(scaled)$split_diopter, readRDS(path)$split_diopter)
})

test_that("named pupil optics work across animation frames", {
  motion = generate_camera_motion(
    list(c(0, 0, 4), c(0, 0, 4)),
    frames = 2,
    type = "linear",
    progress = FALSE
  )
  motion$focal = c(4, 2)
  motion$aperture = c(30, 12)
  frames = render_animation(
    sphere(radius = .25, material = light("green")),
    camera_motion = motion,
    camera_description_file = "star-80",
    film_size = 43.3,
    width = 32,
    height = 24,
    samples = 16,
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
    function(x) all(is.finite(x)) && sum(x[,, 2]) > 0,
    logical(1)
  )))
  expect_false(isTRUE(all.equal(
    as.numeric(frames[[1]]),
    as.numeric(frames[[2]])
  )))
})
