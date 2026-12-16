test_that("front attachments round trip on fitted glass and analytic pupils", {
  adapters = list(
    lens_adapter_closeup(.3),
    lens_adapter_cylinder(.5, 40),
    lens_adapter_strip(.5, width = 20, offset = 4),
    lens_adapter_halo(.5),
    lens_adapter_afocal(1.4),
    lens_adapter_prism(5, 4)
  )
  for (id in c("round-85", "petzval")) {
    base = camera_lens(id)
    for (a in adapters) {
      mounted = camera_lens(base, adapter = a)
      expect_identical(
        attr(read_lens_prescription(mounted), "front_optic"),
        a$front_optic
      )
      expect_identical(readRDS(camera_lens(mounted)), readRDS(mounted))
      expect_identical(
        readRDS(camera_lens(mounted, adapter = NULL)),
        readRDS(base)
      )
    }
  }
  expect_error(lens_adapter_prism(2.5), "facet count")
  expect_error(lens_adapter_strip(width = -3), "dimensions")
  expect_error(lens_adapter_closeup(NA_real_), "finite")
  expect_error(lens_adapter_afocal(c(0.8, 1.2)), "scalar")
  expect_error(
    camera_lens("round-85", adapter = lens_adapter_halo(), ghosts = TRUE),
    "glass prescription"
  )
})

# A distant off-axis emitter measures magnification. The near axial emitter
# shows defocus and distinct prism lobes without noise from scene lighting.
front_spots = function(base, adapter, backend = "nee") {
  scene = sphere(z = -2, radius = .012, material = light("red")) |>
    add_object(sphere(
      x = .34,
      z = -6,
      radius = .035,
      material = light("green")
    ))
  set.seed(284)
  render_scene(
    scene,
    camera_description_file = camera_lens(base, adapter = adapter),
    lookfrom = c(0, 0, 0),
    lookat = c(0, 0, -1),
    focal_distance = 6,
    film_size = 50,
    aperture = min(35, readRDS(base)$optics[["aperture"]]),
    width = 96,
    height = 72,
    samples = 128,
    integrator_type = backend,
    sample_method = "sobol",
    ambient_light = FALSE,
    backgroundlow = "black",
    backgroundhigh = "black",
    tonemap = "raw",
    bloom = FALSE,
    denoise = FALSE,
    preview = FALSE,
    plot_scene = FALSE,
    progress = FALSE
  )
}

front_moments = function(image) {
  w = image / sum(image)
  x = col(w) - sum(w * col(w))
  y = row(w) - sum(w * row(w))
  c(
    x = sum(w * col(w)),
    y = sum(w * row(w)),
    xx = sum(w * x * x),
    yy = sum(w * y * y)
  )
}

test_that("paraxial transfers preserve neutral rays and produce their expected optical changes", {
  base = camera_lens("round-85")
  bare = front_spots(base, NULL)
  for (neutral in list(
    lens_adapter_closeup(0),
    lens_adapter_cylinder(0),
    lens_adapter_halo(diameter = 1000),
    lens_adapter_strip(offset = 1000),
    lens_adapter_afocal(1),
    lens_adapter_prism(deviation = 0)
  )) {
    expect_identical(as.numeric(front_spots(base, neutral)), as.numeric(bare))
  }
  full = front_spots(base, lens_adapter_closeup(.36))
  expect_lt(
    front_moments(full[,, 1])["xx"],
    .8 * front_moments(bare[,, 1])["xx"]
  )
  expect_identical(
    as.numeric(front_spots(base, lens_adapter_strip(.36, width = 1000))),
    as.numeric(full)
  )
  # An intermediate hole retains rays from both clear and powered zones.
  annulus = front_moments(front_spots(base, lens_adapter_halo(.36, 28))[,, 1])
  expect_gt(annulus["xx"], 1.15 * front_moments(full[,, 1])["xx"])
  expect_lt(annulus["xx"], .85 * front_moments(bare[,, 1])["xx"])
  band_x = front_moments(front_spots(base, lens_adapter_strip(.36, 12))[,, 1])
  band_y = front_moments(front_spots(base, lens_adapter_strip(.36, 12, 90))[,,
    1
  ])
  expect_gt(band_x["xx"], 1.12 * band_x["yy"])
  expect_gt(band_y["yy"], 1.12 * band_y["xx"])
  h = front_moments(front_spots(base, lens_adapter_cylinder(.36))[,, 1])
  v = front_moments(front_spots(base, lens_adapter_cylinder(.36, 90))[,, 1])
  expect_lt(h["xx"], v["xx"] * .8)
  expect_lt(v["yy"], h["yy"] * .8)
  center = (dim(bare)[2] + 1) / 2
  shift = front_moments(bare[,, 2])["x"] - center
  for (m in c(.7, 1.4)) {
    converted = front_moments(front_spots(base, lens_adapter_afocal(m))[,, 2])
    expect_lt(abs((converted["x"] - center) / shift - m), .05)
  }
  duplicated = front_spots(base, lens_adapter_prism(2, deviation = 4))[,, 1]
  middle = floor(center)
  expect_gt(sum(duplicated[, 1:(middle - 4)]), sum(duplicated) * .35)
  expect_gt(
    sum(duplicated[, (middle + 4):ncol(duplicated)]),
    sum(duplicated) * .35
  )
  expect_lt(sum(duplicated[, (middle - 2):(middle + 2)]), sum(duplicated) * .02)
  # The far rim of a tilted pupil must still lie behind a flush attachment.
  tilted = camera_lens("round-85", pupil = lens_pupil(tilt = c(8, 0)))
  through_prism = front_spots(tilted, lens_adapter_prism(2, deviation = 4))[,,
    1
  ]
  expect_lt(
    sum(through_prism[, (middle - 2):(middle + 2)]),
    sum(through_prism) * .02
  )
})

test_that("Metal and CPU transport rays through the same front attachments", {
  skip_on_cran()
  skip_if_not(cpp_has_metal(), "Metal unavailable")
  adapters = list(
    lens_adapter_closeup(.3),
    lens_adapter_cylinder(.6, 45),
    lens_adapter_strip(.4, 12, 30),
    lens_adapter_halo(.4, 14),
    lens_adapter_afocal(.75),
    lens_adapter_prism(3, 3, 15)
  )
  for (id in c("round-85", "petzval")) {
    base = camera_lens(id)
    for (a in adapters) {
      cpu = front_spots(base, a)
      gpu = front_spots(base, a, "metal")
      expect_true(attr(gpu, "wavefront")$used)
      for (channel in 1:2) {
        cpu_m = front_moments(cpu[,, channel])
        gpu_m = front_moments(gpu[,, channel])
        expect_lt(max(abs(gpu_m[1:2] - cpu_m[1:2])), .6)
        expect_lt(max(abs(gpu_m[3:4] - cpu_m[3:4]) / (1 + cpu_m[3:4])), .18)
      }
    }
  }
})
