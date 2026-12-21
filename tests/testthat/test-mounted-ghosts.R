test_that("a window contributes its own and mixed reflection pairs with Fresnel throughput", {
  adapter = lens_adapter_glass(front_radius = Inf, thickness = 4, distance = 8)
  body = rbind(c(0, 3, 1.5, 40), c(0, 10, 1, 40))
  spec = list(
    version = 1L,
    axis = 0L,
    samples = 1L,
    strength = 1,
    coating_nm = numeric(4),
    map = NULL,
    front_glass = adapter$front_glass
  )
  rays = matrix(c(2, 1, 0, 0), nrow = 1)
  probe = function(pair) ghost_transfers_rcpp(body, spec, rays, pair, Inf)
  # Pair 1 reflects inside the window, 3 across the air gap, 6 inside the objective.
  for (pair in c(1, 3, 6)) {
    hit = probe(pair)
    expect_equal(as.numeric(hit[1, 1:6]), c(1, 0, 2, 1, 0, 0))
    expect_equal(
      as.numeric(hit[1, 9:11]),
      rep(.04^2 * .96^4, 3),
      tolerance = 1e-10
    )
  }
  # Index-matching the objective extinguishes the mixed and objective-only pairs.
  body[, 3] = 1
  expect_gt(probe(1)[1, 9], 0)
  expect_equal(probe(3)[1, 9], 0)
  expect_equal(probe(6)[1, 9], 0)
  prism = lens_adapter_glass_prism(3, 8, angle = 20)
  spec$front_glass = prism$front_glass
  tilted = probe(1)
  expect_equal(tilted[1, 1], 1)
  expect_gt(abs(tilted[1, 5]), .01)
  # Restore the objective and follow a mixed bounce off its first surface
  # and the prismatic entrance facet. Rotate ray and attachment together.
  body[1, 3] = 1.5
  mixed = probe(2)
  expect_gt(mixed[1, 9], 0)
  spec$front_glass = lens_adapter_glass_prism(3, 8, angle = 110)$front_glass
  rays = matrix(c(-1, 2, 0, 0), nrow = 1)
  rotated = probe(2)
  expect_equal(
    as.numeric(rotated[1, 3:6]),
    c(-mixed[1, 4], mixed[1, 3], -mixed[1, 6], mixed[1, 5]),
    tolerance = 2e-5
  )
  expect_equal(rotated[1, 9:11], mixed[1, 9:11], tolerance = 2e-6)
})

test_that("prescriptions round trip, invalidate ghost fits and retain objective coatings", {
  bare = camera_lens("petzval", ghosts = lens_ghosts(coating_nm = 90))
  ideal = camera_lens(bare, adapter = lens_adapter_prism())
  expect_identical(readRDS(ideal)$ghosts, readRDS(bare)$ghosts)
  singlet = camera_lens(ideal, adapter = lens_adapter_glass())
  window = camera_lens(singlet, adapter = lens_adapter_glass(Inf))
  p = readRDS(singlet)
  expect_identical(
    p$ghosts$coating_nm,
    c(0, 0, readRDS(bare)$ghosts$coating_nm)
  )
  expect_false(identical(readRDS(window)$ghosts$map, p$ghosts$map))
  expect_identical(readRDS(camera_lens(singlet)), p)
  expect_identical(
    readRDS(camera_lens(window, adapter = NULL))$ghosts,
    readRDS(bare)$ghosts
  )
  expect_identical(
    readRDS(camera_lens(singlet, ghosts = FALSE))$front_glass,
    p$front_glass
  )
  expect_error(
    lens_adapter_glass_prism(face_angle = 45, thickness = 1),
    "intersect"
  )
  expect_error(lens_adapter_glass(front_radius = 10), "geometry")
  expect_error(
    camera_lens("round-85", adapter = lens_adapter_glass()),
    "glass prescription"
  )
})

mounted_ghost_frame = function(
  lens,
  slope = .13,
  engine = "nee",
  subject = NULL
) {
  if (is.null(subject)) {
    subject = sphere(y = -100, radius = .01) |>
      add_light(point_light(c(slope * 1000, 0, -1000), intensity = 1e6))
  }
  set.seed(181)
  render_scene(
    subject,
    camera_description_file = lens,
    lookfrom = c(0, 0, 0),
    lookat = c(0, 0, -1),
    aperture = 19.7,
    focal_distance = 4,
    film_size = 55,
    width = 64,
    height = 48,
    samples = 16,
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
  )[,, 1]
}

test_that("the incoming afocal transfer changes both ghost direction and collection area", {
  base = camera_lens(
    "petzval",
    film_size = 55,
    ghosts = lens_ghosts(samples = 32768L)
  )
  mag = 1.4
  bare = mounted_ghost_frame(base, slope = .13 * mag)
  neutral = mounted_ghost_frame(
    camera_lens(base, adapter = lens_adapter_afocal(1)),
    slope = .13 * mag
  )
  expect_identical(neutral, bare)
  converted = mounted_ghost_frame(
    camera_lens(base, adapter = lens_adapter_afocal(mag)),
    slope = .13
  )
  # Compare the same internal incidence angle. The projected external pupil area
  # scales by M^2, with a small cosine and source-distance correction.
  flux_ratio = mag^2 * ((1 + (.13 * mag)^2) / (1 + .13^2))^1.5
  expect_lt(abs(sum(converted) / sum(bare) / flux_ratio - 1), .025)
  centroid = function(x) sum(col(x) * x) / sum(x)
  expect_lt(abs(centroid(bare) - centroid(converted)), .3)
  prism = mounted_ghost_frame(camera_lens(
    base,
    adapter = lens_adapter_prism(3, 4)
  ))
  original = mounted_ghost_frame(base)
  expect_gt(sum(abs(prism - original)) / sum(original), .15)
})

test_that("glass attachments produce direct images and additive ghosts on the GPU", {
  skip_on_cran()
  skip_if_not(cpp_has_metal(), "Metal unavailable")
  base = camera_lens("petzval", film_size = 55)
  subject = sphere(x = .24, z = -3, radius = .13, material = light("white")) |>
    add_light(point_light(c(130, 0, -1000), intensity = 1e6))
  for (a in list(
    lens_adapter_glass(),
    lens_adapter_glass_prism(),
    lens_adapter_split(.5)
  )) {
    on = camera_lens(
      base,
      adapter = a,
      ghosts = lens_ghosts(samples = 4096L, method = "trace")
    )
    off = camera_lens(on, ghosts = FALSE)
    cpu = mounted_ghost_frame(off, subject = subject)
    gpu = mounted_ghost_frame(off, subject = subject, engine = "metal")
    expect_gt(sum(cpu), 0)
    expect_lt(abs(sum(cpu) - sum(gpu)) / sum(cpu), .2)
    centroid = function(x) sum(col(x) * x) / sum(x)
    expect_lt(abs(centroid(cpu) - centroid(gpu)), .8)
    gpu_ghost = mounted_ghost_frame(on, subject = subject, engine = "metal") -
      gpu
    cpu_ghost = mounted_ghost_frame(on, subject = subject) - cpu
    expect_gt(sum(cpu_ghost), 0)
    expect_lt(sum(abs(cpu_ghost - gpu_ghost)) / sum(cpu_ghost), .01)
  }
})
