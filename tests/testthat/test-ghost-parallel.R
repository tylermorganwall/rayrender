# A black background and a point source outside the subject isolate the ghost
# pass. Use an odd budget above the batch limit to exercise the last partial block.
#' @param lens Lens profile with internal reflections enabled.
#' @param backend Integrator requested from the renderer.
#' @param parallel Default `TRUE`. Use the configured number of CPU workers.
#' @param movie Default `FALSE`. Render two focus settings.
#' @param sample_method Default `"sobol"`. Primary ray sampler.
#' @keywords internal
ghost_parallel_frame = function(
  lens,
  backend,
  parallel = TRUE,
  movie = FALSE,
  sample_method = "sobol"
) {
  scene = sphere(y = -100, radius = .01, material = diffuse("black")) |>
    add_light(point_light(c(80, 20, -1000), intensity = 1e6))
  args = list(
    scene = scene,
    camera_description_file = lens,
    width = 82,
    height = 58,
    film_size = 55,
    samples = 4,
    sample_method = sample_method,
    max_depth = 2,
    integrator_type = backend,
    ambient_light = FALSE,
    backgroundlow = "black",
    backgroundhigh = "black",
    tonemap = "raw",
    bloom = FALSE,
    denoise = FALSE,
    preview = FALSE,
    progress = FALSE,
    plot_scene = FALSE,
    parallel = parallel
  )
  set.seed(721)
  eye = c(0, 0, 0)
  if (movie) {
    motion = generate_camera_motion(
      list(eye, eye),
      lookats = list(c(0, 0, -1), c(0, 0, -1)),
      frames = 2,
      type = "linear",
      progress = FALSE
    )
    motion$focal = c(3, 5)
    motion$aperture = 19.7
    return(do.call(render_animation, c(args, list(camera_motion = motion))))
  }
  do.call(
    render_scene,
    c(
      args,
      list(
        lookfrom = eye,
        lookat = c(0, 0, -1),
        focal_distance = 3,
        aperture = 19.7
      )
    )
  )
}

test_that("CPU ghost accumulation is identical across worker counts and animation frames", {
  withr::local_options(list(cores = 3L))
  base = camera_lens(
    "petzval",
    film_size = 55,
    ghosts = lens_ghosts(samples = 9271L)
  )
  shaped = camera_lens(
    base,
    pupil = lens_pupil(shape = 6),
    ghosts = lens_ghosts(sensor_reflectance = .02)
  )
  for (lens in list(base, shaped)) {
    serial = ghost_parallel_frame(lens, "nee", parallel = FALSE)[,, 1:3]
    expect_gt(sum(serial), 0)
    expect_identical(ghost_parallel_frame(lens, "nee")[,, 1:3], serial)
  }
  a = ghost_parallel_frame(base, "nee", parallel = FALSE, movie = TRUE)
  b = ghost_parallel_frame(base, "nee", movie = TRUE)
  for (i in 1:2) {
    expect_identical(b[[i]][,, 1:3], a[[i]][,, 1:3])
  }
  expect_gt(sum(abs(a[[1]][,, 1:3] - a[[2]][,, 1:3])), 0)
})

test_that("a focus pull reuses the stationary glass fits at both cylinder spacings", {
  withr::local_options(list(cores = 2L))
  lens = camera_lens(
    "petzval",
    film_size = 55,
    adapter = lens_adapter_anamorphic("vertical"),
    ghosts = lens_ghosts(samples = 9271L, coating_nm = 95)
  )
  exact = camera_lens(lens, ghosts = lens_ghosts(method = "trace"))
  reference = ghost_parallel_frame(exact, "nee", movie = TRUE)
  engines = if (cpp_has_metal()) c("nee", "metal") else "nee"
  for (engine in engines) {
    movie = ghost_parallel_frame(lens, engine, movie = TRUE)
    for (i in 1:2) {
      if (engine == "metal") {
        expect_identical(attr(movie[[i]], "wavefront")$ghost_backend, "metal")
      }
      rgb = reference[[i]][,, 1:3]
      expect_gt(sum(rgb), 0)
      expect_lt(sum(abs(movie[[i]][,, 1:3] - rgb)) / sum(rgb), .002)
    }
  }
})

test_that("wavelet ghosts share the same exposure across workers, frames and backends", {
  withr::local_options(list(cores = 3L))
  lens = camera_lens(
    "petzval",
    film_size = 55,
    ghosts = lens_ghosts(samples = 65537L, reconstruction = "wavelet")
  )
  # The third batch belongs to the larger of the two groups.
  serial = ghost_parallel_frame(lens, "nee", parallel = FALSE)[,, 1:3]
  expect_gt(sum(serial), 0)
  expect_identical(ghost_parallel_frame(lens, "nee")[,, 1:3], serial)
  frames = ghost_parallel_frame(lens, "nee", movie = TRUE)
  expect_identical(frames[[1]][,, 1:3], serial)
  expect_gt(sum(abs(frames[[2]][,, 1:3] - serial)), 0)
  if (cpp_has_metal()) {
    gpu = ghost_parallel_frame(lens, "metal", movie = TRUE)
    for (i in 1:2) {
      expect_identical(attr(gpu[[i]], "wavefront")$ghost_backend, "metal")
      rgb = frames[[i]][,, 1:3]
      expect_lt(sum(abs(gpu[[i]][,, 1:3] - rgb)) / sum(rgb), .002)
    }
  }
})

test_that("Metal executes fitted and traced pairs in stills and animations", {
  skip_on_cran()
  skip_if_not(cpp_has_metal(), "Metal unavailable")
  withr::local_options(list(cores = 2L))
  bare = camera_lens(
    "petzval",
    film_size = 55,
    ghosts = lens_ghosts(samples = 9271L, coating_nm = 95)
  )
  rotated = camera_lens(
    bare,
    adapter = lens_adapter_anamorphic("vertical"),
    ghosts = lens_ghosts(method = "trace", coating_nm = 95)
  )
  for (lens in list(bare, rotated)) {
    gpu = ghost_parallel_frame(lens, "metal")
    cpu = ghost_parallel_frame(lens, "nee")[,, 1:3]
    expect_identical(attr(gpu, "wavefront")$ghost_backend, "metal")
    expect_gt(sum(cpu), 0)
    expect_lt(sum(abs(cpu - gpu[,, 1:3])) / sum(cpu), .002)
  }
  # The primary sampler can fall back independently of the glass transfers.
  expect_warning(
    mixed <- ghost_parallel_frame(
      rotated,
      "metal",
      sample_method = "stratified"
    ),
    "stratified sampling.*CPU NEE"
  )
  expect_false(attr(mixed, "wavefront")$used)
  expect_identical(attr(mixed, "wavefront")$ghost_backend, "metal")
  # The two primary integrators can leave different subnormal values on black.
  reference = ghost_parallel_frame(rotated, "metal")
  expect_lt(max(abs(mixed[,, 1:3] - reference[,, 1:3])), .Machine$double.eps)
  movie = ghost_parallel_frame(bare, "metal", movie = TRUE)
  reference = ghost_parallel_frame(bare, "nee", movie = TRUE)
  for (i in 1:2) {
    expect_identical(attr(movie[[i]], "wavefront")$ghost_backend, "metal")
    cpu = reference[[i]][,, 1:3]
    expect_lt(sum(abs(cpu - movie[[i]][,, 1:3])) / sum(cpu), .002)
  }
})

test_that("a Metal request preserves pupil and sensor paths on the CPU", {
  skip_on_cran()
  withr::local_options(list(cores = 2L))
  base = camera_lens(
    "petzval",
    film_size = 55,
    ghosts = lens_ghosts(method = "trace", samples = 4096L)
  )
  masked = camera_lens(base, pupil = lens_pupil(shape = 6))
  sensor = camera_lens(
    base,
    ghosts = lens_ghosts(method = "trace", sensor_reflectance = .02)
  )
  for (lens in list(masked, sensor)) {
    gpu = suppressWarnings(ghost_parallel_frame(lens, "metal"))
    report = attr(gpu, "wavefront")
    expect_identical(report$ghost_backend, "cpu")
    expect_match(report$ghost_fallback, "CPU|Metal not compiled")
    cpu = ghost_parallel_frame(lens, "nee")[,, 1:3]
    expect_gt(sum(cpu), 0)
    expect_equal(gpu[,, 1:3], cpu, tolerance = 1e-7)
  }
})
