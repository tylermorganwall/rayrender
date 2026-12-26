#' @param texture A composable texture.
#' @param span Default `.2`. Width of the region visible to the camera.
#' @param backend Default `"nee"`. Requested integrator.
#' @param samples Default `1L`. Samples per pixel.
#' @param debug Default `"none"`. Optional diagnostic channel.
#' @param budget Default `1`. Texture memory budget in MiB.
#' @param x Default `0`. Horizontal offset of the panel.
#' @return Deterministic render with cache statistics.
#' @keywords internal
#' @noRd
render_tiled_panel = function(
  texture,
  span = .2,
  backend = "nee",
  samples = 1L,
  debug = "none",
  budget = 1,
  x = 0
) {
  withr::local_options(list(cores = 2L))
  set.seed(126)
  scene = xy_rect(x = x, xwidth = 2, ywidth = 2, material = diffuse(texture))
  scene = add_infinite_light(
    scene,
    disk_light(
      direction = c(0, 0, 1),
      angular_diameter = 1,
      intensity = 1 / sin(pi / 360)^2
    )
  )
  render_scene(
    scene,
    width = 48,
    height = 48,
    samples = samples,
    fov = 0,
    lookfrom = c(0, 0, 5),
    lookat = c(0, 0, 0),
    ortho_dimensions = c(span, span),
    aperture = 0,
    tonemap = "raw",
    progress = FALSE,
    preview = FALSE,
    plot_scene = FALSE,
    denoise = FALSE,
    bloom = FALSE,
    min_variance = 0,
    max_depth = 2,
    ambient_light = FALSE,
    integrator_type = backend,
    texture_cache_mb = budget,
    debug_channel = debug
  )
}

test_that("windows build odd-sized pyramids and invalid inputs leave no partial file", {
  path = withr::local_tempfile(fileext = ".exr")
  calls = 0L
  window = function(row, col, nrows, ncols) {
    calls <<- calls + 1L
    array(.5, c(nrows, ncols, 3L))
  }
  expect_error(build_texture_pyramid(window, path), "dimensions")
  expect_error(
    build_texture_pyramid(matrix(1), path, tile_size = 17),
    "power of two"
  )
  expect_error(build_texture_pyramid(matrix(NA_real_), path), "finite")
  expect_false(file.exists(path))
  expect_identical(
    build_texture_pyramid(window, path, 16, "srgb", c(63, 131)),
    normalizePath(path)
  )
  expect_identical(calls, 36L)
  expect_error(build_texture_pyramid(matrix(1), path), "new")
  expect_error(texture_tiled(path, coordinates = texture_coordinates()), "UV")
  expect_error(texture_tiled("absent.exr"), "existing")
  expect_error(
    render_tiled_panel(texture_tiled(path), budget = Inf),
    "texture_cache_mb"
  )
  tex = texture_tiled(path, type = "scalar")
  img = render_tiled_panel(texture_mix("black", "white", tex), debug = "color")
  expect_equal(mean(img[,, 1]), .21404, tolerance = .001)
  expect_identical(attr(img, "texture_cache")$files, 1)
})

test_that("nearby bilinear taps, transformed UVs and wrap match a full EXR", {
  path = withr::local_tempfile(fileext = ".exr")
  full = withr::local_tempfile(fileext = ".exr")
  x = outer(1:129, 1:255, function(i, j) ((i * 3 + j) %% 17) / 16)
  libopenexr::write_exr(full, x, 1 - x, x)
  build_texture_pyramid(array(c(x, 1 - x, x), c(dim(x), 3)), path, 32)
  coords = texture_coordinates("uv", offset = c(.5, .5), rotation = 0)
  for (wrap in c("repeat", "clamp")) {
    tiled = texture_tiled(path, coordinates = coords, wrap = wrap)
    ref = texture_image(full, coordinates = coords, wrap = wrap)
    for (debug in c("color", "none")) {
      actual = render_tiled_panel(tiled, debug = debug)
      expected = render_tiled_panel(ref, debug = debug)
      expect_equal(as.numeric(actual), as.numeric(expected), tolerance = 1e-5)
      cache = attr(actual, "texture_cache")
      expect_lte(cache$bytes, cache$budget)
      expect_lt(cache$resident, cache$pages)
      expect_equal(cache$restarts, 1)
      expect_null(attr(expected, "texture_cache"))
    }
  }
})

test_that("a wider UV footprint filters high frequencies before shading", {
  path = withr::local_tempfile(fileext = ".exr")
  x = outer(1:512, 1:512, "+") %% 2
  build_texture_pyramid(x, path, 64)
  detail = render_tiled_panel(texture_tiled(path), .1)
  far = render_tiled_panel(texture_tiled(path), 1.8)
  mapping = texture_coordinates("uv", scale = 16, rotation = 37)
  scaled = render_tiled_panel(
    texture_tiled(path, coordinates = mapping, wrap = "repeat"),
    .1
  )
  expect_gt(sd(detail[,, 1]), .05)
  for (filtered in list(far, scaled)) {
    expect_lt(sd(filtered[,, 1]), .02)
    expect_equal(mean(filtered[,, 1]), .5, tolerance = .02)
  }
  limited = render_tiled_panel(texture_tiled(path), span = 1.9, samples = 64)
  stats = attr(limited, "texture_cache")
  expect_gt(stats$mip_bias, 0)
  expect_lte(stats$bytes, 1024^2)
  expect_lt(stats$restarts, 8)
  expect_equal(stats$retraced_pixels, 0)
})

test_that("animation reuses tiles and evicts prior views within one shared budget", {
  withr::local_options(list(cores = 2L))
  file = withr::local_tempfile(fileext = ".exr")
  build_texture_pyramid(matrix(seq(0, 1, length.out = 1024^2), 1024), file, 128)
  tex = texture_tiled(file)
  scene = xy_rect(
    xwidth = 2,
    ywidth = 2,
    material = diffuse(texture_mix(tex, tex))
  )
  motion = generate_camera_motion(
    list(c(0, 0, 5), c(.1, 0, 5)),
    frames = 4,
    type = "linear",
    progress = FALSE
  )
  motion$x = motion$dx = c(-.5, -.5, .5, -.5)
  motion$fov = 0
  motion$orthox = motion$orthoy = .14
  frames = render_animation(
    scene,
    camera_motion = motion,
    return_frames = FALSE,
    integrator_type = "nee",
    width = 48,
    height = 48,
    samples = 8,
    progress = FALSE,
    plot_scene = FALSE,
    denoise = FALSE,
    ambient_light = TRUE,
    preview = FALSE,
    texture_cache_mb = 1
  )
  expect_true(all(vapply(frames, is.character, TRUE)))
  cache = lapply(frames, attr, "texture_cache")
  expect_equal(cache[[1]]$files, 1)
  expect_equal(cache[[2]]$loads, cache[[1]]$loads)
  expect_gt(cache[[3]]$evictions, 0)
  expect_gt(cache[[4]]$loads, cache[[3]]$loads)
  expect_true(all(vapply(cache, function(x) x$bytes <= 1024^2, TRUE)))
})

test_that("Metal retries only pixels missing tiled data unless the mip bias changes", {
  file = withr::local_tempfile(fileext = ".exr")
  full = withr::local_tempfile(fileext = ".exr")
  x = outer(1:256, 1:256, "+") %% 2
  build_texture_pyramid(x, file, 32)
  libopenexr::write_exr(full, x, x, x)
  t = texture_tiled(file)
  near = suppressWarnings(render_tiled_panel(t, backend = "metal", samples = 4))
  report = attr(near, "wavefront")
  if (!isTRUE(report$used)) {
    expect_match(report$fallback, "not enabled|device|macOS 11")
    skip("Metal unavailable")
  }
  expect_equal(report$completed_samples, 4)
  expect_equal(attr(near, "texture_cache")$restarts, 1)
  # Evaluate both graphs in the same shader specialization so the paths
  # use identical lighting and differential arithmetic.
  reference = texture_mix(texture_image(full, wrap = "clamp"), t, weight = 0)
  expected = render_tiled_panel(reference, backend = "metal", samples = 4)
  expect_equal(as.numeric(near), as.numeric(expected), tolerance = 1e-5)
  # Shift the panel so half the rays miss the surface altogether.
  partial = render_tiled_panel(t, backend = "metal", samples = 4, x = 1)
  expected = render_tiled_panel(
    reference,
    backend = "metal",
    samples = 4,
    x = 1
  )
  retraced = attr(partial, "texture_cache")$retraced_pixels
  expect_gt(retraced, 0)
  expect_lt(retraced, 48^2)
  expect_equal(attr(partial, "wavefront")$completed_samples, 4)
  expect_equal(as.numeric(partial), as.numeric(expected), tolerance = 1e-5)
  far = render_tiled_panel(t, span = 1.9, backend = "metal")
  expect_lt(sd(far[,, 1]), .02)

  large = withr::local_tempfile(fileext = ".exr")
  build_texture_pyramid(outer(1:512, 1:512, "+") %% 2, large, 64)
  limited = render_tiled_panel(
    texture_tiled(large),
    span = 1.9,
    samples = 64,
    backend = "metal"
  )
  stats = attr(limited, "texture_cache")
  expect_gt(stats$mip_bias, 0)
  expect_gte(stats$retraced_pixels, 48^2 * stats$mip_bias)
  expect_lte(stats$bytes, stats$budget)
  expect_lt(sd(limited[,, 1]), .02)
})

test_that("GeoTIFF windows preserve RGB orientation and normalize byte samples", {
  skip_if_not_installed("terra")
  tif = withr::local_tempfile(fileext = ".tif")
  exr = withr::local_tempfile(fileext = ".exr")
  image = array(0, c(99, 153, 3))
  image[,, 1] = col(image[,, 1])
  image[,, 2] = row(image[,, 1])
  image[,, 3] = 200
  raster = terra::rast(image)
  terra::writeRaster(raster, tif, datatype = "INT1U")
  build_texture_pyramid(tif, exr, tile_size = 32, encoding = "linear")
  reference = withr::local_tempfile(fileext = ".exr")
  build_texture_pyramid(image / 255, reference, tile_size = 32)
  a = render_tiled_panel(texture_tiled(exr), debug = "color")
  b = render_tiled_panel(texture_tiled(reference), debug = "color")
  expect_equal(as.numeric(a), as.numeric(b))
})

test_that("interactive refinement replaces coarse samples before the sample limit", {
  skip_on_os("windows")
  withr::local_envvar(c(DISPLAY = ""))
  withr::local_options(list(cores = 2L))
  path = withr::local_tempfile(fileext = ".exr")
  build_texture_pyramid(outer(1:256, 1:256, "+") %% 2, path, 32)
  scene = xy_rect(
    xwidth = 2,
    ywidth = 2,
    material = diffuse(texture_tiled(path))
  )
  draw = function(preview) {
    set.seed(9)
    render_scene(
      scene,
      preview = preview,
      interactive = TRUE,
      width = 40,
      height = 40,
      samples = 1,
      denoise = FALSE,
      plot_scene = FALSE,
      progress = FALSE,
      fov = 0,
      ortho_dimensions = c(.15, .15),
      lookfrom = c(0, 0, 5),
      integrator_type = "nee",
      texture_cache_mb = 1,
      min_variance = 0,
      bloom = FALSE,
      max_depth = 2,
      ambient_light = TRUE,
      backgroundlow = "white",
      backgroundhigh = "white"
    )
  }
  invisible(capture.output(actual <- draw(TRUE)))
  expect_equal(attr(actual, "texture_cache")$restarts, 1)
  expect_equal(as.numeric(actual), as.numeric(draw(FALSE)), tolerance = 1e-5)
})
