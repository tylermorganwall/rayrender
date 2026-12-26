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

test_that("ordinary images stream through the same texture graph as texture_image", {
  expect_false("build_texture_pyramid" %in% getNamespaceExports("rayrender"))
  cache = withr::local_tempdir()
  photo = withr::local_tempfile(fileext = ".png")
  png::writePNG(array(.5, c(53, 71, 3)), photo)
  coords = texture_coordinates("uv", scale = 2, offset = c(.1, .4))
  for (type in c("color", "scalar")) {
    image = texture_image(photo, type, coordinates = coords, wrap = "repeat")
    tiled = texture_tiled(photo, type, coords, "repeat", cache_dir = cache)
    expect_s3_class(tiled, "ray_texture")
    expect_identical(tiled$coordinates, image$coordinates)
    expect_identical(tiled$wrap, image$wrap)
    expect_identical(tiled$type, image$type)
    if (type == "scalar") {
      tiled = texture_mix("black", "white", tiled)
      image = texture_mix("black", "white", image)
    }
    a = render_tiled_panel(tiled, debug = "color")
    b = render_tiled_panel(image, debug = "color")
    expect_equal(as.numeric(a), as.numeric(b), tolerance = .001)
  }
  expect_length(list.files(cache), 2L)
  expect_error(texture_tiled(photo, filename = photo), "only one")
  expect_error(texture_tiled(photo, coordinates = texture_coordinates()), "UV")
  expect_error(texture_tiled("absent.exr"), "existing")
  expect_error(texture_tiled(photo, cache_dir = ""), "cache directory")
  expect_error(texture_tiled(photo, cache_key = "bad"), "window function")
})

test_that("disk entries are reused, validated and invalidated without changing existing scenes", {
  cache = file.path(withr::local_tempdir(), "subdir")
  photo = withr::local_tempfile(fileext = ".png")
  png::writePNG(matrix(.25, 57, 64), photo)
  a = texture_tiled(photo, cache_dir = cache)
  expect_identical(dirname(a$filename), normalizePath(cache))
  Sys.setFileTime(a$filename, Sys.time() - 60)
  original = file.mtime(a$filename)
  b = texture_tiled(
    filename = photo,
    cache_dir = cache,
    wrap = "repeat",
    encoding = "srgb"
  )
  expect_identical(a$filename, b$filename)
  expect_identical(file.mtime(b$filename), original)
  expect_identical(texture_tiled(a$filename)$filename, a$filename)
  expect_false(identical(
    texture_tiled(photo, tile_size = 64, cache_dir = cache)$filename,
    a$filename
  ))
  expect_false(identical(
    texture_tiled(photo, encoding = "linear", cache_dir = cache)$filename,
    a$filename
  ))
  writeLines("truncated", a$filename)
  expect_identical(texture_tiled(photo, cache_dir = cache), a)
  expect_true(is_texture_pyramid(a$filename))
  png::writePNG(matrix(.75, 57, 64), photo)
  Sys.setFileTime(photo, Sys.time() + 60)
  changed = texture_tiled(photo, cache_dir = cache)
  expect_false(identical(changed$filename, a$filename))
  expect_true(file.exists(a$filename))
  expect_gt(
    mean(render_tiled_panel(changed, debug = "color")),
    mean(render_tiled_panel(a, debug = "color"))
  )
})

test_that("numeric and window inputs can use temporary or reusable pyramids", {
  cache = withr::local_tempdir()
  calls = 0L
  window = function(row, col, nrows, ncols) {
    calls <<- calls + 1L
    array(.5, c(nrows, ncols, 3L))
  }
  expect_error(texture_tiled(window), "dimensions")
  expect_error(texture_tiled(window, dimensions = c(1.5, 1)), "dimensions")
  expect_error(texture_tiled(matrix(1), tile_size = 17), "power of two")
  expect_error(texture_tiled(matrix(NA_real_), cache_dir = cache), "finite")
  expect_length(list.files(cache, all.files = TRUE, no.. = TRUE), 0L)
  tex = texture_tiled(
    window,
    type = "scalar",
    tile_size = 16,
    encoding = "srgb",
    dimensions = c(63, 131),
    cache_dir = cache,
    cache_key = "v1"
  )
  expect_identical(calls, 36L)
  same = texture_tiled(
    window,
    tile_size = 16L,
    encoding = "srgb",
    dimensions = c(63L, 131L),
    cache_dir = cache,
    cache_key = "v1"
  )
  expect_identical(tex$filename, same$filename)
  expect_identical(calls, 36L)
  other = texture_tiled(
    window,
    tile_size = 16,
    encoding = "srgb",
    dimensions = c(63, 131),
    cache_dir = cache,
    cache_key = "v2"
  )
  expect_identical(calls, 72L)
  expect_false(identical(other$filename, tex$filename))
  temp = texture_tiled(window, dimensions = c(2, 3))
  expect_identical(dirname(temp$filename), normalizePath(tempdir()))
  expect_false(identical(
    temp$filename,
    texture_tiled(window, dimensions = c(2, 3))$filename
  ))
  x = matrix(0.4, 3, 5)
  expect_identical(dirname(texture_tiled(x)$filename), normalizePath(tempdir()))
  persistent = texture_tiled(x, cache_dir = cache)
  expect_identical(persistent, texture_tiled(x, cache_dir = cache))
  expect_false(identical(persistent, texture_tiled(x + 1, cache_dir = cache)))
  expect_error(render_tiled_panel(tex, budget = Inf), "texture_cache_mb")
  img = render_tiled_panel(texture_mix("black", "white", tex), debug = "color")
  expect_equal(mean(img[,, 1]), .21404, tolerance = .001)
  expect_identical(attr(img, "texture_cache")$files, 1)
})

test_that("nearby bilinear taps, transformed UVs and wrap match a full EXR", {
  full = withr::local_tempfile(fileext = ".exr")
  x = outer(1:129, 1:255, function(i, j) ((i * 3 + j) %% 17) / 16)
  libopenexr::write_exr(full, x, 1 - x, x)
  cache = withr::local_tempdir()
  path = texture_tiled(full, tile_size = 32, cache_dir = cache)$filename
  expect_false(identical(path, normalizePath(full)))
  expect_identical(texture_tiled(filename = path)$filename, path)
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
  x = outer(1:512, 1:512, "+") %% 2
  path = texture_tiled(x, tile_size = 64)$filename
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
  tex = texture_tiled(
    matrix(seq(0, 1, length.out = 1024^2), 1024),
    tile_size = 128
  )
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
  full = withr::local_tempfile(fileext = ".exr")
  x = outer(1:256, 1:256, "+") %% 2
  t = texture_tiled(x, tile_size = 32)
  libopenexr::write_exr(full, x, x, x)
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

  large = texture_tiled(outer(1:512, 1:512, "+") %% 2, tile_size = 64)
  limited = render_tiled_panel(
    large,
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
  image = array(0, c(99, 153, 3))
  image[,, 1] = col(image[,, 1])
  image[,, 2] = row(image[,, 1])
  image[,, 3] = 200
  raster = terra::rast(image)
  terra::writeRaster(raster, tif, datatype = "INT1U")
  tiled = texture_tiled(
    tif,
    tile_size = 32,
    encoding = "linear",
    cache_dir = withr::local_tempdir()
  )
  reference = texture_tiled(image / 255, tile_size = 32)
  a = render_tiled_panel(tiled, debug = "color")
  b = render_tiled_panel(reference, debug = "color")
  expect_equal(as.numeric(a), as.numeric(b))
})

test_that("interactive refinement replaces coarse samples before the sample limit", {
  skip_on_os("windows")
  withr::local_envvar(c(DISPLAY = ""))
  withr::local_options(list(cores = 2L))
  tiles = texture_tiled(outer(1:256, 1:256, "+") %% 2, tile_size = 32)
  scene = xy_rect(
    xwidth = 2,
    ywidth = 2,
    material = diffuse(tiles)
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
