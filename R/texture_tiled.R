#' Build a tiled texture pyramid
#'
#' Prepare imagery once for zooming and flying over a textured surface.
#' Writes a mipmapped OpenEXR with linear half-precision RGB channels.
#'
#' @param input Image filename, numeric matrix, or row by column by channel
#'   array. For large images supply a function of `row, col, nrows, ncols`
#'   returning a numeric RGB array for that window. Indices start at one in
#'   the upper left. A function lets you read a file-backed raster in tiles.
#' @param output New EXR filename. The destination must not already exist.
#' @param tile_size Default `256L`. Edge length in pixels, a power of two
#'   between 8 and 1024. Smaller tiles reduce overfetch around small objects.
#' @param encoding Default `"auto"`. Use `"srgb"` for encoded colors and
#'   `"linear"` for scene-linear values or data. Auto treats arrays, functions,
#'   EXR and HDR files as linear and other image files as sRGB.
#' @param dimensions Default `NULL`. For a window function supply
#'   `c(height, width)` in pixels.
#' @return The absolute output path, invisibly. Pass it to [texture_tiled()].
#' @export
#' @md
#' @details
#' Numeric colors usually range from zero to one. Values outside this range
#' are preserved within half precision. The builder ignores alpha and
#' replicates grayscale across RGB. It averages colors in linear light.
#' When `terra` is installed, TIFF input is read in windows. Unsigned 8-bit
#' and 16-bit samples are divided by 255 and 65535 respectively. Other
#' filenames are decoded once by [rayimage::ray_read_image()]. Window input
#' avoids decoding the full source. Pyramid construction uses working space
#' for one tile per resolution level.
#' @examples
#' # A window function can generate tiles without allocating the source image.
#' ramp = function(row, col, nrows, ncols) {
#'   values = (col + seq_len(ncols) - 2) / 511
#'   array(rep(values, each = nrows), c(nrows, ncols, 3))
#' }
#' file = tempfile(fileext = ".exr")
#' build_texture_pyramid(ramp, file, dimensions = c(256, 512))
#' mat = diffuse(texture_tiled(file))
#' unlink(file)
build_texture_pyramid = function(
  input,
  output,
  tile_size = 256L,
  encoding = "auto",
  dimensions = NULL
) {
  encoding = match.arg(encoding, c("auto", "linear", "srgb"))
  if (
    !is.character(output) ||
      length(output) != 1L ||
      is.na(output) ||
      tolower(tools::file_ext(output)) != "exr" ||
      file.exists(output) ||
      !dir.exists(dirname(output))
  ) {
    stop(
      "Supply a new .exr output path in an existing directory.",
      call. = FALSE
    )
  }
  if (
    !is.numeric(tile_size) ||
      length(tile_size) != 1L ||
      !tile_size %in% 2^(3:10)
  ) {
    stop("tile_size must be a power of two from 8 to 1024.", call. = FALSE)
  }
  if (is.character(input)) {
    if (length(input) != 1L || is.na(input) || !file.exists(input)) {
      stop("Expected an existing input image.", call. = FALSE)
    }
    if (
      encoding == "auto" &&
        !tolower(tools::file_ext(input)) %in% c("exr", "hdr")
    ) {
      encoding = "srgb"
    }
    if (
      tolower(tools::file_ext(input)) %in%
        c("tif", "tiff") &&
        requireNamespace("terra", quietly = TRUE)
    ) {
      raster = terra::rast(input)
      bands = if (terra::nlyr(raster) < 3L) rep(1L, 3L) else 1:3
      types = terra::datatype(raster)[bands]
      divisor = ifelse(
        types == "INT1U",
        255,
        ifelse(types == "INT2U", 65535, 1)
      )
      dimensions = c(nrow(raster), ncol(raster))
      terra::readStart(raster)
      on.exit(terra::readStop(raster), add = TRUE)
      input = function(row, col, nrows, ncols) {
        values = terra::readValues(
          raster,
          row = row,
          col = col,
          nrows = nrows,
          ncols = ncols,
          mat = TRUE
        )
        # Raster cells are row-major. Convert once per window to R image order.
        values = sweep(values[, bands, drop = FALSE], 2, divisor, "/")
        aperm(array(values, c(ncols, nrows, 3L)), c(2L, 1L, 3L))
      }
    } else {
      # Keep encoded values until we can linearize each tile before filtering.
      input = rayimage::ray_read_image(input, source_linear = TRUE)
    }
  }
  if (is.function(input)) {
    if (
      !is.numeric(dimensions) ||
        length(dimensions) != 2L ||
        any(
          !is.finite(dimensions) |
            dimensions < 1 |
            dimensions > .Machine$integer.max |
            dimensions != floor(dimensions)
        )
    ) {
      stop(
        "Supply dimensions = c(height, width) for a window function.",
        call. = FALSE
      )
    }
    window = function(row, col, nrows, ncols) {
      pixels = input(row, col, nrows, ncols)
      if (!is.numeric(pixels) || !identical(dim(pixels), c(nrows, ncols, 3L))) {
        stop("Expected a numeric nrows by ncols by 3 array.", call. = FALSE)
      }
      as.numeric(pixels)
    }
  } else {
    if (
      !is.numeric(input) || !length(dim(input)) %in% 2:3 || any(dim(input) == 0)
    ) {
      stop(
        "Expected a numeric image, filename or window function.",
        call. = FALSE
      )
    }
    dimensions = dim(input)[1:2]
    if (is.matrix(input)) {
      dim(input) = c(dimensions, 1L)
    }
    channels = if (dim(input)[3] < 3) rep(1L, 3L) else 1:3
    window = function(row, col, nrows, ncols) {
      as.numeric(input[
        row + seq_len(nrows) - 1L,
        col + seq_len(ncols) - 1L,
        channels,
        drop = FALSE
      ])
    }
  }
  tmp = tempfile(tmpdir = dirname(output), fileext = ".exr")
  on.exit(unlink(tmp), add = TRUE)
  write_texture_pyramid(
    tmp,
    dimensions[2],
    dimensions[1],
    tile_size,
    window,
    encoding == "srgb"
  )
  if (file.exists(output) || !file.rename(tmp, output)) {
    stop("Could not save the texture pyramid.", call. = FALSE)
  }
  invisible(normalizePath(output))
}

#' Stream a tiled texture from disk
#'
#' Use a large image in a material while keeping only the visible detail
#' and a coarse overview in memory. Supply the result wherever a composable
#' texture is accepted, for example as the color in [diffuse()].
#'
#' @param filename Mipmapped RGB OpenEXR made by [build_texture_pyramid()].
#' @param type Default `"color"`. Choose `"scalar"` for the mean of linear RGB.
#' @param coordinates Default `texture_coordinates("uv")`. UV scale, rotation
#'   and translation. Scale and rotation also transform the ray footprint.
#' @param wrap Default `"clamp"`. Extend the image boundary or use `"repeat"`
#'   to tile the image across UV space.
#' @return A `ray_texture` descriptor holding the path and UV mapping.
#' @export
#' @md
#' @details
#' [render_scene()] and [render_animation()] share one `texture_cache_mb`
#' budget across tiled images in a scene. Rays request tiles at two adjacent
#' resolutions using the UV ray differentials. A missing footprint requests
#' the finest level. Unavailable pages fall back to a coarser resident mip.
#' The first sample of each view selects the working set, including secondary
#' rays. If it cannot fit, the renderer retries with coarser levels.
#'
#' Interactive previews show a coarse sample and accept camera input while
#' tiles load in the background. Accumulation restarts when detail arrives.
#' Offline renders resolve the first pass before accumulating final samples.
#' Metal retries only pixels that needed missing tiles, unless the mip bias
#' changes for the entire view. CPU renders repeat the full pass. Later rays
#' outside that working set use resident detail.
#'
#' Inspect `attr(image, "texture_cache")` for allocation, cumulative page
#' loads, evictions, refinement restarts and the current view's extra mip
#' levels (`mip_bias`). `retraced_pixels` counts cumulative pixel retries
#' before Metal commits samples, including whole passes on bias changes.
#' It is zero on the CPU. The cache budget covers the table and resident
#' texels. File metadata, decoder workspace, temporary transfer batches and
#' Metal's miss flags (four bytes per pixel) and retry list are additional.
#' @examples
#' # The descriptor retains a file reference, so keep it until rendering ends.
#' file = tempfile(fileext = ".exr")
#' build_texture_pyramid(matrix(seq(0, 1, length.out = 256^2), 256), file)
#' scene = sphere(material = diffuse(texture_tiled(file)))
#' if (interactive()) {
#'   render_scene(scene, texture_cache_mb = 32, interactive = TRUE)
#' }
#' unlink(file)
texture_tiled = function(
  filename,
  type = "color",
  coordinates = texture_coordinates("uv"),
  wrap = "clamp"
) {
  type = match.arg(type, c("color", "scalar"))
  wrap = match.arg(wrap, c("clamp", "repeat"))
  coordinates = texture_mapping(coordinates)
  if (coordinates$space != "uv") {
    stop("Tiled textures require UV coordinates.", call. = FALSE)
  }
  if (
    !is.character(filename) ||
      length(filename) != 1L ||
      is.na(filename) ||
      !file.exists(filename) ||
      dir.exists(filename) ||
      tolower(tools::file_ext(filename)) != "exr"
  ) {
    stop("Supply an existing mipmapped .exr file.", call. = FALSE)
  }
  texture_node(
    "tiled",
    type,
    filename = normalizePath(filename),
    coordinates = coordinates,
    wrap = wrap
  )
}

#' @param mb Requested cache size in MiB.
#' @return Validated cache size in MiB.
#' @keywords internal
#' @noRd
texture_cache_size = function(mb) {
  if (
    !is.numeric(mb) ||
      length(mb) != 1L ||
      !is.finite(mb) ||
      mb < 1 ||
      mb > 16384
  ) {
    stop("texture_cache_mb must be between 1 and 16384 MiB.", call. = FALSE)
  }
  as.double(mb)
}
