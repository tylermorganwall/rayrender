#' Stream a large surface texture from disk
#'
#' Use a large image in the same materials and texture graphs as [texture_image()].
#' The renderer loads detail as the camera moves. Ordinary images are prepared
#' automatically and compatible tiled OpenEXR files are used directly.
#'
#' @param input Image filename, numeric matrix, row by column by channel array,
#'   or a function of `row, col, nrows, ncols` returning an RGB array for
#'   that window. Indices start at one in the upper left.
#' @param type Default `"color"`. Choose `"scalar"` for the mean of linear RGB.
#' @param coordinates Default `texture_coordinates("uv")`. UV scale, rotation
#'   and translation. Scale and rotation also transform the ray footprint.
#' @param wrap Default `"clamp"`. Extend the image boundary or use `"repeat"`
#'   to repeat the image across UV space.
#' @param tile_size Default `256L`. Edge length in pixels for newly built tiles.
#'   Use a power of two from 8 to 1024.
#' @param encoding Default `"auto"`. Use `"srgb"` for encoded colors or
#'   `"linear"` for scene-linear values. Auto treats scalar data, EXR and HDR
#'   files, numeric inputs and functions as linear and other color files as sRGB.
#' @param cache_dir Default `NULL`. Directory for prepared textures. Files and
#'   keyed functions use the rayrender user cache by default. Numeric images
#'   use temporary files unless you supply a directory for reuse by content.
#' @param dimensions Default `NULL`. For a window function supply
#'   `c(height, width)` in pixels.
#' @param cache_key Default `NULL`. Optional string identifying a window
#'   function's data and processing. Change it when either changes. Without
#'   a key the function runs for every new texture and uses a temporary file.
#' @param filename Default `NULL`. Previous name for `input`. Supply only one.
#' @return A `ray_texture` descriptor holding the prepared file path and UV mapping.
#' @export
#' @md
#' @details
#' Keep the file referenced by the texture until rendering ends. Temporary
#' files last for the R session. File cache entries depend on the normalized
#' source path, file size, modification time, tile size and resolved encoding.
#' Old entries remain usable by existing scenes. Mapping and wrapping can
#' change without rebuilding. The disk cache is separate from render memory.
#'
#' Pyramids contain linear half-precision RGB. Grayscale is replicated across
#' channels and alpha is ignored. Existing compatible pyramids already have
#' their own tile size and linear encoding. With `terra` installed, TIFFs are
#' read in windows and unsigned 8- and 16-bit samples are scaled to zero to one.
#' Other image formats are decoded in memory once during preparation.
#'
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
#' Metal pixel retry buffers are additional.
#' @examples
#' # Reuse a prepared surface image across materials and camera positions.
#' photo = tempfile(fileext = ".png")
#' png::writePNG(matrix(seq(0, 1, length.out = 256^2), 256), photo)
#' paint = texture_tiled(photo, cache_dir = tempdir())
#' scene = sphere(material = diffuse(paint))
#' if (interactive()) {
#'   render_scene(scene, texture_cache_mb = 32, interactive = TRUE)
#' }
#' unlink(photo)
#'
#' # Generate only the requested window of a procedural image at a time.
#' ramp = function(row, col, nrows, ncols) {
#'   values = (col + seq_len(ncols) - 2) / 511
#'   array(rep(values, each = nrows), c(nrows, ncols, 3))
#' }
#' mask = texture_tiled(ramp, type = "scalar", dimensions = c(256, 512))
#' paint = diffuse(texture_mix("navy", "white", mask))
texture_tiled = function(
  input,
  type = "color",
  coordinates = texture_coordinates("uv"),
  wrap = "clamp",
  tile_size = 256L,
  encoding = "auto",
  cache_dir = NULL,
  dimensions = NULL,
  cache_key = NULL,
  filename = NULL
) {
  if (missing(input)) {
    input = filename
  } else if (!is.null(filename)) {
    stop("Supply only one of input and filename.", call. = FALSE)
  }
  type = match.arg(type, c("color", "scalar"))
  wrap = match.arg(wrap, c("clamp", "repeat"))
  coordinates = texture_mapping(coordinates)
  if (coordinates$space != "uv") {
    stop("Tiled textures require UV coordinates.", call. = FALSE)
  }
  if (
    !is.numeric(tile_size) ||
      length(tile_size) != 1L ||
      !tile_size %in% 2^(3:10)
  ) {
    stop("tile_size must be a power of two from 8 to 1024.", call. = FALSE)
  }
  if (
    !is.null(cache_dir) &&
      (!is.character(cache_dir) ||
        length(cache_dir) != 1L ||
        is.na(cache_dir) ||
        !nzchar(cache_dir))
  ) {
    stop("Supply a single cache directory.", call. = FALSE)
  }
  if (
    !is.null(cache_key) &&
      (!is.function(input) ||
        !is.character(cache_key) ||
        length(cache_key) != 1L ||
        is.na(cache_key) ||
        !nzchar(cache_key))
  ) {
    stop(
      "Supply cache_key as a nonempty string for a window function.",
      call. = FALSE
    )
  }
  path = prepare_tiled_texture(
    input,
    type,
    as.integer(tile_size),
    encoding,
    cache_dir,
    dimensions,
    cache_key
  )
  texture_node(
    "tiled",
    type,
    filename = path,
    coordinates = coordinates,
    wrap = wrap
  )
}

#' @param input An image, filename or window function.
#' @param type Scalar or color output.
#' @param tile_size Edge length of each new tile in pixels.
#' @param encoding Requested source color encoding.
#' @param cache_dir Optional directory for prepared textures.
#' @param dimensions Dimensions of a window source in rows and columns.
#' @param cache_key Optional caller-supplied identity for a window source.
#' @return Absolute path of a streamable texture.
#' @keywords internal
#' @noRd
prepare_tiled_texture = function(
  input,
  type,
  tile_size,
  encoding,
  cache_dir,
  dimensions,
  cache_key
) {
  # Only files have a cheap, stable identity. A closure may read mutable
  # rasters or environment state that cannot be inferred from its body.
  identity = NULL
  if (is.character(input)) {
    if (
      length(input) != 1L ||
        is.na(input) ||
        !file.exists(input) ||
        dir.exists(input)
    ) {
      stop("Expected an existing texture image.", call. = FALSE)
    }
    input = normalizePath(input, mustWork = TRUE)
    info = file.info(input, extra_cols = FALSE)
    identity = list(
      path = input,
      size = info$size,
      mtime = as.numeric(info$mtime)
    )
  } else if (is.function(input)) {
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
    dimensions = as.integer(dimensions)
    if (!is.null(cache_key)) {
      identity = list(window = cache_key, dimensions = dimensions)
    }
  } else if (
    is.numeric(input) && length(dim(input)) %in% 2:3 && length(input) > 0L
  ) {
    if (!is.null(cache_dir)) identity = list(pixels = input)
  } else {
    stop(
      "Expected a numeric image, filename or window function.",
      call. = FALSE
    )
  }

  encoding = texture_image_encoding(input, type, encoding)
  if (
    is.character(input) &&
      tolower(tools::file_ext(input)) == "exr" &&
      is_texture_pyramid(input)
  ) {
    return(input)
  }
  if (is.null(identity)) {
    return(build_texture_pyramid(
      input,
      tempfile("texture-", fileext = ".exr"),
      tile_size,
      encoding,
      dimensions
    ))
  }
  if (is.null(cache_dir)) {
    cache_dir = file.path(tools::R_user_dir("rayrender", "cache"), "textures")
  }
  cache_dir = path.expand(cache_dir)
  if (!dir.exists(cache_dir)) {
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(cache_dir)) {
      stop(
        "Could not create texture cache directory ",
        cache_dir,
        ".",
        call. = FALSE
      )
    }
  }
  # Serialize to disk so a persistent numeric source needs no second full image in memory.
  key = tempfile()
  on.exit(unlink(key), add = TRUE)
  saveRDS(
    list(identity, tile_size, encoding),
    key,
    version = 2,
    compress = FALSE
  )
  path = file.path(
    cache_dir,
    paste0("texture-v1-", unname(tools::md5sum(key)), ".exr")
  )
  if (file.exists(path) && is_texture_pyramid(path)) {
    return(normalizePath(path))
  }
  build_texture_pyramid(input, path, tile_size, encoding, dimensions)
}

#' @param input Validated source image, file path or window function.
#' @param output Destination EXR in the texture cache.
#' @param tile_size Tile edge length in pixels.
#' @param encoding Resolved source color encoding.
#' @param dimensions Dimensions of a window source in rows and columns.
#' @return Absolute path of the completed pyramid.
#' @keywords internal
#' @noRd
build_texture_pyramid = function(
  input,
  output,
  tile_size,
  encoding,
  dimensions
) {
  if (is.character(input)) {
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
    window = function(row, col, nrows, ncols) {
      pixels = input(row, col, nrows, ncols)
      if (!is.numeric(pixels) || !identical(dim(pixels), c(nrows, ncols, 3L))) {
        stop("Expected a numeric nrows by ncols by 3 array.", call. = FALSE)
      }
      as.numeric(pixels)
    }
  } else {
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
  # Publish only complete pyramids. Another worker may already have built
  # the same entry while this process was reading the input.
  if (file.exists(output) && is_texture_pyramid(output)) {
    return(normalizePath(output))
  }
  if (!file.rename(tmp, output)) {
    stop(
      "Could not save the texture pyramid in ",
      dirname(output),
      ".",
      call. = FALSE
    )
  }
  normalizePath(output)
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
