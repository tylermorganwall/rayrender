# Run from the rayrender repository root after installing the package.
# Reproduce the 7 x 6 / 2 glass pairs, seven sensor returns and their sums.
library(rayrender)

profile = readRDS(camera_lens(
  "petzval",
  film_size = 55,
  focal_distance = 2.88,
  ghosts = lens_ghosts(
    method = "trace",
    coating_nm = 95,
    sensor_reflectance = .02
  )
))
glass = profile$prescription
faces = sum(glass[, 3] > 0)
stopifnot(faces == 7L)
rear = 1000 * profile$coefficients[1, 1]
width = 288L
height = 192L
pitch = 55 / sqrt(width^2 + height^2)
sensor = c(rear, width * pitch, height * pitch)
iris = profile$optics[["aperture"]] / 2

# Parallel incident rays from one off-axis white light. Integrate over the
# entrance disc with the surface slope and projected area of the first face.
n = 4194304L
radius = glass[1, 4] / 2
# Work in blocks so a full transfer table need never fit in memory.
sample_block = function(k) {
  k = k - .5
  r = radius * sqrt(k / n)
  azimuth = k * pi * (3 - sqrt(5))
  rays = cbind(r * cos(azimuth), r * sin(azimuth), .08, .02)
  sag_slope = r / sqrt(glass[1, 1]^2 - r^2)
  cosine = (1 - sag_slope * (.08 * cos(azimuth) + .02 * sin(azimuth))) /
    sqrt(1 + .08^2 + .02^2)
  weight = cosine * pi * radius^2 / (n * pitch^2)

  # Use the package's exact transfer for each pair. Its output is at the rear
  # vertex. Project onto the untilted sensor and splat into linear RGB pixels.
  footprint = function(pair) {
    hit = rayrender:::ghost_transfers_rcpp(
      glass,
      profile$ghosts,
      rays,
      pair,
      iris,
      sensor
    )
    x = (width + 1) / 2 - (hit[, 3] + rear * hit[, 5]) / pitch
    y = (height + 1) / 2 + (hit[, 4] + rear * hit[, 6]) / pitch
    image = matrix(0, nrow = height * width, ncol = 3)
    for (dy in 0:1) {
      for (dx in 0:1) {
        col = floor(x) + dx
        row = floor(y) + dy
        valid = which(
          hit[, 1] > 0 & col >= 1 & col <= width & row >= 1 & row <= height
        )
        if (!length(valid)) {
          next
        }
        pixel = (col[valid] - 1) * height + row[valid]
        contribution = weight[valid] *
          (1 - abs(x[valid] - col[valid])) *
          (1 - abs(y[valid] - row[valid]))
        sums = rowsum(
          hit[valid, 9:11, drop = FALSE] * contribution,
          pixel,
          reorder = FALSE
        )
        indices = unique(pixel)
        image[indices, ] = image[indices, , drop = FALSE] + sums
      }
    }
    array(image, c(height, width, 3))
  }
  lapply(seq_len(choose(faces, 2) + faces), footprint)
}

# Tiles 1–21 follow the native glass order (deeper face first, then front
# face). Tiles 22–28 follow the same order for returns from the sensor.
paths = NULL
for (start in seq(1L, n, by = 131072L)) {
  next_paths = sample_block(start:(start + 131071L))
  paths = if (is.null(paths)) next_paths else Map(`+`, paths, next_paths)
}
glass_only = Reduce(`+`, paths[1:21])
sensor_only = Reduce(`+`, paths[22:28])
tiles = c(paths, list(glass_only, sensor_only, glass_only + sensor_only))
stopifnot(
  all(is.finite(tiles[[31]])),
  sum(glass_only) > 0,
  sum(sensor_only) > 0
)
# Use one logarithmic scale across all paths, including the summed images.
maximum = max(tiles[[31]])
atlas = array(0, c(4 * height, 8 * width, 3))
for (i in seq_along(tiles)) {
  row = ((i - 1) %/% 8) * height + seq_len(height)
  col = ((i - 1) %% 8) * width + seq_len(width)
  atlas[row, col, ] = log1p(1e6 * tiles[[i]] / maximum) / log1p(1e6)
}
png::writePNG(atlas, "vignettes/figures/attachment-ghosts/petzval-pairs.png")
