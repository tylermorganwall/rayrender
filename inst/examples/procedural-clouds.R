# Source this example after rayshader::plot_3d(). Leave the active rgl view
# unchanged and pass camera and lighting overrides on to render_highquality().
perlin_cloud_layer = function(...) rayrender::cloud(...)

perlin_cloud_density = function(...) {
  perlin_cloud_layer(...)$shape_info[[1]]$medium$density
}

render_perlin_cloud_scene = function(
  altitude = 1000,
  cloud_height = 500,
  cloud_width = NULL,
  cloud_depth = NULL,
  center = NULL,
  units = c("meters", "kilometers", "feet"),
  elevation_units = c("meters", "kilometers", "feet"),
  altitude_reference = c("absolute", "terrain"),
  meters_per_scene_unit = NULL,
  crop_to_extent = FALSE,
  resolution = 128,
  seed = 42,
  t = 0,
  animation_seed = 1,
  scene_elements = NULL,
  integrator_type = "nee",
  ...
) {
  if (!identical(integrator_type, "nee")) {
    stop("Cloud volumes require integrator_type = 'nee'.")
  }
  if (!is.logical(crop_to_extent) || length(crop_to_extent) != 1L || is.na(crop_to_extent)) {
    stop("crop_to_extent must be TRUE or FALSE.")
  }
  if (!is.numeric(cloud_height) || length(cloud_height) != 1L ||
      !is.finite(cloud_height) || cloud_height <= 0) {
    stop("cloud_height must be positive and finite.")
  }
  info = rayshader::get_scene_metadata()
  bounds = info$scene_bounds
  horizontal = c("x", "z")
  if (is.null(meters_per_scene_unit)) {
    aspect = info$geographic_aspect
    meters_per_scene_unit = aspect$cell_meters[horizontal] / aspect$scale[horizontal]
  }
  if (!is.numeric(meters_per_scene_unit) ||
      !length(meters_per_scene_unit) %in% 1:2 ||
      any(!is.finite(meters_per_scene_unit) | meters_per_scene_unit <= 0)) {
    stop("Physical cloud sizes require spatial distance metadata or meters_per_scene_unit.")
  }
  meters = c(meters = 1, kilometers = 1000, feet = 0.3048)
  unit = meters[[match.arg(units)]]
  vertical = unit / meters[[match.arg(elevation_units)]] / info$effective_zscale
  size = unname(info$scene_dimensions)
  scale_xz = unit / rep_len(meters_per_scene_unit, 2)
  if (!is.null(cloud_width)) size[1] = cloud_width * scale_xz[1]
  if (!is.null(cloud_depth)) size[3] = cloud_depth * scale_xz[2]
  size[2] = cloud_height * vertical
  position = unname(rowMeans(bounds))
  position[2] = altitude * vertical + size[2] / 2
  if (match.arg(altitude_reference) == "terrain") {
    position[2] = position[2] + bounds["y", "max"]
  }
  if (!is.null(center)) {
    if (!is.numeric(center) || length(center) != 2L || any(!is.finite(center))) {
      stop("center must be a finite pair of map coordinates.")
    }
    extent = info$extent_3d
    if (is.null(extent)) stop("A spatial center requires a map extent.")
    fraction = (center - extent[c("xmin", "ymin")]) /
      (extent[c("xmax", "ymax")] - extent[c("xmin", "ymin")])
    position[c(1, 3)] = c(bounds["x", "min"], bounds["z", "max"]) +
      fraction * info$scene_dimensions[horizontal] * c(1, -1)
  }

  view = rgl::par3d()
  origin = rowMeans(matrix(view$bbox, nrow = 3, byrow = TRUE))
  pan = solve(view$userMatrix[1:3, 1:3], view$userMatrix[1:3, 4])
  world = (position - origin + pan) * view$scale
  layer = perlin_cloud_layer(
    world[1], world[2], world[3],
    width = size[1] * view$scale[1],
    height = size[2] * view$scale[2],
    depth = size[3] * view$scale[3],
    resolution = resolution, seed = seed, t = t, animation_seed = animation_seed
  )
  if (crop_to_extent) {
    # Clip only the box. Keep the density grid in its original world position.
    axes = c(1, 3)
    lower = pmax(position[axes] - size[axes] / 2, bounds[horizontal, "min"])
    upper = pmin(position[axes] + size[axes] / 2, bounds[horizontal, "max"])
    if (any(lower >= upper)) stop("Cloud does not overlap the terrain extent.")
    offset = numeric(3)
    offset[axes] = ((lower + upper) / 2 - position[axes]) * view$scale[axes]
    layer$x = layer$x + offset[1]
    layer$z = layer$z + offset[3]
    shape = layer$shape_info[[1]]
    shape$shape_properties$boxinfo[axes] = (upper - lower) * view$scale[axes]
    shape$medium$bounds = sweep(shape$medium$bounds, 2, offset, "-")
    layer$shape_info[[1]] = shape
  }
  if (!is.null(scene_elements)) {
    layer = rayrender::add_object(scene_elements, layer)
  }
  rayshader::render_highquality(
    scene_elements = layer, integrator_type = integrator_type, ...
  )
}
