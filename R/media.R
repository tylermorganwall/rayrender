#' Homogeneous Participating Medium
#'
#' Describe a medium independently of the surface that contains it. Attach it to
#' closed objects with [set_medium()]. The default integrator uses Metal when
#' available, otherwise CPU NEE.
#'
#' @param sigma_a Default `0`. Absorption coefficient, a nonnegative number or RGB
#'   vector, per world-space distance unit.
#' @param sigma_s Default `1`. Scattering coefficient, a nonnegative number or RGB
#'   vector, per world-space distance unit.
#' @param density_scale Default `1`. Nonnegative multiplier for both coefficients.
#' @param g Default `0`. Henyey-Greenstein asymmetry, strictly between -1 and 1.
#'   Positive values scatter forward along the incident light direction.
#' @param emission Default `0`. Nonnegative scalar or RGB emitted radiance `Le`.
#'   Color names are also accepted. The volume source is `sigma_a * Le`.
#' @param temperature Default `NULL`. Blackbody temperature in kelvin. Mutually
#'   exclusive with nonzero `emission`.
#' @param emission_scale Default `1`. Nonnegative multiplier for emitted radiance.
#' @param temperature_scale Default `1`. Nonnegative multiplier applied after
#'   subtracting `temperature_offset` from the temperature.
#' @param temperature_offset Default `0`. Offset subtracted from temperatures.
#' @param medium_transform Default `diag(4)`. Invertible affine matrix mapping
#'   medium coordinates into the containing object's local coordinates.
#' @param haze Default `TRUE`. Include clear-air atmospheric haze inside this
#'   medium when enabled by [sky_light()], subject to `haze_density_threshold`.
#'   Set `FALSE` to skip its atmospheric in-scattering and extinction throughout
#'   the entire boundary, including empty cells, regardless of the threshold.
#'   The medium's own scattering,
#'   absorption, and emission remain active. In nested media the innermost
#'   medium's setting applies;
#'   `sky_light(haze_in_volumes = FALSE)` overrides all media. This is an
#'   approximation and may affect thin clouds, edges, or low-altitude haze.
#' @param haze_density_threshold Default `NULL`. With `haze = TRUE`, omit haze
#'   only where interpolated density times `density_scale` is at least this
#'   positive number. Lower-density regions and empty space retain haze. A
#'   homogeneous medium has density one before scaling. `NULL` includes haze
#'   throughout the boundary. Ignored with `haze = FALSE` or global haze exclusion.
#'   The threshold measures density, not optical depth or scattering strength;
#'   choose which media to tag accordingly. Crossings follow the trilinear
#'   field, including between scattering events, and transform with the medium.
#' @return A reusable `ray_medium` description.
#' @export
#' @examplesIf interactive() || identical(Sys.getenv("IN_PKGDOWN"), "true")
#' fog = homogeneous_medium(sigma_s = 5, g = 0.65)
#' scene = set_medium(cube(width=1.2), fog) |>
#' add_object(sphere(y=1,x=1,radius=0.3,material=light(intensity=20))) |>
#' add_object(generate_studio(material=diffuse(color="dodgerblue")	))
#' render_scene(scene, integrator_type = "nee", sample_method="sobol")
#'
#' # Foggy cornell box
#' fog = homogeneous_medium(sigma_s = 0.1, sigma_a = 0.1, g = 0, density_scale = 0.01, temperature = 0)
#'  scene = generate_cornell(
#'  lightwidth = 10,
#'  lightdepth = 10,
#'  lightintensity = 3000
#') |>
#'  add_object(set_medium(
#'    cube(x = 555 / 2, y = 555 / 2, z = 555 / 2, width = 554),
#'    fog
#'  ))
#'render_scene(
#'  scene,
#'  integrator_type = "nee",
#'  fov = 40,
#'  samples = 256
#')
homogeneous_medium = function(
  sigma_a = 0,
  sigma_s = 1,
  density_scale = 1,
  g = 0,
  emission = 0,
  temperature = NULL,
  emission_scale = 1,
  temperature_scale = 1,
  temperature_offset = 0,
  medium_transform = diag(4),
  haze = TRUE,
  haze_density_threshold = NULL
) {
  new_medium(
    "homogeneous",
    sigma_a,
    sigma_s,
    density_scale,
    g,
    emission,
    temperature,
    emission_scale,
    temperature_scale,
    temperature_offset,
    medium_transform,
    haze,
    haze_density_threshold
  )
}

#' Dense Grid Participating Medium
#'
#' Density samples are cell centered and trilinearly interpolated. Array indices
#' correspond to x, y, z, with x varying fastest. Outside `bounds` the medium is
#' vacuum. Inside the bounds, interpolation clamps to the outermost samples.
#'
#' @inheritParams homogeneous_medium
#' @param density A nonnegative numeric array with dimensions `c(nx, ny, nz)`.
#' @param bounds Default `rbind(c(-0.5, -0.5, -0.5), c(0.5, 0.5, 0.5))`.
#'   Two rows giving minimum and maximum medium-space coordinates.
#' @param emission Default `0`. Scalar/RGB radiance or an array with dimensions
#'   `c(nx, ny, nz, 3)`. The volume source is `sigma_a * Le`.
#' @param emission_scale Default `1`. Nonnegative scalar multiplier, or a
#'   nonnegative array with the same dimensions as `density`, interpolated
#'   independently of the emission or temperature field.
#' @param temperature Default `NULL`. Scalar kelvin temperature or an array with
#'   the same dimensions as `density`. Mutually exclusive with nonzero emission.
#' @return A reusable `ray_medium` description.
#' @export
#' @examples
#' if (requireNamespace("ambient", quietly = TRUE)) {
#'   noise_field = ambient::noise_perlin(
#'     dim = c(24, 24, 24), frequency = 0.02, octaves = 8, gain = 0.1
#'   )
#'   noise_field[noise_field < 0] = 0
#'   smoke = grid_medium(noise_field, g = 0.2, sigma_a = 10)
#'   scene = set_medium(cube(), smoke) |>
#'     add_object(sphere(x = 3, material = light(intensity = 10)))
#'   render_scene(
#'     scene, integrator_type = "nee", width = 256, height = 256,
#'     samples = 32, parallel = FALSE, plot_scene = FALSE
#'   )
#' }
grid_medium = function(
  density,
  sigma_a = 0,
  sigma_s = 1,
  density_scale = 1,
  g = 0,
  bounds = rbind(c(-0.5, -0.5, -0.5), c(0.5, 0.5, 0.5)),
  emission = 0,
  temperature = NULL,
  emission_scale = 1,
  temperature_scale = 1,
  temperature_offset = 0,
  medium_transform = diag(4),
  haze = TRUE,
  haze_density_threshold = NULL
) {
  validate_medium_array(density, "density", 3L)
  emission_scale_grid = NULL
  if (!is.null(dim(emission_scale))) {
    validate_medium_array(emission_scale, "emission_scale", 3L)
    if (!identical(dim(emission_scale), dim(density))) {
      stop("Emission scale array dimensions must match density.", call. = FALSE)
    }
    emission_scale_grid = emission_scale
    emission_scale = 1
  }
  if (
    !is.matrix(bounds) ||
      !identical(dim(bounds), c(2L, 3L)) ||
      !is.numeric(bounds) ||
      any(!is.finite(bounds)) ||
      any(bounds[2, ] <= bounds[1, ])
  ) {
    stop(
      "`bounds` must be a finite 2 by 3 matrix with minimum < maximum.",
      call. = FALSE
    )
  }
  if (
    !is.null(dim(emission)) && !identical(dim(emission), c(dim(density), 3L))
  ) {
    stop("Emission array dimensions must be c(dim(density), 3).", call. = FALSE)
  }
  if (
    !is.null(temperature) &&
      length(temperature) != 1L &&
      !identical(dim(temperature), dim(density))
  ) {
    stop(
      "Temperature must be a scalar or have the same dimensions as density.",
      call. = FALSE
    )
  }
  out = new_medium(
    "grid",
    sigma_a,
    sigma_s,
    density_scale,
    g,
    emission,
    temperature,
    emission_scale,
    temperature_scale,
    temperature_offset,
    medium_transform,
    haze,
    haze_density_threshold
  )
  out$density = density
  if (!is.null(emission_scale_grid)) {
    out$emission_scale_grid = emission_scale_grid
  }
  out$bounds = bounds
  out
}

#' OpenVDB and NanoVDB Participating Medium
#'
#' Render sparse density and temperature fields from OpenVDB or NanoVDB files.
#' Native grid coordinates and affine transforms are retained; use
#' `medium_transform` to place them inside the boundary. This is useful for smoke,
#' clouds and fire exported from simulation tools, without creating dense R arrays.
#'
#' @details Rendering this medium requires the optional package `openvdbr`
#'   (version 13.1.0-5 or later). You can install it after installing rayrender.
#'   It reads float grids from `.vdb` files and from raw, uncompressed,
#'   ZIP-compressed or BLOSC-compressed `.nvdb` files.
#'   OpenVDB grids are converted once to sparse NanoVDB storage during scene
#'   construction; rendering samples that storage directly. Grids must be fog
#'   volumes or scalar fields with finite, nonnegative values. Density must have
#'   zero background. Convert signed distance fields with `openvdbr::vdb_fog()`
#'   before writing them. `nanovdb_medium()` is an alias of `vdb_medium()`.
#'
#' @inheritParams homogeneous_medium
#' @param filename Path to a `.vdb` or `.nvdb` file.
#' @param density_grid Default `"density"`. Name of the float density grid.
#' @param temperature_grid Default `NULL`. Optional float temperature grid name.
#' @return A reusable `ray_medium` description. Files are loaded during scene construction.
#' @md
#' @export
#' @examplesIf (interactive() || identical(Sys.getenv("IN_PKGDOWN"), "true")) && requireNamespace("openvdbr", quietly = TRUE) && utils::packageVersion("openvdbr") >= "13.1.0-5"
#' # A little moon made of fog: carve a crescent in a sparse volume.
#' outer = openvdbr::vdb_sphere(1, voxel_size = 0.05)
#' cutout = openvdbr::vdb_sphere(0.9, c(0.45, 0.2, 0), voxel_size = 0.05)
#' crescent = openvdbr::vdb_fog(openvdbr::vdb_csg(outer, cutout, "difference"))
#' file = tempfile(fileext = ".vdb")
#' openvdbr::vdb_write(crescent, file)
#' fog = vdb_medium(file, density_grid = "surface", sigma_s = 3, g = 0.3)
#' scene = set_medium(sphere(radius = 1.2), fog) |>
#'   add_infinite_light(disk_light(
#'     direction = c(-1, 1, -1), angular_diameter = 15, intensity = 8,
#'     color = "lightgoldenrod"
#'   )) |>
#'   add_infinite_light(disk_light(
#'     direction = c(1, 0.5, 1), angular_diameter = 30, intensity = 2,
#'     color = "lightblue", name = "fill"
#'   ))
#' render_scene(scene, lookfrom = c(0, 0.2, 4), lookat = c(0, 0, 0),
#'              fov = 35, samples = 16, backgroundlow = "midnightblue",
#'              backgroundhigh = "midnightblue")
#' unlink(file)
vdb_medium = function(
  filename,
  sigma_a = 0,
  sigma_s = 1,
  density_scale = 1,
  g = 0,
  density_grid = "density",
  temperature_grid = NULL,
  emission = 0,
  emission_scale = 1,
  temperature_scale = 1,
  temperature_offset = 0,
  medium_transform = diag(4),
  haze = TRUE,
  haze_density_threshold = NULL
) {
  if (
    !is.character(filename) ||
      length(filename) != 1L ||
      is.na(filename) ||
      !file.exists(path.expand(filename))
  ) {
    stop(
      "`filename` must name an existing OpenVDB or NanoVDB file.",
      call. = FALSE
    )
  }
  for (name in list(density_grid, temperature_grid)) {
    if (
      !is.null(name) &&
        (!is.character(name) ||
          length(name) != 1L ||
          is.na(name) ||
          !nzchar(name))
    ) {
      stop("Grid names must be nonempty strings.", call. = FALSE)
    }
  }
  if (is.null(density_grid)) {
    stop("`density_grid` cannot be NULL.", call. = FALSE)
  }
  out = new_medium(
    "nanovdb",
    sigma_a,
    sigma_s,
    density_scale,
    g,
    emission,
    if (is.null(temperature_grid)) NULL else 0,
    emission_scale,
    temperature_scale,
    temperature_offset,
    medium_transform,
    haze,
    haze_density_threshold
  )
  out$filename = normalizePath(path.expand(filename), mustWork = TRUE)
  out$density_grid = density_grid
  out["temperature_grid"] = list(temperature_grid)
  out
}

#' @rdname vdb_medium
#' @export
nanovdb_medium = vdb_medium

#' @return Whether the installed reader supports the volume runtime API.
#' @keywords internal
#' @noRd
openvdbr_available = function() {
  requireNamespace("openvdbr", quietly = TRUE) &&
    utils::packageVersion("openvdbr") >= "13.1.0-5"
}

#' Attach a Medium to Closed Objects
#'
#' Media nest: the innermost medium replaces the surrounding one. Cameras inside
#' media are detected automatically. A medium with zero absorption and scattering
#' creates a vacuum cavity. Intersecting, non-nested volume boundaries are unsupported.
#'
#' @param scene A `ray_scene` containing closed spheres, cubes, ellipsoids, CSG solids, or
#'   watertight consistently oriented triangle meshes.
#' @param medium A description from [homogeneous_medium()], [grid_medium()], or
#'   [vdb_medium()]. Use `NULL` to remove an attachment.
#' @param keep_surface Default `FALSE`. Keep the object's surface material when
#'   `TRUE`, for example to place a medium inside glass. Dielectric attenuation
#'   adds absorption to the medium; it does not add emission.
#' @return The scene with medium attachments stored independently of materials.
#' @export
#' @examplesIf interactive() || identical(Sys.getenv("IN_PKGDOWN"), "true")
#' # An invisible boundary containing a scattering medium.
#' fog = homogeneous_medium(sigma_s = 2, g = 0.4)
#' scene = generate_ground(depth = -1, material = diffuse("grey30")) |>
#'   add_object(set_medium(sphere(x = -1.2), fog, keep_surface = FALSE)) |>
#'   add_object(sphere(x = 1.2, material = diffuse("coral"))) |>
#'   add_object(sphere(y = 4, z = -2, radius = 1, material = light(intensity = 30)))
#' render_scene(scene, lookfrom = c(0, 2, -8), lookat = c(0, 0, 0),
#'              fov = 40, aperture = 0, samples = 64, ambient_light = FALSE)
#'
#' # Keep a glass surface around an absorbing water medium.
#' water = homogeneous_medium(sigma_a = c(0.3, 0.05, 0.02), sigma_s = 0.01)
#' glass = sphere(material = dielectric())
#' scene = set_medium(glass, water, keep_surface = TRUE) |>
#'   add_object(generate_ground(depth = -1,
#'     material = diffuse("white", checkercolor = "grey30"))) |>
#'   add_object(sphere(y = 4, z = -2, radius = 1, material = light(intensity = 30)))
#' render_scene(scene, lookfrom = c(0, 1, -6), lookat = c(0, 0, 0),
#'              fov = 35, aperture = 0, samples = 64, ambient_light = FALSE)
set_medium = function(scene, medium, keep_surface = FALSE) {
  if (!inherits(scene, "ray_scene")) {
    stop("`scene` must be a ray_scene.", call. = FALSE)
  }
  if (!is.null(medium) && !inherits(medium, "ray_medium")) {
    stop("`medium` must be created by a medium constructor.", call. = FALSE)
  }
  if (
    !is.logical(keep_surface) ||
      length(keep_surface) != 1L ||
      is.na(keep_surface)
  ) {
    stop("`keep_surface` must be TRUE or FALSE.", call. = FALSE)
  }
  if (
    !is.null(medium) &&
      any(
        !scene$shape %in%
          c(
            "sphere",
            "box",
            "ellipsoid",
            "csg_object",
            "obj",
            "ply",
            "mesh3d",
            "raymesh"
          )
      )
  ) {
    stop(
      "Medium boundaries require spheres, cubes, ellipsoids, closed CSG solids, or closed triangle meshes. Attach media before creating instances.",
      call. = FALSE
    )
  }
  for (i in seq_len(nrow(scene))) {
    if (!is.null(medium) && !is.null(scene$material[[i]]$subsurface)) {
      stop(
        "An explicit medium conflicts with the subsurface material. Replace the material first.",
        call. = FALSE
      )
    }
    scene$shape_info[[i]]$medium_owner = NULL
    scene$shape_info[[i]]$medium = medium
    scene$shape_info[[i]]$medium_keep_surface = if (is.null(medium)) {
      NULL
    } else {
      keep_surface
    }
  }
  scene
}

#' @keywords internal
medium_rgb = function(x, name) {
  if (is.character(x) && name == "emission") {
    x = convert_color(x)
  }
  if (!is.numeric(x) || !length(x) || any(!is.finite(x)) || any(x < 0)) {
    stop(
      sprintf("`%s` must contain finite nonnegative numbers.", name),
      call. = FALSE
    )
  }
  if (is.null(dim(x))) {
    if (!length(x) %in% c(1L, 3L)) {
      stop(sprintf("`%s` must be scalar or RGB.", name), call. = FALSE)
    }
    return(rep(x, length.out = 3L))
  }
  if (name != "emission" || length(dim(x)) != 4L || dim(x)[4] != 3L) {
    stop(sprintf("Invalid array dimensions for `%s`.", name), call. = FALSE)
  }
  x
}

#' @keywords internal
validate_medium_array = function(x, name, dimensions) {
  if (
    !is.numeric(x) ||
      length(dim(x)) != dimensions ||
      any(dim(x) < 1L) ||
      any(!is.finite(x)) ||
      any(x < 0)
  ) {
    stop(
      sprintf(
        "`%s` must be a finite nonnegative %sD numeric array.",
        name,
        dimensions
      ),
      call. = FALSE
    )
  }
}

#' @keywords internal
validate_medium_haze = function(haze, haze_density_threshold = NULL) {
  if (!is.logical(haze) || length(haze) != 1L || is.na(haze)) {
    stop("`haze` must be TRUE or FALSE.", call. = FALSE)
  }
  if (
    !is.null(haze_density_threshold) &&
      (!is.numeric(haze_density_threshold) ||
        length(haze_density_threshold) != 1L ||
        !is.finite(haze_density_threshold) ||
        haze_density_threshold <= 0)
  ) {
    stop(
      "`haze_density_threshold` must be NULL or a positive finite number.",
      call. = FALSE
    )
  }
}

#' @keywords internal
new_medium = function(
  type,
  sigma_a,
  sigma_s,
  density_scale,
  g,
  emission,
  temperature,
  emission_scale,
  temperature_scale,
  temperature_offset,
  medium_transform,
  haze = TRUE,
  haze_density_threshold = NULL
) {
  validate_medium_haze(haze, haze_density_threshold)
  sigma_a = medium_rgb(sigma_a, "sigma_a")
  sigma_s = medium_rgb(sigma_s, "sigma_s")
  emission = medium_rgb(emission, "emission")
  if (type != "grid" && !is.null(dim(emission))) {
    stop("Only grid_medium() accepts an emission array.", call. = FALSE)
  }
  controls = list(
    density_scale = density_scale,
    emission_scale = emission_scale,
    temperature_scale = temperature_scale,
    temperature_offset = temperature_offset,
    g = g
  )
  for (name in names(controls)) {
    x = controls[[name]]
    if (
      !is.numeric(x) ||
        length(x) != 1L ||
        !is.finite(x) ||
        (name %in%
          c("density_scale", "emission_scale", "temperature_scale") &&
          x < 0)
    ) {
      stop(sprintf("Invalid `%s`.", name), call. = FALSE)
    }
  }
  if (abs(g) >= 1) {
    stop("`g` must be strictly between -1 and 1.", call. = FALSE)
  }
  if (!is.null(temperature)) {
    if (
      !is.numeric(temperature) ||
        !length(temperature) ||
        any(!is.finite(temperature)) ||
        any(temperature < 0)
    ) {
      stop(
        "`temperature` must contain finite nonnegative kelvin values.",
        call. = FALSE
      )
    }
    if (any(emission != 0)) {
      stop("Specify emission or temperature, not both.", call. = FALSE)
    }
    if (type == "homogeneous" && length(temperature) != 1L) {
      stop("A homogeneous temperature must be scalar.", call. = FALSE)
    }
  }
  if (
    !is.matrix(medium_transform) ||
      !identical(dim(medium_transform), c(4L, 4L)) ||
      !is.numeric(medium_transform) ||
      any(!is.finite(medium_transform)) ||
      any(medium_transform[4, ] != c(0, 0, 0, 1)) ||
      det(medium_transform) == 0
  ) {
    stop(
      "`medium_transform` must be a finite invertible affine 4 by 4 matrix.",
      call. = FALSE
    )
  }
  structure(
    c(
      list(
        type = type,
        sigma_a = sigma_a,
        sigma_s = sigma_s,
        emission = emission,
        temperature = temperature,
        medium_transform = medium_transform,
        haze = haze,
        haze_density_threshold = haze_density_threshold
      ),
      controls
    ),
    class = "ray_medium"
  )
}

#' Convert Accumulated Volume Foreground to Straight RGB
#' @param rgb_mat Renderer output containing premultiplied RGB and scalar opacity.
#' @keywords internal
straight_volume_rgb = function(rgb_mat) {
  visible = rgb_mat$a > 0
  for (channel in c("r", "g", "b")) {
    rgb_mat[[channel]][visible] = rgb_mat[[channel]][visible] /
      rgb_mat$a[visible]
    rgb_mat[[channel]][!visible] = 0
  }
  rgb_mat$premultiplied = FALSE
  rgb_mat
}

#' Inspect Medium Attachments Before Scene Construction
#' @param scene A scene, including processed scenes stored inside instances.
#' @keywords internal
scene_medium_features = function(scene) {
  attached = FALSE
  emissive = FALSE
  openpbr = any(vapply(
    scene$material,
    function(x) identical(x$type, 11L),
    logical(1)
  ))
  for (info in scene$shape_info) {
    medium = info[["medium"]]
    if (!is.null(medium)) {
      attached = TRUE
      emissive = emissive ||
        (medium$density_scale > 0 &&
          medium$emission_scale > 0 &&
          any(medium$sigma_a > 0) &&
          (!is.null(medium$temperature) || any(medium$emission > 0)))
    }
    original = info$shape_properties$original_scene
    if (!is.null(original)) {
      child = scene_medium_features(original[[1]])
      attached = attached || child$attached
      emissive = emissive || child$emissive
      openpbr = openpbr || child$openpbr
    }
  }
  list(attached = attached, emissive = emissive, openpbr = openpbr)
}
