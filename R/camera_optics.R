#' @param lens A catalog ID or an explicit prescription or profile path.
#' @return A renderable path. Cache only immutable bundled prescriptions.
#' @keywords internal
#' @noRd
render_lens_file = local({
  fitted = new.env(parent = emptyenv())
  function(lens) {
    path = resolve_lens_file(lens)
    if (
      identical(path, lens) ||
        tolower(tools::file_ext(path)) %in% c("rrlens", "pupil")
    ) {
      return(path)
    }
    if (is.null(fitted[[lens]]) || !file.exists(fitted[[lens]])) {
      fitted[[lens]] = camera_lens(lens)
    }
    fitted[[lens]]
  }
})

#' @param path Resolved lens path.
#' @return Optical metadata including the full stop and entrance pupil.
#' @keywords internal
#' @noRd
camera_optics_profile = function(path) {
  ext = tolower(tools::file_ext(path))
  if (ext == "rrlens") {
    return(read_lens_profile(path))
  }
  if (ext == "pupil") {
    return(read_pupil_file(path))
  }
  p = read_lens_prescription(path)
  stops = p[p[, 1] == 0, 4]
  list(
    version = 1L,
    prescription = p,
    optics = c(
      paraxial_lens(p),
      aperture = if (length(stops)) max(stops) else max(p[, 4])
    )
  )
}

#' @param camera A ray camera.
#' @param values Named settings from the caller.
#' @param supplied Names passed explicitly.
#' @return A copy with only the supplied motion channels replaced.
#' @keywords internal
#' @noRd
override_camera_motion = function(camera, values, supplied) {
  values = values[intersect(names(values), supplied)]
  m = camera$motion
  if (!is.null(values$aperture) && !is.null(values$f_number)) {
    stop("Choose either aperture or f_number.", call. = FALSE)
  }
  if ("aperture" %in% names(values)) {
    camera$default_aperture = is.null(values$aperture)
    m$f_number = NULL
  }
  coords = list(
    lookfrom = c("x", "y", "z"),
    lookat = c("dx", "dy", "dz"),
    camera_up = c("upx", "upy", "upz"),
    ortho_dimensions = c("orthox", "orthoy")
  )
  for (key in intersect(names(coords), names(values))) {
    v = values[[key]]
    cols = coords[[key]]
    if (!is.numeric(v) || length(v) != length(cols) || any(!is.finite(v))) {
      stop("Invalid ", key, ".", call. = FALSE)
    }
    for (i in seq_along(cols)) {
      m[[cols[i]]] = v[i]
    }
  }
  for (key in intersect(
    c("aperture", "f_number", "focal_length", "iso", "focal_distance", "fov"),
    names(values)
  )) {
    v = values[[key]]
    if (is.null(v)) {
      if (key %in% c("f_number", "focal_length")) {
        m[[key]] = NULL
      }
      if (key == "focal_distance") {
        m$focal = sqrt((m$x - m$dx)^2 + (m$y - m$dy)^2 + (m$z - m$dz)^2)
      }
      next
    }
    if (
      !is.numeric(v) ||
        !length(v) %in% c(1L, nrow(m)) ||
        any(!is.finite(v)) ||
        (key %in% c("f_number", "focal_length", "iso") && any(v <= 0)) ||
        (key == "aperture" && any(v < 0))
    ) {
      stop(
        "Invalid ",
        key,
        ". Supply one valid value or one per camera frame.",
        call. = FALSE
      )
    }
    if (key == "iso") {
      camera$iso = v[1]
      if (length(v) == 1) {
        m$iso = NULL
        next
      }
    }
    m[[if (key == "focal_distance") "focal" else key]] = v
  }
  camera$motion = m
  camera
}

#' @param camera A camera sampled at the requested frame times.
#' @return A camera with one profile per unique focal length and stop diameters in mm.
#' @keywords internal
#' @noRd
resolve_camera_optics = function(camera) {
  if (!is.null(camera$frame_lenses)) {
    return(camera)
  }
  m = camera$motion
  lens = camera$camera_description_file
  if (is.na(lens)) {
    if (!is.null(m$f_number) || !is.null(m$focal_length)) {
      stop(
        "f_number and focal_length require a camera_description_file.",
        call. = FALSE
      )
    }
    return(camera)
  }
  if (
    !is.numeric(camera$camera_scale) ||
      length(camera$camera_scale) != 1L ||
      !is.finite(camera$camera_scale) ||
      camera$camera_scale <= 0
  ) {
    stop("camera_scale must be positive.", call. = FALSE)
  }
  path = render_lens_file(lens)
  if (!file.exists(path)) {
    return(camera)
  }
  if (isTRUE(camera$variable_exposure)) {
    # The rendered shutter midpoints each get an optical solve. Keep the
    # original design here so there is no unused extra fit at frame time.
    camera$camera_description_file = path
    return(camera)
  }
  if (!is.null(m$focal_length)) {
    lengths = unique(m$focal_length)
    paths = vapply(
      lengths,
      function(mm) camera_lens(path, focal_length = mm),
      character(1)
    )
    m$lens_index = match(m$focal_length, lengths)
    if (length(paths) > 1) camera$frame_lenses = paths
  } else {
    paths = path
    m$lens_index = 1L
  }
  camera$camera_description_file = paths[1]
  if (isTRUE(camera$default_aperture) || !is.null(m$f_number)) {
    for (i in seq_along(paths)) {
      rows = which(m$lens_index == i)
      profile = camera_optics_profile(paths[i])
      n = if (is.null(m$f_number)) profile$f_number else m$f_number[rows]
      m$aperture[rows] = if (is.null(n)) {
        diameter = profile$optics[["aperture"]]
        if (is.na(diameter)) max(profile$prescription[, 4]) else diameter
      } else {
        lens_stop_diameter(profile, n)
      }
    }
  }
  camera$motion = m
  if (!is.null(camera$authored_motion)) {
    # A zero-width exposure is already sampled at its exact optical state.
    # Retain the authored poses for interactive timeline playback.
    if (
      !is.null(camera$authored_motion$f_number) &&
        is.null(camera$authored_motion$focal_length)
    ) {
      camera$authored_motion$aperture = lens_stop_diameter(
        camera_optics_profile(path),
        camera$authored_motion$f_number
      )
    } else if (isTRUE(camera$default_aperture)) {
      camera$authored_motion$aperture = m$aperture[1]
    }
  }
  camera
}

#' @param camera A physical camera with an authored track and a finite shutter.
#' @param frame Output row.
#' @param scene Processed scene.
#' @param camera_info Native camera settings.
#' @param scene_info Native scene settings.
#' @param render_info Native integrator settings.
#' @return Linear frame including integrated ghost radiance.
#' @keywords internal
#' @noRd
render_optical_exposure = function(
  camera,
  frame,
  scene,
  camera_info,
  scene_info,
  render_info
) {
  # Recompute the actual lens configuration at shutter midpoints. A batch
  # shares scene acceleration structures across the exposure. Each sample
  # sees a matching pose, scene time, pupil, focal length and ghost pass.
  ns = camera_info$ns
  steps = min(ns, 8L)
  offset = camera$shutter_offsets
  counts = as.integer(diff(round(seq(0, ns, length.out = steps + 1L))))
  weights = counts / ns
  times = camera$motion$time[frame] +
    offset[1] +
    (cumsum(weights) - weights / 2) * diff(offset)
  camera$frame_lenses = NULL
  camera = camera_at_scene_times(camera, times, 1, c(0, 0))
  camera = resolve_camera_optics(camera)
  camera_info$ns = ceiling(ns / steps)
  camera_info$stratified_dim = rep(
    min(8, max(1, floor(sqrt(camera_info$ns)))),
    2
  )
  camera_info$scene_time = camera$scene_time
  camera_info$shutteropen = camera$shutteropen
  camera_info$shutterclose = camera$shutterclose
  camera_info$shutter_offsets = c(0, 0)
  camera_info$frame_lenses = if (!is.null(camera$frame_lenses)) {
    lapply(camera$frame_lenses, read_lens_prescription)
  }
  camera_info$real_camera_info = read_lens_prescription(
    camera$camera_description_file
  )
  camera_info$preview = FALSE
  render_info$plot_scene = FALSE
  render_info$return_frames = TRUE
  render_info$exposure_samples = counts
  if (is.null(render_info$frame_seed)) {
    render_info$frame_seed = sample.int(.Machine$integer.max, 1)
  }
  # Release each subframe after accumulation, even for file output.
  accumulated = NULL
  radiance = NULL
  index = 0L
  accumulate = function(image, ...) {
    index <<- index + 1L
    if (index == 1L) {
      accumulated <<- image
    }
    for (key in intersect(names(image), c("r", "g", "b", "a"))) {
      weighted = weights[index] * image[[key]]
      accumulated[[key]] <<- if (index == 1L) {
        weighted
      } else {
        accumulated[[key]] + weighted
      }
    }
    ghost = attr(image, "lens_ghost_radiance")
    if (!is.null(ghost)) {
      weighted = weights[index] * ghost
      radiance <<- if (is.null(radiance)) weighted else radiance + weighted
    }
    if (index < steps) {
      return(list())
    }
    result = accumulated
    attr(result, "lens_ghost_radiance") = radiance
    result
  }
  frames = render_animation_rcpp(
    scene = scene,
    camera_info = camera_info,
    scene_info = scene_info,
    render_info = render_info,
    camera_movement = camera$motion,
    start_frame = 0L,
    end_frame = steps,
    filenames = rep("", steps),
    post_process_frame = accumulate,
    tonemap = "raw",
    bloom = FALSE,
    write_image = FALSE,
    transparent_background = render_info$transparent_background
  )
  frames[[steps]]
}
