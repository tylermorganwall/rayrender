#' Build a camera lens profile
#'
#' Choose a glass prescription or an analytic pupil from [camera_lenses_available()].
#' Customize it with [lens_pupil()], a front attachment, or [lens_ghosts()].
#' Pass the returned path as `camera_description_file` to [camera()],
#' [render_scene()] or [render_animation()].
#' @md
#' @param lens A catalog ID, four-column glass prescription file, `.pupil`
#'   text file or saved `.rrlens` profile.
#' @param focal_length Default `NULL`. Effective focal length in millimetres at
#'   unit camera scale. Omit to keep the original focal length. For `"zoom"`,
#'   choose 31 to 87 mm to move the lens groups. For a prime, this scales the
#'   prescription and its full-open aperture together.
#' @param film_size Default `NULL`. Calibration film diagonal in millimetres.
#'   Uses the catalog diagonal, the previous calibration for a saved profile,
#'   or 22 mm for a custom glass prescription. Use the largest diagonal you
#'   expect to render. Set the actual film size separately at render time.
#'   A saved glass profile reuses its calibration when focal length, film size
#'   and calibration focus are omitted. Supplying any of these refits it.
#' @param focal_distance Default `10`. Calibration focus distance in metres.
#'   Render-time focus, aperture and camera scale are adjustable.
#' @param pupil Default `NULL`. Use [lens_pupil()] to set the aperture shape
#'   on a glass or analytic lens. Both support f-number, iris rotation,
#'   blade curvature, transmission masks, apodization, central obstruction,
#'   vignetting, tilt, shift and squeeze. Glass uses a moved sensor and a
#'   cylindrical converter. Only analytic lenses let you set swirl, field
#'   curvature and spherical aberration independently.
#'   Omitted settings keep their preset or saved values.
#' @param adapter Default `NULL`. One attachment or a list in mounting order,
#'   starting at the objective and moving toward the scene. Distances are
#'   measured from the preceding element. Use [lens_adapter_split()]
#'   for two focus planes or [lens_adapter_anamorphic()] for a variable squeeze.
#'   See [lens_adapters] for ideal diopters, converters and prisms. Use
#'   [lens_adapter_glass()] or [lens_adapter_glass_prism()] to add two
#'   reflecting surfaces. Omit `adapter` to keep a saved attachment or pass
#'   `NULL` explicitly to remove it.
#' @param ghosts Default `FALSE`. Use `TRUE` for internal reflections in glass
#'   or [lens_ghosts()] to control sampling, strength, coating and method.
#'   Omit to keep saved settings. Explicit `FALSE` removes the reflected pass
#'   and its fit while keeping the attachment.
#' @param filename Default `tempfile(fileext = ".rrlens")`. Output path ending
#'   in `.rrlens`. Supply a permanent path to reuse a profile across sessions.
#' @return The absolute path to the self-contained lens profile. Its `readRDS()`
#'   result contains an `optics` vector with focal length, back focus, full-open
#'   f-number and full-open stop diameter (`aperture`). Lengths are in mm.
#'   A lens with no adjustable stop has `NA` for its stop diameter.
#' @export
#' @details Glass profiles store the prescription and piecewise quadratic ray
#'   transfers. Rays outside the validated fit or near clipping boundaries use
#'   geometric tracing. Editing an attachment or ghost settings reuses the
#'   primary fit. Supplying a focal length recalibrates it and any polynomial
#'   ghost transfers. Analytic pupil models sample their opening directly and
#'   support ideal attachments for direct imaging only.
#'
#'   The zoom follows the three published group positions of example 2
#'   in [US5461512A](https://patents.google.com/patent/US5461512A/en).
#'   Intermediate air gaps follow a piecewise linear path between those
#'   positions, solved for the requested paraxial focal length. Indices use
#'   the published precision. The full-open iris stays at 13.8 mm.
#'   For a scaled prime, scale the render-time aperture diameter by the same
#'   factor to keep its f-number. Render-time `camera_scale` also scales the film.
#' @examplesIf interactive()
#' profile = camera_lens("petzval")
#' render_scene(sphere(), camera_description_file = profile, aperture = 19.7,
#'              film_size = 55, focal_distance = 3, lookfrom = c(0, 0, 3))
#' zoom = camera_lens("zoom", focal_length = 70)
#' portrait = camera_lens(profile,
#'   adapter = lens_adapter_anamorphic("vertical"),
#'   ghosts = lens_ghosts(samples = 8192L, coating_nm = 95)
#' )
#' direct = camera_lens(portrait, ghosts = FALSE)
#' split = camera_lens("round-85",
#'   pupil = lens_pupil(shape = "heart", swirl = 8),
#'   adapter = lens_adapter_split(power = 0.5)
#' )
camera_lens = function(
  lens,
  focal_length = NULL,
  film_size = NULL,
  focal_distance = 10,
  pupil = NULL,
  adapter = NULL,
  ghosts = FALSE,
  filename = tempfile(fileext = ".rrlens")
) {
  if (!is.character(lens) || length(lens) != 1L || is.na(lens)) {
    stop("Supply a lens name or prescription path.", call. = FALSE)
  }
  source = resolve_lens_source(lens)
  path = source$path
  ext = tolower(tools::file_ext(path))
  profile = if (ext == "rrlens") {
    read_lens_profile(path)
  } else if (ext == "pupil") {
    read_pupil_file(path)
  } else {
    prescription = as.matrix(utils::read.table(path, comment.char = "#"))
    glass = list(version = 1L, prescription = prescription)
    if (identical(unname(lens), "zoom")) {
      glass$zoom_reference = prescription
    }
    glass
  }
  recalibrate = !is.null(film_size) || !missing(focal_distance)
  if (is.null(film_size)) {
    # The first row stores the calibrated film radius in metres.
    film_size = if (!is.null(profile$coefficients)) {
      2000 * profile$coefficients[1, 2]
    } else {
      source$film_size
    }
  }
  stopifnot(
    is.numeric(film_size),
    length(film_size) == 1L,
    is.finite(film_size),
    film_size > 0,
    is.numeric(focal_distance),
    length(focal_distance) == 1L,
    is.finite(focal_distance),
    focal_distance > 0
  )
  if (!is.null(pupil)) {
    if (!inherits(pupil, "rayrender_lens_pupil")) {
      stop("Supply lens_pupil() or NULL for pupil.", call. = FALSE)
    }
    profile = apply_lens_pupil(profile, pupil)
  }
  if (!missing(adapter)) {
    if (!is.null(pupil$squeeze_axis) || "squeeze" %in% names(pupil$settings)) {
      if (profile$version != 3L) {
        stop(
          "Specify glass squeeze with lens_adapter_anamorphic() when supplying adapter.",
          call. = FALSE
        )
      }
    }
    profile$stack = NULL
    if (
      is.list(adapter) &&
        !inherits(adapter, "rayrender_lens_adapter") &&
        length(adapter) > 0 &&
        all(vapply(adapter, inherits, logical(1), "rayrender_lens_adapter"))
    ) {
      if (length(adapter) == 1) {
        adapter = adapter[[1]]
      } else {
        profile$stack = unname(adapter)
        adapter = NULL
      }
    }
    if (!is.null(adapter) && !inherits(adapter, "rayrender_lens_adapter")) {
      stop(
        "Use a front attachment such as lens_adapter_split() or lens_adapter_anamorphic(), or NULL for adapter.",
        call. = FALSE
      )
    }
    profile$front_glass = adapter$front_glass
    profile$front_optic = adapter$front_optic
    profile$split_diopter = adapter$split_diopter
    profile$adapter_axis = adapter$adapter_axis
    profile$adapter_squeeze = adapter$adapter_squeeze
  }
  if (missing(ghosts)) {
    ghosts = !is.null(profile$ghosts)
  }
  if (isTRUE(ghosts)) {
    ghosts = lens_ghosts()
  } else if (!isFALSE(ghosts) && !inherits(ghosts, "rayrender_lens_ghosts")) {
    stop("Use TRUE, FALSE, or lens_ghosts() for ghosts.", call. = FALSE)
  }
  if (profile$version == 3L) {
    if (
      !is.null(profile$adapter_axis) ||
        !is.null(profile$front_glass) ||
        stack_surfaces(profile$stack) > 0 ||
        !isFALSE(ghosts)
    ) {
      stop(
        "Surface-traced attachments and ghosts require a glass prescription.",
        call. = FALSE
      )
    }
    if (!is.null(focal_length)) {
      profile = set_pupil_focal_length(profile, focal_length)
    }
    return(save_lens_profile(profile, filename))
  }
  profile$version = if (is.null(profile$split_diopter)) 1L else 2L
  if (is.null(profile$coefficients) || !is.null(focal_length) || recalibrate) {
    profile = fit_glass_profile(
      profile,
      film_size,
      focal_distance,
      focal_length
    )
  }
  if (!is.null(profile$front_glass)) {
    g = profile$front_glass
    first = profile$prescription[1, ]
    rim = min(g["diameter"], first[4]) / 2
    if (
      lens_surface_sag(g["back"], rim) >
        g["gap"] + lens_surface_sag(first[1], rim)
    ) {
      stop(
        "Increase distance to clear the front surface of the objective.",
        call. = FALSE
      )
    }
  }
  if (!is.null(profile$f_number)) {
    lens_stop_diameter(profile, profile$f_number)
  }
  profile$ghosts = if (!isFALSE(ghosts)) {
    axis = if (is.null(profile$adapter_axis)) 0L else profile$adapter_axis
    fit_profile_ghosts(profile, axis, ghosts, refit = !is.null(focal_length))
  }
  save_lens_profile(profile, filename)
}

#' @param stack Ordered optical attachments.
#' @return Number of added refracting surfaces.
#' @keywords internal
#' @noRd
stack_surfaces = function(stack) {
  sum(vapply(
    stack,
    function(a) {
      if (!is.null(a$adapter_axis)) {
        4L
      } else if (!is.null(a$front_glass)) {
        2L
      } else {
        0L
      }
    },
    integer(1)
  ))
}

#' @param profile A lens profile with nominal optics.
#' @param f_number Requested working f-number at infinity.
#' @return Stop diameters in millimetres at unit camera scale.
#' @keywords internal
#' @noRd
lens_stop_diameter = function(profile, f_number) {
  o = profile$optics
  if (
    !is.numeric(f_number) ||
      !length(f_number) ||
      any(!is.finite(f_number)) ||
      any(f_number <= 0) ||
      any(f_number < o[["f_number"]] * (1 - 1e-6))
  ) {
    stop(
      "f_number must be finite and at least the full-open f-number of ",
      signif(o[["f_number"]], 6),
      ".",
      call. = FALSE
    )
  }
  if (profile$version == 3L) {
    return(o[["focal_length"]] / f_number)
  }
  magnification = paraxial_lens(profile$prescription, stop_height = TRUE)
  if (magnification == 0) {
    stop("An adjustable iris is required for f_number.", call. = FALSE)
  }
  ifelse(
    f_number <= o[["f_number"]] * (1 + 1e-6),
    o[["aperture"]],
    magnification * o[["focal_length"]] / f_number
  )
}

#' @param profile A spherical glass profile with its current prescription.
#' @param film_size Calibration film diagonal in millimetres.
#' @param focal_distance Calibration focus distance in metres.
#' @param focal_length Requested focal length in millimetres, or NULL.
#' @return The profile with its calibrated primary ray transfer.
#' @keywords internal
#' @noRd
fit_glass_profile = function(profile, film_size, focal_distance, focal_length) {
  prescription = profile$prescription
  storage.mode(prescription) = "double"
  if (
    nrow(prescription) < 1L ||
      ncol(prescription) != 4L ||
      any(!is.finite(prescription)) ||
      any(prescription[, 2] < 0) ||
      any(prescription[, 4] <= 0) ||
      any(prescription[prescription[, 1] != 0, 3] <= 0)
  ) {
    stop("Invalid spherical lens prescription.", call. = FALSE)
  }
  if (!is.null(focal_length)) {
    if (
      !is.numeric(focal_length) ||
        length(focal_length) != 1L ||
        !is.finite(focal_length) ||
        focal_length <= 0
    ) {
      stop(
        "focal_length must be a positive, finite length in mm.",
        call. = FALSE
      )
    }
    if (!is.null(profile$zoom_reference)) {
      prescription = set_zoom_focal_length(profile$zoom_reference, focal_length)
    } else {
      native = paraxial_lens(prescription)[["focal_length"]]
      if (!is.finite(native) || native <= 0) {
        stop("A positive-power lens is required.", call. = FALSE)
      }
      prescription[, c(1, 2, 4)] = prescription[, c(1, 2, 4)] *
        (focal_length / native)
    }
  }
  profile$prescription = prescription
  profile$coefficients = fit_polynomial_lens_rcpp(
    prescription,
    film_size,
    focal_distance
  )
  stops = prescription[prescription[, 1] == 0, 4]
  profile$optics = c(
    paraxial_lens(prescription),
    aperture = if (length(stops)) max(stops) else NA_real_
  )
  profile
}

#' @param profile Self-contained lens profile.
#' @param filename Destination .rrlens file.
#' @return The absolute path of the saved profile.
#' @keywords internal
#' @noRd
save_lens_profile = function(profile, filename) {
  if (
    !is.character(filename) ||
      length(filename) != 1L ||
      is.na(filename) ||
      tolower(tools::file_ext(filename)) != "rrlens"
  ) {
    stop("Use a filename ending in .rrlens.", call. = FALSE)
  }
  tmp = tempfile(tmpdir = dirname(filename))
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(profile, tmp)
  if (!file.rename(tmp, filename)) {
    stop("Could not save polynomial lens profile.", call. = FALSE)
  }
  normalizePath(filename)
}

#' @param lens A bundled lens name or a lens file path.
#' @return The resolved file path.
#' @keywords internal
#' @noRd
resolve_lens_file = function(lens) {
  resolve_lens_source(lens)$path
}

#' @param lens A bundled lens name or a lens file path.
#' @return The prescription path and default calibration diagonal in millimetres.
#' @keywords internal
#' @noRd
resolve_lens_source = function(lens) {
  if (tolower(tools::file_ext(lens)) %in% c("rrlens", "pupil")) {
    return(list(path = lens, film_size = 22))
  }
  catalog = camera_lenses_available()
  i = match(lens, catalog$lens)
  if (is.na(i)) {
    return(list(path = lens, film_size = 22))
  }
  path = system.file(
    "extdata",
    catalog$file[i],
    package = "rayrender",
    mustWork = TRUE
  )
  list(path = path, film_size = catalog$film_size[i])
}

#' @param prescription The bundled middle-position zoom prescription.
#' @param focal_length Target focal length in millimetres.
#' @return The prescription with adjusted group spacings and infinity back focus.
#' @keywords internal
#' @noRd
set_zoom_focal_length = function(prescription, focal_length) {
  if (focal_length < 31 || focal_length > 87) {
    stop("The zoom supports focal lengths from 31 to 87 mm.", call. = FALSE)
  }
  # US5461512A, example 2. Each column contains the two air gaps at one setting.
  gaps = cbind(c(14.109, 13.408), prescription[c(4, 10), 2], c(7.596, 1.402))
  segment = if (focal_length <= paraxial_lens(prescription)[["focal_length"]]) {
    1L
  } else {
    2L
  }
  at = function(t) {
    prescription[c(4, 10), 2] = (1 - t) *
      gaps[, segment] +
      t * gaps[, segment + 1L]
    prescription
  }
  fraction = stats::uniroot(
    function(t) paraxial_lens(at(t))[["focal_length"]] - focal_length,
    c(0, 1),
    tol = 1e-10
  )$root
  prescription = at(fraction)
  prescription[nrow(prescription), 2] = paraxial_lens(prescription)[[
    "back_focus"
  ]]
  prescription
}

#' @param prescription Four-column prescription in scene-to-film order.
#' @param stop_height Default `FALSE`. Return the largest absolute height at
#'   an adjustable stop for a unit-height incident ray.
#' @return Named focal length and back focus in mm and full-open f-number,
#'   or the height at the stop.
#' @keywords internal
#' @noRd
paraxial_lens = function(prescription, stop_height = FALSE) {
  # Propagate an on-axis collimated ray of unit height. Each clear diameter
  # limits the ray bundle accepted at the entrance, including internal stops.
  prescription = unname(prescription)
  height = 1
  slope = 0
  index = 1
  pupil = Inf
  magnification = 0
  for (i in seq_len(nrow(prescription))) {
    radius = prescription[i, 1]
    if (height != 0) {
      pupil = min(pupil, abs(prescription[i, 4] / height))
    }
    if (radius == 0) {
      magnification = max(magnification, abs(height))
    } else {
      next_index = prescription[i, 3]
      slope = slope - (next_index - index) * height / radius
      index = next_index
    }
    if (i < nrow(prescription)) {
      height = height + prescription[i, 2] * slope / index
    }
  }
  if (stop_height) {
    return(magnification)
  }
  c(
    focal_length = -index / slope,
    back_focus = -height * index / slope,
    f_number = -index / (slope * pupil)
  )
}

#' @param path A resolved lens file path.
#' @return A four-column matrix with optional polynomial coefficients.
#' @keywords internal
#' @noRd
read_lens_prescription = function(path) {
  if (tolower(tools::file_ext(path)) == "pupil") {
    profile = read_pupil_file(path)
  } else if (tolower(tools::file_ext(path)) == "rrlens") {
    profile = read_lens_profile(path)
  } else {
    return(as.matrix(utils::read.table(
      path,
      header = FALSE,
      comment.char = "#"
    )))
  }
  if (profile$version == 3L) {
    # A single pupil plane, with its focal length and full diameter in mm.
    lens = matrix(
      c(0, profile$optics[["focal_length"]], 0, profile$optics[["aperture"]]),
      nrow = 1L
    )
    pupil = profile$pupil
    if (identical(profile$squeeze_axis, "vertical")) {
      # The packed ray generator stores the ratio of X stretch to Y stretch.
      pupil[["squeeze"]] = 1 / pupil[["squeeze"]]
    }
    attr(lens, "pupil_optics") = pupil
    lens = attach_lens_controls(lens, profile)
    attr(lens, "front_optic") = profile$front_optic
    attr(lens, "split_diopter") = profile$split_diopter
    return(lens)
  }
  lens = profile$prescription
  attr(lens, "front_glass") = profile$front_glass
  attr(lens, "adapter_axis") = profile$adapter_axis
  attr(lens, "ghost_optics") = profile$ghosts
  attr(lens, "polynomial_optics") = profile$coefficients
  attr(lens, "iris_shape") = profile$iris_shape
  lens = attach_lens_controls(lens, profile)
  attr(lens, "front_optic") = profile$front_optic
  attr(lens, "split_diopter") = profile$split_diopter
  lens
}

#' @param lens Native prescription matrix.
#' @param profile Validated lens file contents.
#' @return A descriptor with physical sensor, iris and adapter settings.
#' @keywords internal
#' @noRd
attach_lens_controls = function(lens, profile) {
  iris = profile[["iris"]]
  p = profile$glass_pupil
  if (length(iris) || length(p)) {
    if (is.null(p)) {
      p = pupil_defaults()
    }
    angle = if (is.null(iris$rotation)) 0 else iris$rotation %% 360 * pi / 180
    curve = if (is.null(iris$blade_curvature)) 0 else iris$blade_curvature
    attr(lens, "iris_controls") = unname(c(
      cos(angle),
      sin(angle),
      curve,
      p[c("obstruction", "apodization", "vignette")],
      tan(p[c("tilt_x", "tilt_y")] * pi / 180),
      p[c("shift_x", "shift_y")]
    ))
    if (!is.null(iris$mask)) attr(lens, "iris_mask") = t(iris$mask)
  }
  attr(lens, "adapter_squeeze") = profile$adapter_squeeze
  attr(lens, "adapter_stack") = profile$stack
  lens
}

#' @param path A saved polynomial lens profile path.
#' @return The validated profile with its prescription, coefficients and optional attachment.
#' @keywords internal
#' @noRd
read_lens_profile = function(path) {
  profile = readRDS(path)
  if (!is.list(profile)) {
    stop("Invalid polynomial lens profile.", call. = FALSE)
  }
  lens = profile$prescription
  if (identical(profile$version, 3L)) {
    validate_pupil_profile(profile)
  } else if (
    !(identical(profile$version, 1L) || identical(profile$version, 2L)) ||
      !is.matrix(lens) ||
      !is.numeric(lens) ||
      nrow(lens) < 1L ||
      ncol(lens) != 4L ||
      any(!is.finite(lens)) ||
      any(lens[, 2] < 0) ||
      any(lens[, 4] <= 0) ||
      any(lens[lens[, 1] != 0, 3] <= 0) ||
      !is.matrix(profile$coefficients) ||
      !is.numeric(profile$coefficients)
  ) {
    stop("Invalid polynomial lens profile.", call. = FALSE)
  }
  validate_iris_controls(profile[["iris"]])
  if (!is.null(profile$glass_pupil)) {
    validate_pupil_settings(profile$glass_pupil)
  }
  if (!is.null(profile$stack)) {
    if (
      !is.list(profile$stack) ||
        !all(vapply(
          profile$stack,
          inherits,
          logical(1),
          "rayrender_lens_adapter"
        ))
    ) {
      stop("Invalid adapter stack.", call. = FALSE)
    }
    for (a in profile$stack) {
      if (!is.null(a$front_glass)) {
        validate_glass_adapter(a$front_glass)
      }
      if (!is.null(a$front_optic)) validate_front_optic(a$front_optic)
    }
  }
  if (!is.null(profile$adapter_squeeze)) {
    if (is.null(profile$adapter_axis)) {
      stop("A squeeze factor requires a mounted converter.", call. = FALSE)
    }
    lens_adapter_anamorphic(squeeze = profile$adapter_squeeze)
  }
  if (!is.null(profile$f_number)) {
    lens_stop_diameter(profile, profile$f_number)
  }
  shape = profile$iris_shape
  if (
    !is.null(shape) &&
      (profile$version == 3L ||
        !is.numeric(shape) ||
        length(shape) != 1L ||
        !shape %in% c(-3:0, 3:32) ||
        !any(lens[, 1] == 0))
  ) {
    stop("Invalid glass iris shape or missing aperture stop.", call. = FALSE)
  }
  if (
    identical(profile$version, 2L) ||
      (identical(profile$version, 3L) && !is.null(profile$split_diopter))
  ) {
    filter = profile$split_diopter
    if (
      !is.numeric(filter) ||
        !identical(names(filter), c("power", "angle", "offset", "distance")) ||
        any(!is.finite(filter)) ||
        filter[1] < 0 ||
        filter[4] < 0
    ) {
      stop("Invalid split-field diopter profile.", call. = FALSE)
    }
  } else if (!is.null(profile$split_diopter)) {
    stop("Invalid split-field diopter profile version.", call. = FALSE)
  }
  if (is.null(profile$adapter_axis) && !is.null(profile$ghosts)) {
    profile$adapter_axis = profile$ghosts$axis
  }
  if (
    !is.null(profile$adapter_axis) &&
      !(is.numeric(profile$adapter_axis) &&
        length(profile$adapter_axis) == 1L &&
        profile$adapter_axis %in% 0:2)
  ) {
    stop("Invalid lens adapter axis.", call. = FALSE)
  }
  if (identical(as.integer(profile$adapter_axis), 0L)) {
    profile$adapter_axis = NULL
  }
  attachments = profile[c(
    "adapter_axis",
    "stack",
    "front_glass",
    "split_diopter",
    "front_optic"
  )]
  if (sum(!vapply(attachments, is.null, logical(1))) > 1L) {
    stop(
      "A camera profile must contain only one front attachment or one ordered stack.",
      call. = FALSE
    )
  }
  if (!is.null(profile$front_optic)) {
    validate_front_optic(profile$front_optic)
  }
  if (!is.null(profile$front_glass)) {
    validate_glass_adapter(profile$front_glass)
  }
  if (
    !is.null(profile$ghosts) &&
      (!identical(profile$front_glass, profile$ghosts$front_glass) ||
        !identical(profile$stack, profile$ghosts$stack) ||
        !identical(profile$adapter_squeeze, profile$ghosts$adapter_squeeze))
  ) {
    stop(
      "The ghost prescription must match the mounted glass adapter.",
      call. = FALSE
    )
  }
  profile
}
