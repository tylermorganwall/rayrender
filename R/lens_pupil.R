#' Set a photographic lens aperture, movement and transmission
#'
#' Use `pupil = lens_pupil(...)` in [camera_lens()] to change the shape of
#' defocused highlights on any lens in [camera_lenses_available()]. The
#' glass prescriptions support physical stop masks, sensor movements and
#' transmission. Swirl, field curvature and spherical aberration are authored
#' only on analytic lenses. Each `NULL` keeps the preset or saved value.
#' @md
#' @aliases pupil
#' @param shape Default `NULL`. Use `"circle"` (or `"round"`), `"triangle"`,
#'   `"diamond"`, `"hexagon"`, `"star"`, `"heart"` or `"sieve"`. An integer
#'   from 3 to 32 gives a regular polygon with that many sides. A numeric
#'   matrix sets a transmission mask on a round opening.
#' @param f_number Default `NULL`. Positive f-number. Sets the full opening on
#'   analytic models. For glass this selects the default working stop using
#'   the entrance pupil of the objective. An explicit render aperture wins.
#' @param tilt Default `NULL`. Horizontal and vertical lens-normal angles
#'   (sensor-normal angles on glass) in
#'   degrees, each between -20 and 20. Use `c(0, 0)` to level the focus plane.
#' @param shift Default `NULL`. Horizontal and vertical optical-center offsets
#'   in mm at unit camera scale. Shift reframes the image with a level camera.
#' @param squeeze Default `NULL`. Anamorphic squeeze from 1 to 3. Output has
#'   square pixels and is already desqueezed. On glass a factor above one
#'   mounts a physical front converter. Use [lens_adapter_anamorphic()] in
#'   an adapter list to combine it with other optics.
#' @param squeeze_axis Default `NULL`. Direction of optical squeeze. Use
#'   `"vertical"` for horizontal oval bokeh or `"horizontal"` for vertical ovals.
#'   For the full gate, divide the sensor aspect ratio by the vertical squeeze,
#'   or multiply it by the horizontal squeeze.
#' @param swirl Default `NULL`. Strength of tangential off-axis bokeh from 0
#'   to 30. Higher settings narrow the pupil in the radial direction.
#' @param vignette Default `NULL`. On glass, the distance to a second clear
#'   opening beyond the iris in full-open stop radii. On analytic models,
#'   nonnegative displacement of a second circular
#'   stop at the film corner, in units of the full pupil radius.
#' @param curvature Default `NULL`. Signed fractional change in optical power
#'   with squared field height, measured relative to the film half-diagonal.
#' @param spherical Default `NULL`. Fraction of optical power subtracted with
#'   squared pupil radius. Negative values increase power toward the rim.
#' @param apodization Default `NULL`. Nonnegative exponential attenuation
#'   coefficient for the squared pupil radius. Higher values soften the rim.
#' @param obstruction Default `NULL`. Opaque central radius as a fraction of
#'   the full pupil radius, at least zero and less than one.
#' @param rotation Default `NULL`. Rotate the opening and mask in degrees
#'   counterclockwise in the stop plane.
#' @param blade_curvature Default `NULL`. Round a polygon from straight blades
#'   (0) to a circle (1).
#' @param mask Default `NULL`. Numeric matrix of transmission values from
#'   0 to 1, sampled bilinearly across the opening. Row one is the top.
#'   A constant matrix of ones clears a previous mask.
#' @return Pupil settings for the `pupil` argument of [camera_lens()].
#' @export
#' @details On a glass lens, the shape clips rays at the physical iris.
#'   The render-time `aperture` is the diameter of the enclosing circle in mm.
#'   Changing the shape reuses the fitted coefficients. Use `shape = "circle"`
#'   to restore a round stop. A custom glass prescription needs a zero-radius
#'   stop row. With multiple stops the mask applies at each stop.
#'
#'   Analytic models sample the aperture directly using Gaussian thin-lens
#'   imaging with tilt and decentering. Focus distance is measured from the
#'   film and must be at least four scaled focal lengths.
#'
#'   A two-column `.pupil` file lists a setting name and number per line.
#'   It requires `focal_length` (mm) and `f_number`. Other numeric controls
#'   default to zero except `squeeze`, which defaults to one. Use `tilt_x`,
#'   `tilt_y`, `shift_x` and `shift_y` for individual components. Shape codes
#'   are 0 for a circle, 3 to 32 for polygons, -1 for a star, -2 for a heart
#'   and -3 for a perforated plate. Set `squeeze_axis` in R.
#' @examples
#' # Clip out-of-focus lights with a six-blade iris in the telephoto.
#' tele = camera_lens("telephoto", pupil = lens_pupil(shape = 6))
#' # Reuse its glass calibration with a round opening.
#' round_tele = camera_lens(tele, pupil = lens_pupil(shape = "circle"))
#' # Analytic models also let you control swirl, framing and f-number.
#' projector = camera_lens("projector-swirl-75", pupil = lens_pupil(swirl = 16))
#' movement = camera_lens("tilt-shift-45",
#'   pupil = lens_pupil(tilt = c(5, 0), shift = c(0, 2))
#' )
#' heart = camera_lens("round-85", pupil = lens_pupil(shape = "heart", f_number = 2))
lens_pupil = function(
  shape = NULL,
  f_number = NULL,
  tilt = NULL,
  shift = NULL,
  squeeze = NULL,
  squeeze_axis = NULL,
  swirl = NULL,
  vignette = NULL,
  curvature = NULL,
  spherical = NULL,
  apodization = NULL,
  obstruction = NULL,
  rotation = NULL,
  blade_curvature = NULL,
  mask = NULL
) {
  if (is.matrix(shape)) {
    if (!is.null(mask)) {
      stop("Supply only one aperture mask.", call. = FALSE)
    }
    mask = shape
    shape = "circle"
  }
  iris = list(
    rotation = rotation,
    blade_curvature = blade_curvature,
    mask = mask
  )
  validate_iris_controls(iris)
  if (is.character(shape)) {
    codes = c(
      circle = 0,
      round = 0,
      triangle = 3,
      diamond = 4,
      hexagon = 6,
      star = -1,
      heart = -2,
      sieve = -3
    )
    if (length(shape) != 1L || !shape %in% names(codes)) {
      stop(
        "Unknown pupil shape. See ?lens_pupil for supported shapes.",
        call. = FALSE
      )
    }
    shape = codes[[shape]]
  }
  if (!is.null(squeeze_axis)) {
    squeeze_axis = match.arg(squeeze_axis, c("horizontal", "vertical"))
  }
  if (
    !is.null(f_number) &&
      (!is.numeric(f_number) ||
        length(f_number) != 1L ||
        !is.finite(f_number) ||
        f_number <= 0)
  ) {
    stop("Supply a positive, finite f_number.", call. = FALSE)
  }
  controls = list(
    shape = shape,
    tilt = tilt,
    shift = shift,
    squeeze = squeeze,
    swirl = swirl,
    vignette = vignette,
    curvature = curvature,
    spherical = spherical,
    apodization = apodization,
    obstruction = obstruction
  )
  settings = pupil_defaults()
  supplied = character()
  for (key in names(controls)) {
    value = controls[[key]]
    if (is.null(value)) {
      next
    }
    fields = if (key %in% c("tilt", "shift")) {
      paste0(key, c("_x", "_y"))
    } else {
      key
    }
    if (
      !is.numeric(value) ||
        length(value) != length(fields) ||
        any(!is.finite(value))
    ) {
      stop("Invalid ", key, " setting.", call. = FALSE)
    }
    settings[fields] = value
    supplied = c(supplied, fields)
  }
  validate_pupil_settings(settings)
  structure(
    list(
      iris = iris[!vapply(iris, is.null, logical(1))],
      settings = settings[supplied],
      f_number = f_number,
      squeeze_axis = squeeze_axis
    ),
    class = "rayrender_lens_pupil"
  )
}

#' @param iris Saved aperture rotation, blade curvature and transmission map.
#' @return Invisibly returns NULL after checking all supplied controls.
#' @keywords internal
#' @noRd
validate_iris_controls = function(iris) {
  for (name in c("rotation", "blade_curvature")) {
    value = iris[[name]]
    if (
      !is.null(value) &&
        (!is.numeric(value) ||
          length(value) != 1L ||
          !is.finite(value) ||
          (name == "blade_curvature" && (value < 0 || value > 1)))
    ) {
      stop("Invalid ", name, " setting.", call. = FALSE)
    }
  }
  mask = iris$mask
  if (
    !is.null(mask) &&
      (!is.matrix(mask) ||
        !is.numeric(mask) ||
        !length(mask) ||
        any(!is.finite(mask)) ||
        any(mask < 0 | mask > 1))
  ) {
    stop(
      "Use a numeric aperture mask matrix with values from 0 to 1.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' @param profile A glass or analytic lens profile.
#' @param pupil Overrides from lens_pupil().
#' @return The profile with the supplied pupil controls and full aperture.
#' @keywords internal
#' @noRd
apply_lens_pupil = function(profile, pupil) {
  if (length(pupil$iris)) {
    profile[["iris"]][names(pupil$iris)] = pupil$iris
  }
  if (profile$version != 3L) {
    controls = pupil$settings
    if (any(names(controls) %in% c("swirl", "curvature", "spherical"))) {
      stop(
        "Swirl, field curvature and spherical aberration require an analytic pupil.",
        call. = FALSE
      )
    }
    if ("squeeze" %in% names(controls) || !is.null(pupil$squeeze_axis)) {
      if (
        !is.null(profile$front_glass) ||
          !is.null(profile$split_diopter) ||
          !is.null(profile$front_optic) ||
          !is.null(profile$stack)
      ) {
        stop(
          "Use lens_adapter_anamorphic() in the adapter list for a stacked converter.",
          call. = FALSE
        )
      }
      factor = if ("squeeze" %in% names(controls)) {
        controls[["squeeze"]]
      } else if (!is.null(profile$adapter_axis)) {
        if (is.null(profile$adapter_squeeze)) 1.5 else profile$adapter_squeeze
      } else {
        stop(
          "Supply squeeze or mount a converter before changing squeeze_axis.",
          call. = FALSE
        )
      }
      orientation = pupil$squeeze_axis
      if (is.null(orientation)) {
        orientation = if (identical(profile$adapter_axis, 2L)) {
          "vertical"
        } else {
          "horizontal"
        }
      }
      converter = if (factor > 1) {
        lens_adapter_anamorphic(orientation, squeeze = factor)
      }
      profile$adapter_axis = converter$adapter_axis
      profile$adapter_squeeze = converter$adapter_squeeze
      controls = controls[names(controls) != "squeeze"]
    }
    if (!length(controls) && is.null(pupil$f_number) && !length(pupil$iris)) {
      return(profile)
    }
    if (!any(profile$prescription[, 1] == 0)) {
      stop(
        "A shaped glass aperture requires a stop row with radius zero.",
        call. = FALSE
      )
    }
    if ("shape" %in% names(controls)) {
      shape = controls[["shape"]]
      profile$iris_shape = if (shape != 0) shape
      controls = controls[names(controls) != "shape"]
    }
    if (length(controls)) {
      if (is.null(profile$glass_pupil)) {
        profile$glass_pupil = pupil_defaults()
      }
      profile$glass_pupil[names(controls)] = controls
    }
    if (!is.null(pupil$f_number)) {
      profile$f_number = pupil$f_number
    }
    return(profile)
  }
  profile$pupil[names(pupil$settings)] = pupil$settings
  if (!is.null(pupil$squeeze_axis)) {
    profile$squeeze_axis = pupil$squeeze_axis
  }
  if (!is.null(pupil$f_number)) {
    profile$optics["f_number"] = pupil$f_number
    profile$optics["aperture"] = profile$optics[["focal_length"]] /
      pupil$f_number
  }
  validate_pupil_profile(profile)
  profile
}

#' @return A circular pupil with unit squeeze and all other controls disabled.
#' @keywords internal
#' @noRd
pupil_defaults = function() {
  keys = pupil_setting_names()
  settings = stats::setNames(numeric(length(keys)), keys)
  settings["squeeze"] = 1
  settings
}

#' @param path A two-column pupil prescription with named settings.
#' @return The validated model, focal length and full aperture.
#' @keywords internal
#' @noRd
read_pupil_file = function(path) {
  fields = utils::read.table(
    path,
    col.names = c("field", "value"),
    colClasses = c("character", "numeric"),
    comment.char = "#"
  )
  keys = pupil_setting_names()
  required = c("focal_length", "f_number")
  if (
    anyDuplicated(fields$field) ||
      !all(required %in% fields$field) ||
      !all(fields$field %in% c(required, keys))
  ) {
    stop("Invalid fields in analytic pupil file.", call. = FALSE)
  }
  values = stats::setNames(fields$value, fields$field)
  settings = pupil_defaults()
  present = intersect(keys, names(values))
  settings[present] = values[present]
  focal = values[["focal_length"]]
  f_number = values[["f_number"]]
  profile = list(
    version = 3L,
    lens = tools::file_path_sans_ext(basename(path)),
    pupil = settings,
    optics = c(
      focal_length = focal,
      back_focus = focal,
      f_number = f_number,
      aperture = focal / f_number
    )
  )
  validate_pupil_profile(profile)
  profile
}

#' @param profile A validated analytic pupil profile.
#' @param focal_length Requested focal length in millimetres.
#' @return The profile scaled to the requested focal length at its original f-number.
#' @keywords internal
#' @noRd
set_pupil_focal_length = function(profile, focal_length) {
  if (
    !is.numeric(focal_length) ||
      length(focal_length) != 1L ||
      !is.finite(focal_length) ||
      focal_length <= 0
  ) {
    stop("Supply a positive focal length.", call. = FALSE)
  }
  profile$optics[c("focal_length", "back_focus", "aperture")] =
    c(focal_length, focal_length, focal_length / profile$optics[["f_number"]])
  validate_pupil_profile(profile)
  profile
}

#' @return The ordered controls shared with the native pupil ray generator.
#' @keywords internal
#' @noRd
pupil_setting_names = function() {
  c(
    "squeeze",
    "swirl",
    "vignette",
    "spherical",
    "curvature",
    "apodization",
    "obstruction",
    "shape",
    "tilt_x",
    "tilt_y",
    "shift_x",
    "shift_y"
  )
}

#' @param profile A saved analytic pupil lens.
#' @return Invisibly returns NULL when the stored optics and controls are valid.
#' @keywords internal
#' @noRd
validate_pupil_profile = function(profile) {
  p = profile$pupil
  o = profile$optics
  if (
    !(is.null(profile$squeeze_axis) ||
      identical(profile$squeeze_axis, "horizontal") ||
      identical(profile$squeeze_axis, "vertical")) ||
      !is.numeric(o) ||
      !identical(
        names(o),
        c("focal_length", "back_focus", "f_number", "aperture")
      ) ||
      any(!is.finite(o)) ||
      any(o <= 0)
  ) {
    stop("Invalid analytic pupil optics or settings.", call. = FALSE)
  }
  validate_pupil_settings(p)
}

#' @param p Complete numeric controls in native pupil order.
#' @return Invisibly returns NULL for valid pupil settings.
#' @keywords internal
#' @noRd
validate_pupil_settings = function(p) {
  if (
    !is.numeric(p) ||
      !identical(names(p), pupil_setting_names()) ||
      any(!is.finite(p)) ||
      p["squeeze"] < 1 ||
      p["squeeze"] > 3 ||
      p["swirl"] < 0 ||
      p["swirl"] > 30 ||
      p["vignette"] < 0 ||
      p["apodization"] < 0 ||
      p["obstruction"] < 0 ||
      p["obstruction"] >= 1 ||
      !(p["shape"] %in% c(-3:0, 3:32)) ||
      any(abs(p[c("tilt_x", "tilt_y")]) > 20)
  ) {
    stop("Invalid analytic pupil optics or settings.", call. = FALSE)
  }
  invisible(NULL)
}
