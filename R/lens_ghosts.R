#' Configure internal-reflection ghosts for a glass lens
#'
#' Pass these settings to `ghosts` in [camera_lens()]. Each ghost path
#' reflects at two surfaces before reaching the sensor. The renderer adds the
#' reflected light to the linear image. Set `bloom = FALSE` to isolate the effect.
#' @md
#' @aliases ghosts
#' @param samples Default `4096L`. Average entrance pupil samples per light per frame.
#'   Bright sources receive a larger share. Increase this for smoother ghosts.
#' @param strength Default `1`. Nonnegative multiplier on ghost irradiance.
#'   Zero isolates the direct image with the same adapter and framing.
#' @param coating_nm Default `0`. Thickness in nanometres of a lossless
#'   single-layer coating of index 1.38. Zero gives bare glass. Supply one
#'   thickness for all surfaces or one per row in scene-to-sensor order,
#'   including iris rows (ignored) and all physical attachment surfaces.
#'   Count four extra surfaces for [lens_adapter_anamorphic()] or two for
#'   [lens_adapter_glass()] or [lens_adapter_glass_prism()].
#' @param method Default `"polynomial"`. Fit local sparse cubic transfers
#'   per reflecting pair. Use `"trace"` to trace every path through the surfaces
#'   as an optical reference.
#'   A faceted glass prism always uses surface tracing.
#' @return Ghost settings for the `ghosts` argument of [camera_lens()].
#' @export
#' @details Use `ghosts = TRUE` to enable the defaults for a new glass lens.
#'   On a saved profile, only explicitly supplied settings change. Coatings
#'   stay with the surfaces when rotating or removing an attachment. New
#'   surfaces default to bare glass. Use `lens_ghosts(strength = 0)` to mute
#'   reflections while retaining a fit, or `ghosts = FALSE` to remove it.
#'
#'   Aperture, focus, camera scale, exposure and light positions can change
#'   between frames. Fits
#'   predict exit position, exit slope, clearances and RGB throughput for both
#'   angular coordinates. Boundaries, uncalibrated angles and cells failing
#'   error checks use exact tracing. For a shaped iris, rays that may hit a
#'   mask edge are traced at every crossing of the stop, including after
#'   either reflection. A new focal length in [camera_lens()]
#'   refits the modified glass prescription. Coatings are evaluated at 610, 550 and
#'   460 nm using the prescription's glass indices. The default four-column
#'   format has a single refractive index per surface.
#'
#'   The pass samples point/spot/projection lights, emissive surface lights
#'   and explicit infinite lights from the front element, including outside the
#'   direct field of view. Surface visibility is sampled across the pupil.
#'   It uses the frame pose, preserves scene alpha, and runs on the CPU for
#'   both CPU and Metal output. It models geometric ghosts. Diffraction,
#'   volume attenuation, shutter-integrated ghost motion, and indirect illumination
#'   require additional light paths. The direct camera uses rayrender's usual
#'   transmission weighting. Coatings control the reflected pass.
#'
#'   The sideways adapter is a synthetic Galilean pair. The independent
#'   `extdata/petzval-portrait/ghost-bench.R` example traces its glass surfaces.
#'   The local fits follow the per-ghost approach of
#'   [Bodonyi et al.](https://doi.org/10.1007/s00371-024-03625-7).
#' @examplesIf interactive()
#' # Save once. The scene and camera motion can use the same lens file.
#' lens = camera_lens("petzval",
#'   adapter = lens_adapter_anamorphic("vertical"),
#'   ghosts = lens_ghosts(samples = 8192L, coating_nm = 95)
#' )
#' scene = sphere(x = .7, z = -1, radius = .03, material = light(intensity = 150))
#' render_scene(scene, camera_description_file = lens, film_size = 55,
#'              aperture = 19.7, lookfrom = c(0, 0, 3), lookat = c(0, 0, 0),
#'              focal_distance = 3, bloom = FALSE)
lens_ghosts = function(
  samples = 4096L,
  strength = 1,
  coating_nm = 0,
  method = "polynomial"
) {
  settings = list(
    samples = samples,
    strength = strength,
    coating_nm = coating_nm,
    method = match.arg(method, c("polynomial", "trace"))
  )
  validate_ghost_settings(settings)
  # Explicit defaults can reset a saved setting. Omitted values inherit it.
  structure(
    settings,
    class = "rayrender_lens_ghosts",
    specified = names(match.call())[-1L]
  )
}

#' @param settings Sampling, intensity and coating settings.
#' @return Invisibly returns NULL for valid controls.
#' @keywords internal
#' @noRd
validate_ghost_settings = function(settings) {
  samples = settings$samples
  strength = settings$strength
  coating_nm = settings$coating_nm
  if (
    !is.numeric(coating_nm) ||
      !length(coating_nm) ||
      any(!is.finite(coating_nm)) ||
      any(coating_nm < 0)
  ) {
    stop(
      "Supply a nonnegative coating thickness per surface or a single thickness.",
      call. = FALSE
    )
  }
  if (
    !is.numeric(samples) ||
      length(samples) != 1L ||
      !is.finite(samples) ||
      samples < 1 ||
      samples > .Machine$integer.max ||
      samples != floor(samples) ||
      !is.numeric(strength) ||
      length(strength) != 1L ||
      !is.finite(strength) ||
      strength < 0
  ) {
    stop(
      "Supply a positive integer sample count and finite nonnegative strength.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' @param profile The current glass prescription and any previous ghost calibration.
#' @param axis Front attachment orientation as an integer from zero to two.
#' @param options Controls from lens_ghosts().
#' @param refit Whether a changed prescription requires a fresh ghost calibration.
#' @return Sampling controls and an optional table of reflected ray transfers.
#' @keywords internal
#' @noRd
fit_profile_ghosts = function(profile, axis, options, refit) {
  old = profile$ghosts
  settings = options
  glass = profile$front_glass
  added = if (axis != 0L) {
    4L
  } else if (!is.null(glass)) {
    2L
  } else {
    0L
  }
  if (!is.null(old)) {
    settings$samples = old$samples
    settings$strength = old$strength
    settings$method = if (is.null(old$map)) "trace" else "polynomial"
    # Coatings follow their surfaces when the front attachment is mounted or removed.
    previous = if (old$axis != 0L) {
      4L
    } else if (!is.null(old$front_glass)) {
      2L
    } else {
      0L
    }
    same_glass = identical(
      glass[setdiff(names(glass), c("angle", "gap"))],
      old$front_glass[setdiff(names(old$front_glass), c("angle", "gap"))]
    )
    settings$coating_nm = if (previous == added && same_glass) {
      old$coating_nm
    } else {
      c(rep(0, added), utils::tail(old$coating_nm, nrow(profile$prescription)))
    }
    specified = attr(options, "specified")
    settings[specified] = options[specified]
    validate_ghost_settings(settings)
  }
  coating_nm = settings$coating_nm
  samples = settings$samples
  strength = settings$strength
  method = match.arg(settings$method, c("polynomial", "trace"))
  total = nrow(profile$prescription) + added
  if (!(length(coating_nm) %in% c(1L, total))) {
    stop(
      "Supply one coating thickness or ",
      total,
      " values in scene-to-sensor order.",
      call. = FALSE
    )
  }
  coating_nm = rep_len(as.numeric(coating_nm), total)
  map = NULL
  if (method == "polynomial") {
    map = if (
      !refit &&
        !is.null(old$map) &&
        identical(old$axis, axis) &&
        identical(old$front_glass, glass) &&
        identical(old$coating_nm, coating_nm)
    ) {
      old$map
    } else {
      prescription = profile$prescription
      attr(prescription, "front_glass") = glass
      fit_ghost_optics_rcpp(prescription, axis, coating_nm)
    }
  }
  result = list(
    version = 1L,
    axis = axis,
    coating_nm = coating_nm,
    samples = as.integer(samples),
    strength = strength,
    map = map
  )
  if (!is.null(glass)) {
    result$front_glass = glass
  }
  result
}
