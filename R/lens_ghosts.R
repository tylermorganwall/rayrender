#' Configure internal-reflection ghosts for a glass lens
#'
#' Pass these settings to `ghosts` in [camera_lens()]. Each light sample
#' contributes through every eligible pair of reflecting surfaces. The renderer
#' adds the surviving paths in linear light. Set `bloom = FALSE` to isolate them.
#' @md
#' @aliases ghosts
#' @param samples Default `4096L`. Average entrance pupil samples per light for
#'   a frame. Bright sources receive a larger share. A deferred preview or
#'   paused timeline keeps sampling beyond this budget while the view is fixed.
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
#'   Stacks and faceted prisms use exact tracing. A transmission matrix,
#'   obstruction, apodization or extra vignette stop also requires exact
#'   tracing to evaluate the transmission at each iris crossing.
#' @param sensor_reflectance Default `0`. Fraction of incident light reflected
#'   specularly by the active sensor area. Supply a number from 0 to 1 or
#'   three fractions in red, green, blue order. A positive value adds one
#'   sensor-to-glass path per refracting interface. Zero keeps glass pairs only.
#' @param reconstruction Default `"adaptive"`. Smooth the accumulated ghost
#'   image with a filter that narrows as more rays reach the entrance pupil.
#'   Use `"wavelet"` to reduce grain and broad blotches while retaining
#'   narrow streaks, or `"bilinear"` to see the original four-pixel splats. This setting
#'   applies to both the preview and the final image, independently of scene
#'   denoising. Changing it reuses the optical fit.
#' @return Ghost settings for the `ghosts` argument of [camera_lens()].
#' @export
#' @details Use `ghosts = TRUE` to enable the defaults for a new glass lens.
#'   On a saved profile, only explicitly supplied settings change. Coatings
#'   stay with the surfaces when rotating or removing an attachment. New
#'   surfaces default to bare glass. Use `lens_ghosts(strength = 0)` to mute
#'   reflections while retaining a fit, or `ghosts = FALSE` to remove it.
#'
#'   With N refracting surfaces the renderer evaluates N(N - 1)/2 glass pairs.
#'   The Petzval has seven interfaces and 21 pairs. With the four-surface
#'   anamorphic converter there are 55 pairs, including 28 between the groups.
#'   The aperture stop clips each crossing and contributes no reflecting face.
#'   Some paths miss the sensor or overlap other ghosts.
#'
#'   With a single anamorphic converter, the front cylinder moves with
#'   focus. The renderer traces incoming rays through that element and
#'   uses the position and direction at the rear cylinder to evaluate
#'   fits for the stationary glass. Paths reflecting in the moving element
#'   use surface tracing at the current spacing. Older saved anamorphic
#'   profiles use surface tracing until resaved with [camera_lens()].
#'
#'   For a sensor reflection, light first hits the finite, tilted and shifted
#'   sensor, reflects back to a glass interface and returns to the sensor.
#'   The renderer traces these paths through the surfaces at the current focus
#'   even with `method = "polynomial"`. The setting leaves direct exposure and
#'   the saved glass fits unchanged. It models a single flat reflective plane.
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
#'   It samples the camera and moving emitters across the shutter interval
#'   and preserves scene alpha. It models geometric ghosts. Diffraction,
#'   volume attenuation and indirect illumination
#'   require additional light paths. The direct camera uses rayrender's usual
#'   transmission weighting. Coatings control the reflected pass.
#'
#'   CPU ghost tracing uses the renderer's `parallel` setting and worker
#'   count (for example, `options(cores = 8)`). Use `integrator_type = "nee"`
#'   for CPU rendering. With `integrator_type = "metal"`, or when `"auto"`
#'   selects Metal, the GPU evaluates fitted and traced glass pairs in single
#'   precision. The CPU handles visibility, rechecks numerically ambiguous
#'   rays and adds the contributions in sample order.
#'
#'   Custom pupils, stacked or faceted attachments, sensor reflections and
#'   unavailable Metal resources use the CPU. For a Metal request, inspect
#'   `attr(frame, "wavefront")$ghost_backend` on the returned image for
#'   `"metal"`, `"cpu"` or `"mixed"` (a switch to CPU between batches).
#'   `ghost_fallback` gives the reason for a switch when present.
#'
#'   Each preview update adds a batch of pupil samples from all lights to
#'   the same exposure. Reconstruction uses the accumulated linear radiance
#'   each time. It preserves the total light in each channel and may soften
#'   fine detail at low sample counts. The renderer adds reflections after
#'   scene denoising and before display exposure. Changing the view, optics,
#'   lighting or scene time restarts sampling. Press G to hide reflections
#'   and pause their sampling. Press G again to resume for the current view.
#'   Shift+Enter saves the current preview. With `deferred_render = TRUE`,
#'   Return keeps all accumulated ghost samples and completes any remaining
#'   budget if reflections are on.
#'
#'   Wavelet reconstruction estimates noise at five spatial scales from
#'   alternating batches of rays. With only one batch, it splits incoming
#'   rays into two groups, keeping all reflections of each ray together.
#'   Every update uses the current exposure alone. The filter can reduce
#'   flicker in broad reflections, though narrow streaks can vary slightly
#'   in width. It uses more memory and CPU time than adaptive smoothing,
#'   including when Metal evaluates the optical paths.
#'
#'   The sideways adapter is a synthetic Galilean pair. See
#'   `vignette("lens-adapters", package = "rayrender")` for diagrams of
#'   the glass surfaces and the individual reflection paths.
#'   The local fits follow the per-ghost approach of
#'   [Bodonyi et al.](https://doi.org/10.1007/s00371-024-03625-7).
#' @examplesIf interactive()
#' # Save once. The scene and camera motion can use the same lens file.
#' lens = camera_lens("petzval",
#'   adapter = lens_adapter_anamorphic("vertical"),
#'   ghosts = lens_ghosts(samples = 8192L, coating_nm = 95, reconstruction = "wavelet")
#' )
#' scene = sphere(x = .7, z = -1, radius = .03, material = light(intensity = 150))
#' render_scene(scene, camera_description_file = lens, film_size = 55,
#'              aperture = 19.7, lookfrom = c(0, 0, 3), lookat = c(0, 0, 0),
#'              focal_distance = 3, bloom = FALSE)
lens_ghosts = function(
  samples = 4096L,
  strength = 1,
  coating_nm = 0,
  method = "polynomial",
  sensor_reflectance = 0,
  reconstruction = "adaptive"
) {
  settings = list(
    samples = samples,
    strength = strength,
    coating_nm = coating_nm,
    method = match.arg(method, c("polynomial", "trace")),
    sensor_reflectance = sensor_reflectance,
    reconstruction = match.arg(
      reconstruction,
      c("adaptive", "bilinear", "wavelet")
    )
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
  reflectance = settings$sensor_reflectance
  if (
    !is.numeric(reflectance) ||
      !is.null(dim(reflectance)) ||
      !length(reflectance) %in% c(1L, 3L) ||
      any(!is.finite(reflectance)) ||
      any(reflectance < 0 | reflectance > 1)
  ) {
    stop(
      "Supply sensor_reflectance as one fraction or three RGB fractions from 0 to 1.",
      call. = FALSE
    )
  }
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
  added = added + stack_surfaces(profile$stack)
  if (!is.null(old)) {
    settings$samples = old$samples
    settings$strength = old$strength
    settings$reconstruction = old$reconstruction
    settings$sensor_reflectance = if (is.null(old$sensor_reflectance)) {
      0
    } else {
      old$sensor_reflectance
    }
    settings$method = if (is.null(old$map)) "trace" else "polynomial"
    # Coatings follow their surfaces when the front attachment is mounted or removed.
    previous = if (old$axis != 0L) {
      4L
    } else if (!is.null(old$front_glass)) {
      2L
    } else {
      0L
    }
    previous = previous + stack_surfaces(old$stack)
    same_glass = identical(old$stack, profile$stack) &&
      identical(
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
        (axis == 0L || identical(old$map$first_surface, 2L)) &&
        identical(old$axis, axis) &&
        identical(old$front_glass, glass) &&
        identical(old$stack, profile$stack) &&
        identical(old$adapter_squeeze, profile$adapter_squeeze) &&
        identical(old$coating_nm, coating_nm)
    ) {
      old$map
    } else {
      prescription = profile$prescription
      attr(prescription, "front_glass") = glass
      attr(prescription, "adapter_stack") = profile$stack
      attr(prescription, "adapter_squeeze") = profile$adapter_squeeze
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
  # Preserve the representation of profiles saved before sensor reflections.
  if (any(settings$sensor_reflectance > 0)) {
    result$sensor_reflectance = as.numeric(settings$sensor_reflectance)
  }
  if (
    !is.null(settings$reconstruction) && settings$reconstruction != "adaptive"
  ) {
    result$reconstruction = settings$reconstruction
  }
  result$stack = profile$stack
  result$adapter_squeeze = profile$adapter_squeeze
  result
}
