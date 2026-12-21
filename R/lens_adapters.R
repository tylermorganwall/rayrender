#' Shape focus, framing, and repeated images with front attachments
#'
#' Mount one of these attachments with the `adapter` argument of
#' [camera_lens()]. They operate on rays leaving a glass or analytic pupil
#' objective. The same attachment can be used on several saved lenses.
#' @md
#' @param power Default `1`. Added optical power in diopters (inverse metres).
#'   Zero is neutral. For a nearer subject, start with `1 / near - 1 / far`,
#'   with both distances measured from the attachment in metres.
#' @param distance Default `0`. Clearance in millimetres ahead of the objective.
#'   Moving a selective diopter forward changes which rays cross its powered area.
#' @return A front attachment for [camera_lens()].
#' @export
#' @details
#' * `lens_adapter_closeup()` adds positive power across the whole opening.
#' * `lens_adapter_cylinder()` adds power along one meridian, producing
#'   directional defocus. Its powered meridian is perpendicular to its cylinder axis.
#' * `lens_adapter_strip()` focuses a band closer and leaves both sides clear.
#' * `lens_adapter_halo()` focuses an outer annulus closer and leaves a central hole clear.
#' * `lens_adapter_afocal()` changes the angle of view. Its ideal afocal transfer
#'   scales ray height and slope reciprocally at one plane.
#' * `lens_adapter_prism()` partitions the opening into equal angular sectors. Each
#'   facet deflects its rays toward the axis by the specified on-axis angle,
#'   allowing several views of one subject.
#'
#' These are geometric, paraxial models with unit transmission. With a glass
#'   objective and `ghosts = TRUE`, incoming light passes through the attachment
#'   before it reflects between objective surfaces.
#' They have unlimited outer diameter. They omit dispersion and surface reflections.
#' Use [lens_adapter_glass()] or [lens_adapter_glass_prism()] for a finite element with its own
#'   reflections. Use [lens_adapter_anamorphic()] for the surface-traced cylindrical converter with
#' optional ghosts, or [lens_adapter_split()] for a powered half-plane.
#' @examples
#' # Cover a 20 mm band with +0.5 D for two focus distances in one shot.
#' band = lens_adapter_strip(power = 0.5, width = 20, distance = 150)
#' # Angle a three-facet prism to rotate the pattern of repeated highlights.
#' prism = lens_adapter_prism(facets = 3, deviation = 4, angle = 30)
#' @name lens_adapters
lens_adapter_closeup = function(power = 1, distance = 0) {
  make_front_optic("closeup", power = power, distance = distance)
}

#' @rdname lens_adapters
#' @md
#' @param angle Default `0`. Angle in degrees from image right toward up.
#'   It orients the powered meridian of a cylinder, the normal to a strip,
#'   or the outward radial direction of the first prism facet.
#' @export
lens_adapter_cylinder = function(power = 1, angle = 0, distance = 0) {
  make_front_optic(
    "cylinder",
    power = power,
    angle = angle,
    distance = distance
  )
}

#' @rdname lens_adapters
#' @md
#' @param width Default `20`. Full width of the powered strip in millimetres.
#' @param offset Default `0`. Shift the strip's centre in millimetres along
#'   the direction specified by `angle`.
#' @export
lens_adapter_strip = function(
  power = 1,
  width = 20,
  angle = 0,
  offset = 0,
  distance = 0
) {
  make_front_optic(
    "strip",
    power = power,
    size = width,
    angle = angle,
    offset = offset,
    distance = distance
  )
}

#' @rdname lens_adapters
#' @md
#' @param diameter Default `25`. Diameter of the clear central hole in millimetres.
#' @export
lens_adapter_halo = function(power = 1, diameter = 25, distance = 0) {
  make_front_optic("halo", power = power, size = diameter, distance = distance)
}

#' @rdname lens_adapters
#' @md
#' @param magnification Default `0.7`. Angular magnification. Below one widens the
#'   view, above one narrows it, and one preserves the bare view.
#' @export
lens_adapter_afocal = function(magnification = 0.7, distance = 0) {
  make_front_optic("afocal", magnification = magnification, distance = distance)
}

#' @rdname lens_adapters
#' @md
#' @param facets Default `3L`. Number of wedge sectors, an integer from 2 to 32.
#' @param deviation Default `3`. On-axis deflection in degrees per facet, from
#'   zero up to but excluding 90. Small angles suit the thin-prism approximation.
#' @export
lens_adapter_prism = function(
  facets = 3L,
  deviation = 3,
  angle = 0,
  distance = 0
) {
  make_front_optic(
    "prism",
    facets = facets,
    deviation = deviation,
    angle = angle,
    distance = distance
  )
}

#' @param type Name of the paraxial transfer.
#' @param power Default `0`. Diopter power.
#' @param angle Default `0`. Orientation in degrees.
#' @param offset Default `0`. Lateral shift in millimetres.
#' @param size Default `1`. Strip width or clear diameter in millimetres.
#' @param distance Default `0`. Clearance in millimetres.
#' @param magnification Default `1`. Afocal converter magnification.
#' @param deviation Default `0`. On-axis prism deflection in degrees.
#' @param facets Default `2L`. Number of prism sectors.
#' @return A validated front attachment.
#' @keywords internal
#' @noRd
make_front_optic = function(
  type,
  power = 0,
  angle = 0,
  offset = 0,
  size = 1,
  distance = 0,
  magnification = 1,
  deviation = 0,
  facets = 2L
) {
  # Values 0 and 1 in the native FrontKind enum designate bare and split.
  kind = match(
    type,
    c("closeup", "cylinder", "strip", "halo", "afocal", "prism")
  ) +
    1L
  settings = list(
    kind = kind,
    power = power,
    angle = angle,
    offset = offset,
    size = size,
    distance = distance,
    magnification = magnification,
    deviation = deviation,
    facets = facets
  )
  if (
    !all(vapply(
      settings,
      function(x) is.numeric(x) && length(x) == 1L && is.finite(x),
      logical(1)
    ))
  ) {
    stop(
      "Front attachment settings must be finite numeric scalars.",
      call. = FALSE
    )
  }
  optic = vapply(settings, as.numeric, numeric(1))
  optic["angle"] = optic["angle"] %% 360
  validate_front_optic(optic)
  structure(list(front_optic = optic), class = "rayrender_lens_adapter")
}

#' @param optic Named numeric settings from an attachment or saved lens.
#' @return Invisibly returns NULL for a valid native descriptor.
#' @keywords internal
#' @noRd
validate_front_optic = function(optic) {
  if (
    !is.numeric(optic) ||
      !identical(
        names(optic),
        c(
          "kind",
          "power",
          "angle",
          "offset",
          "size",
          "distance",
          "magnification",
          "deviation",
          "facets"
        )
      ) ||
      any(!is.finite(optic)) ||
      !(optic["kind"] %in% 2:7) ||
      optic["power"] < 0 ||
      optic["size"] <= 0 ||
      optic["distance"] < 0 ||
      optic["magnification"] <= 0 ||
      optic["deviation"] < 0 ||
      optic["deviation"] >= 90 ||
      !(optic["facets"] %in% 2:32)
  ) {
    stop(
      "Invalid front optic: check power, dimensions, magnification, prism deviation and facet count.",
      call. = FALSE
    )
  }
  invisible(NULL)
}
