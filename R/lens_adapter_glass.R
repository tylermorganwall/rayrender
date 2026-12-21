#' Mount a prescribed glass singlet or faceted prism
#'
#' Mount a finite glass element on a glass lens with [camera_lens()]. Both
#' camera rays and ghost rays cross its surfaces. With `ghosts = TRUE`, the
#' renderer includes pairs of reflections within the attachment, within the
#' objective, and between them.
#' @md
#' @param front_radius Default `250`. Signed radius in mm of the scene-facing
#'   surface. Positive radii have their centre of curvature toward the sensor.
#'   Use `Inf` for a plane. The default singlet has approximately +2 diopters.
#' @param back_radius Default `Inf`. Signed radius in mm of the sensor-facing
#'   surface, with the same sign convention.
#' @param thickness Default `8`. Axial glass thickness in mm between the vertices.
#' @param diameter Default `50`. Clear diameter of both surfaces in mm.
#' @param ior Default `1.5`. Refractive index of the glass in air.
#' @param distance Default `8`. Air gap in mm from the back vertex to the
#'   objective's front vertex. All lengths scale with the objective's `camera_scale`.
#' @return A front attachment for [camera_lens()].
#' @export
#' @details `lens_adapter_glass()` models a spherical singlet or a plane-parallel
#'   window. `lens_adapter_glass_prism()` models a convex faceted entrance surface and a plane
#'   exit surface. Both clip rays at the clear aperture, refract rays according
#'   to Snell's law, and use per-surface Fresnel reflectance for ghost paths.
#'   The prism uses exact ghost tracing because its facet ridges change the
#'   surface normal discontinuously. The singlet uses the selected ghost method.
#' @examples
#' # A plane-parallel protective window can add reflections even at zero power.
#' window = lens_adapter_glass(front_radius = Inf)
#' # Each wedge face tilts eight degrees relative to the rear plane.
#' prism = lens_adapter_glass_prism(facets = 3, face_angle = 8)
lens_adapter_glass = function(
  front_radius = 250,
  back_radius = Inf,
  thickness = 8,
  diameter = 50,
  ior = 1.5,
  distance = 8
) {
  make_glass_adapter(
    front_radius,
    back_radius,
    thickness,
    diameter,
    ior,
    distance,
    0,
    0,
    0
  )
}

#' @rdname lens_adapter_glass
#' @md
#' @param facets Default `3L`. Number of equal entrance facets, from 2 to 32.
#' @param face_angle Default `8`. Tilt of each entrance facet in degrees relative
#'   to the rear plane. A zero angle gives a plane-parallel window.
#' @param angle Default `0`. Rotation of the first facet in degrees from image
#'   right toward up.
#' @export
lens_adapter_glass_prism = function(
  facets = 3L,
  face_angle = 8,
  angle = 0,
  thickness = 8,
  diameter = 50,
  ior = 1.5,
  distance = 8
) {
  if (!is.numeric(facets) || length(facets) != 1L || !(facets %in% 2:32)) {
    stop("Use 2 to 32 prism facets.", call. = FALSE)
  }
  make_glass_adapter(
    Inf,
    Inf,
    thickness,
    diameter,
    ior,
    distance,
    facets,
    face_angle,
    angle
  )
}

#' @param front_radius,back_radius Signed radii in mm, or infinity for planes.
#' @param thickness,diameter,distance Axial thickness, clear diameter and air gap in mm.
#' @param ior Glass refractive index.
#' @param facets,face_angle,angle Count, tilt and rotation of prism facets.
#' @return A validated two-surface attachment.
#' @keywords internal
#' @noRd
make_glass_adapter = function(
  front_radius,
  back_radius,
  thickness,
  diameter,
  ior,
  distance,
  facets,
  face_angle,
  angle
) {
  args = list(
    front = front_radius,
    back = back_radius,
    thickness = thickness,
    gap = distance,
    diameter = diameter,
    ior = ior,
    facets = facets,
    face_angle = face_angle,
    angle = angle
  )
  if (
    !all(vapply(
      args,
      function(x) is.numeric(x) && length(x) == 1L && !is.na(x),
      logical(1)
    ))
  ) {
    stop("Glass adapter settings must be numeric scalars.", call. = FALSE)
  }
  glass = vapply(args, as.numeric, numeric(1))
  glass[1:2] = ifelse(is.infinite(glass[1:2]), 0, glass[1:2])
  glass["angle"] = glass["angle"] %% 360
  validate_glass_adapter(glass)
  structure(list(front_glass = glass), class = "rayrender_lens_adapter")
}

#' @param glass Saved glass attachment settings in scene-to-sensor order.
#' @return Invisibly returns NULL for nonintersecting surfaces with a valid aperture.
#' @keywords internal
#' @noRd
validate_glass_adapter = function(glass) {
  if (
    !is.numeric(glass) ||
      !identical(
        names(glass),
        c(
          "front",
          "back",
          "thickness",
          "gap",
          "diameter",
          "ior",
          "facets",
          "face_angle",
          "angle"
        )
      ) ||
      any(!is.finite(glass)) ||
      glass["diameter"] <= 0 ||
      glass["thickness"] <= 0 ||
      glass["gap"] < 0 ||
      glass["ior"] <= 1 ||
      !(glass["facets"] %in% c(0, 2:32)) ||
      glass["face_angle"] < 0 ||
      glass["face_angle"] >= 90 ||
      any(glass[1:2] != 0 & abs(glass[1:2]) <= glass["diameter"] / 2) ||
      (glass["facets"] > 0 && any(glass[1:2] != 0))
  ) {
    stop("Invalid glass adapter geometry or refractive index.", call. = FALSE)
  }
  rim = glass["diameter"] / 2
  front = if (glass["facets"]) {
    rim * tan(glass["face_angle"] * pi / 180)
  } else {
    lens_surface_sag(glass["front"], rim)
  }
  if (front >= glass["thickness"] + lens_surface_sag(glass["back"], rim)) {
    stop(
      "The glass surfaces intersect inside the clear aperture.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' @param radius Signed curvature radius in mm, zero for a plane.
#' @param height Distance from the axis in mm.
#' @return Axial displacement from the vertex in mm.
#' @keywords internal
#' @noRd
lens_surface_sag = function(radius, height) {
  if (radius == 0) {
    return(0)
  }
  height^2 / (radius + sign(radius) * sqrt(max(0, radius^2 - height^2)))
}
