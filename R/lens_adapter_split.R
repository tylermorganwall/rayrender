#' Focus near and far subjects with a split-field diopter
#'
#' Describe an ideal thin half-lens for the `adapter` of [camera_lens()]. Set the main
#' camera's focus on the far subject. Rays crossing the glass half focus closer.
#' Near the cut edge, rays from one pixel can pass through both halves and
#' produce the soft transition seen in split-field cinematography.
#' @md
#' @param power Default `1`. Added optical power in diopters (inverse metres).
#'   Zero disables the effect. For desired distances measured from the filter,
#'   use approximately `1 / near - 1 / far`.
#' @param angle Default `0`. Direction of the covered half in degrees in the
#'   unmirrored image. Zero points right, 90 points up, and 180 points left.
#' @param offset Default `0`. Slide the cut edge and the filter's optical centre
#'   in mm along the covered direction. Positive values reduce coverage.
#' @param distance Default `50`. Clearance in mm in front of the main lens.
#'   Moving the filter forward generally narrows the transition on screen.
#' @return A front attachment for the `adapter` argument of [camera_lens()].
#' @export
#' @details Filter power, offset and clearance are physical values after the
#'   main lens's `camera_scale` is applied. The model uses an ideal thin lens
#'   of unlimited outer diameter with a straight cut and unit transmission.
#'   Both glass and analytic pupil lenses support the diopter for direct imaging.
#'   With a glass objective and `ghosts = TRUE`, incident rays also pass through
#'   the appropriate half of the attachment on their way to the reflecting surfaces.
#' @examplesIf interactive()
#' # Put the covered side on the right. Focus the main camera at about 6 m.
#' split = camera_lens("petzval", film_size = 55,
#'                         adapter = lens_adapter_split(power = 1/2 - 1/6))
#' render_scene(sphere(), camera_description_file = split, film_size = 55,
#'              aperture = 19.7, focal_distance = 6, lookfrom = c(0, 0, 6))
lens_adapter_split = function(
  power = 1,
  angle = 0,
  offset = 0,
  distance = 50
) {
  controls = list(power, angle, offset, distance)
  if (
    !all(vapply(
      controls,
      function(x) is.numeric(x) && length(x) == 1L && is.finite(x),
      logical(1)
    )) ||
      power < 0 ||
      distance < 0
  ) {
    stop(
      "Supply finite scalar filter settings with nonnegative power and distance.",
      call. = FALSE
    )
  }
  settings = c(
    power = unname(power),
    angle = unname(angle) %% 360,
    offset = unname(offset),
    distance = unname(distance)
  )
  structure(list(split_diopter = settings), class = "rayrender_lens_adapter")
}
