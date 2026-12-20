#' Mount an anamorphic front converter
#'
#' Add a cylindrical front attachment to a glass lens with [camera_lens()].
#' It squeezes the direct image and contributes four glass surfaces to any
#' enabled internal reflections. The renderer desqueezes the output.
#' @md
#' @param orientation Default `"horizontal"`. Direction of optical squeeze.
#'   Use `"vertical"` to rotate the same converter by 90 degrees. To show
#'   the full gate, multiply the sensor aspect ratio by the squeeze for horizontal
#'   squeeze or divide it by the squeeze for vertical squeeze.
#' @param squeeze Default `1.5`. Nominal optical squeeze factor greater than one
#'   and at most three. Changes cylinder power and spacing together.
#' @return A front attachment for the `adapter` argument of [camera_lens()].
#' @export
#' @details Set `focal_distance` to the subject distance in scene units.
#'   The camera traces rays from an on-axis point at this distance through the
#'   open pupil. It moves the front cylinder and adjusts film spacing together
#'   to minimize the RMS spot radius after desqueeze. It repeats this
#'   adjustment when focus or aperture changes, including a left click in the
#'   interactive preview. The field of view and effective squeeze can change
#'   slightly during a focus pull.
#'
#'   Other attachments retain their optical effects. For example, a split
#'   diopter still changes focus on its covered half. Residual blur depends
#'   on the lens, aperture, field position and available cylinder travel.
#' @examplesIf interactive()
#' # Rotate the converter for vertical squeeze while keeping the sensor fixed.
#' portrait = camera_lens("petzval", adapter = lens_adapter_anamorphic("vertical"))
lens_adapter_anamorphic = function(orientation = "horizontal", squeeze = 1.5) {
  if (
    !is.numeric(squeeze) ||
      length(squeeze) != 1 ||
      !is.finite(squeeze) ||
      squeeze <= 1 ||
      squeeze > 3
  ) {
    stop("Use a squeeze above 1 and at most 3.", call. = FALSE)
  }
  orientations = c("horizontal", "vertical")
  axis = match(match.arg(orientation, orientations), orientations)
  adapter = list(adapter_axis = axis)
  if (squeeze != 1.5) {
    adapter$adapter_squeeze = as.numeric(squeeze)
  }
  structure(adapter, class = "rayrender_lens_adapter")
}
