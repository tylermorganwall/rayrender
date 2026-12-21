#' Mount a 1.5x anamorphic front converter
#'
#' Add a cylindrical front attachment to a glass lens with [camera_lens()].
#' It squeezes the direct image and contributes four glass surfaces to any
#' enabled internal reflections. The renderer desqueezes the output.
#' @md
#' @param orientation Default `"horizontal"`. Direction of optical squeeze.
#'   Use `"vertical"` to rotate the same converter by 90 degrees. To show
#'   the full gate, multiply the sensor aspect ratio by 1.5 for horizontal
#'   squeeze or divide it by 1.5 for vertical squeeze.
#' @return A front attachment for the `adapter` argument of [camera_lens()].
#' @export
#' @examplesIf interactive()
#' # Rotate the converter for vertical squeeze while keeping the sensor fixed.
#' portrait = camera_lens("petzval", adapter = lens_adapter_anamorphic("vertical"))
lens_adapter_anamorphic = function(orientation = "horizontal") {
  orientations = c("horizontal", "vertical")
  axis = match(match.arg(orientation, orientations), orientations)
  structure(list(adapter_axis = axis), class = "rayrender_lens_adapter")
}
