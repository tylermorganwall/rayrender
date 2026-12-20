#' List the built-in photographic lenses
#'
#' Choose a glass or analytic pupil model for [camera_lens()].
#' @md
#' @return A data frame with the lens ID, design name, nominal focal length,
#'   example film diagonal, full-open stop diameter (all lengths in mm), and
#'   source file relative to the package's `extdata` directory, model, family,
#'   visual description, reference and full-open f-number of the objective.
#'   For glass this f-number uses the paraxial entrance pupil at infinity.
#'   The physical stop diameter can differ from the entrance pupil diameter.
#'   All IDs work directly as
#'   `camera_description_file`. Set the aperture shape on any catalog model
#'   with [lens_pupil()] or enable reflections on glass with [lens_ghosts()]. Mount a
#'   front attachment with the `adapter` argument of [camera_lens()].
#' @export
#' @details The catalog, prescriptions, fitted profiles and pupil models are
#'   installed together under `extdata/lenses`. See
#'   `vignette("lens-adapters", package = "rayrender")` for a portrait
#'   and optical diagram for each lens. For the illustrated bokeh, supply the catalog
#'   `film_size` to [render_scene()]. The opening defaults to the lens setting.
#'   Supply `f_number` to stop down. Raw prescription paths in the `file`
#'   column retain surface tracing when passed as explicit file paths.
#'   The reflex model has a fixed central obstruction.
#' @examples
#' # Find the stop diameter for a wide-open portrait with the fast normal lens.
#' subset(camera_lenses_available(), lens == "fast-normal")
#' # Compare the source prescriptions and visual references for the swirl presets.
#' subset(camera_lenses_available(), family == "Swirl", c(lens, look, reference))
#' # Locate the original Petzval prescription for surface tracing.
#' catalog = camera_lenses_available()
#' system.file("extdata", catalog$file[catalog$lens == "petzval"], package = "rayrender")
camera_lenses_available = function() {
  path = system.file(
    "extdata",
    "lenses",
    "catalog.csv",
    package = "rayrender",
    mustWork = TRUE
  )
  utils::read.csv(path, stringsAsFactors = FALSE)
}
