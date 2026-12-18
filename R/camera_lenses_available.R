#' List the built-in photographic lenses
#'
#' Choose a glass or analytic pupil model for [camera_lens()].
#' @md
#' @return A data frame with the lens ID, design name, nominal focal length,
#'   example film diagonal, full-open stop diameter (all lengths in mm), and
#'   source file relative to the package's `extdata` directory, model, family,
#'   visual description and reference. Creative IDs work directly as
#'   `camera_description_file`. Set the aperture shape on any catalog model
#'   with [lens_pupil()] or enable reflections on glass with [lens_ghosts()]. Mount a
#'   front attachment with the `adapter` argument of [camera_lens()].
#' @export
#' @details The `petzval-portrait` folder under the installed package's
#'   `extdata` directory contains the rendered lens gallery and the
#'   `lens-gallery.R` script that recreates it. The gallery records each
#'   shot's focus distance, film size, stop diameter and exposure. The
#'   `creative-gallery.R` script renders the creative catalog, including the
#'   split-field Petzval. The `bokeh-chart.R` script isolates the highlights
#'   for each analytic pupil. For the illustrated bokeh, supply the catalog
#'   `aperture` and `film_size` to [render_scene()].
#'   The reflex model has a fixed central obstruction. Open `focus-pulls.mp4`
#'   in the same folder for a four-up comparison of every lens. Run
#'   `focus-pulls.R` to render individual MP4s and a synchronized player.
#'   The script uses FFmpeg to encode the clips.
#' @examples
#' # Find the stop diameter for a wide-open portrait with the fast normal lens.
#' subset(camera_lenses_available(), lens == "fast-normal")
#' # Compare the source prescriptions and visual references for the swirl presets.
#' subset(camera_lenses_available(), family == "Swirl", c(lens, look, reference))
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
