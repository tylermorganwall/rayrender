#' Default Animation Plot Behavior
#'
#' @keywords internal
animation_default_plot_scene = function(
  plot_scene,
  plot_scene_supplied,
  filename_supplied,
  preview
) {
  if (
    !isTRUE(plot_scene_supplied) &&
      !isTRUE(filename_supplied) &&
      isTRUE(preview)
  ) {
    return(FALSE)
  }
  plot_scene
}

#' Render Animation
#'
#' Takes the scene description and renders an image, either to the device or to a filename.
#'
#' @param scene Tibble of object locations and properties.
#' @param camera_motion Default `NULL`. Data frame of camera motion vectors, calculated with `generate_camera_motion()`. If `NULL`, the camera is resolved from the scene.
#' @param start_frame Default `1`. Frame to start the animation.
#' @param end_frame Default `NA`. By default, this is set to `nrow(camera_motion)`, the full number of frames.
#' @param width Default `400`. Width of the render, in pixels.
#' @param height Default `400`. Height of the render, in pixels.
#' @param preview Default `interactive()`. Whether to display a realtime progressive preview of the render. Press ESC to cancel the render.
#' @param denoise Default `TRUE`. Whether to de-noise the final image and preview images. Note, this requires
#' the free Intel Open Image Denoise (OIDN) library be installed on your system. Pre-compiled binaries can be installed from
#' ppenimagedenoise.org, as well as . Linking during rayrender installation is done by defining the environment variable
#' OIDN_PATH (set it in the .Renviron file by calling `usethis::edit_r_environ()`) to the top-level directory for OIDN (the directory containing the "lib", "bin", and "include"
#' directories) and re-installing this package from source.
#' @param samples Default `100`. The maximum number of samples for each pixel. If this is a length-2
#' vector and the `sample_method` is `stratified`, this will control the number of strata in each dimension.
#' The total number of samples in this case will be the product of the two numbers.
#' @param camera_description_file Default `NA`. A photographic lens ID from \code{\link{camera_lenses_available}},
#' a lens description file, or a profile from \code{\link{camera_lens}}
#' (including optional reflections). Glass IDs use a polynomial profile fitted
#' once per session. Pass the original four-column file path for direct
#' surface tracing. Explicit camera arguments replace individual settings
#' on a stored camera and retain the remaining pose and lens settings.
#' @param camera_scale Default `1`. Amount to scale the camera up or down in size. Use this rather than scaling a
#' scene.
#' @param iso Default `100`. ISO sensitivity. Doubling this value doubles linear exposure.
#' @param film_size Default `22`, in `mm` (scene units in `m`. Size of the film if using a realistic camera, otherwise
#' ignored.
#' @param min_variance Default `0`. Minimum acceptable variance for a block of pixels for the
#' adaptive sampler. Smaller numbers give higher quality images, at the expense of longer rendering times.
#' If this is set to zero, the adaptive sampler will be turned off and the renderer
#' will use the maximum number of samples everywhere.
#' @param min_adaptive_size Default `8`. Width of the minimum block size in the adaptive sampler.
#' @param sample_method Default `sobol`. The type of sampling method used to generate
#' random numbers. The other options are `random` (worst quality but simple),
#' `stratified` (only implemented for completion),
#' and `sobol_blue` (best option for sample counts below 256).
#' @param ambient_occlusion Default `FALSE`. If `TRUE`, the animation will be rendered with the ambient
#' occlusion renderer. This uses the background color specified in `backgroundhigh`
#' @param sample_dist Default `10`. Ambient occlusion sampling distance.
#' @param keep_colors Default `FALSE`. Whether to keep the diffuse material colors.
#' @param max_depth Default `50`. Maximum number of bounces a ray can make in a scene.
#' @param roulette_active_depth Default `10`. Number of ray bounces until a ray can stop bouncing via
#' Russian roulette.
#' @param ambient_light Default `FALSE`, unless there are no emitting objects in the scene.
#' If `TRUE`, the background will be a gradient varying from `backgroundhigh` directly up (+y) to
#' `backgroundlow` directly down (-y).
#' @param clamp_value Default `Inf`. If a bright light or a reflective material is in the scene, occasionally
#' there will be bright spots that will not go away even with a large number of samples. These
#' can be removed (at the cost of slightly darkening the image) by setting this to a small number greater than 1.
#' @param filename Default `NA`. If present, the renderer will write to the filename instead
#' of the current device.
#' @param backgroundhigh Default `#ffffff`. The "high" color in the background gradient. Can be either
#' a hexadecimal code, or a numeric rgb vector listing three intensities between `0` and `1`.
#' @param backgroundlow Default `#ffffff`. The "low" color in the background gradient. Can be either
#' a hexadecimal code, or a numeric rgb vector listing three intensities between `0` and `1`.
#' @param shutteropen Default `0`. Time at which the shutter is open. Only affects moving objects.
#' @param shutterclose Default `1`. Time at which the shutter is open. Only affects moving objects.
#' @param camera_motion_blur Default `FALSE`. Whether to blur camera movement over the shutter interval.
#' @param f_number Default `NULL`. Working f-number for a photographic lens,
#'   measured at infinity before front attachments. Use either this or
#'   `aperture`. A lower value requires a wider entrance pupil.
#' @param focal_length Default `NULL`. Focal length in mm. The zoom ID moves
#'   its lens groups. Other glass designs scale uniformly. A motion track
#'   accepts one value per row for focal length, f-number and ISO.
#' @param aperture Default `NULL`. Override the motion's aperture, in mm for a lens.
#' @param camera_flip_x Default `FALSE`. Mirror the camera horizontally.
#' @param shutter_speed Default `NULL`. Override the fraction of frame motion
#'   sampled by a legacy shutter using its reciprocal.
#' @param focal_distance Default `NULL`, automatically set to the `lookfrom-lookat` distance unless
#' otherwise specified.
#' @param ortho_dimensions Default `c(1,1)`. Width and height of the orthographic camera. Will only be used if `fov = 0`.
#' @param tonemap Default `raw`, no tonemapping. See `rayimage::render_tonemap()` for options.
#' @param bloom Default `TRUE`. Apply an exponential glow to bright pixels before
#'   tone mapping. Use `FALSE` to disable glow, a positive number to adjust its
#'   strength, or a matrix to supply a custom kernel.
#' @param environment_light Default `NULL`. An image to be used for the background for rays that escape
#' the scene. Supports EXR, HDR, PNG, and JPEG images. Scene lights added with
#' \code{\link{add_infinite_light}()} are included in every frame, together with this image.
#' @param rotate_env Default `0`. The number of degrees to rotate all infinite lights around the scene,
#' in addition to their individual rotations.
#' @param intensity_env Default `1`. The amount to increase the intensity of the environment lighting. Useful
#' if using a LDR (JPEG or PNG) image as an environment map.
#' @param debug_channel Default `none`. If `depth`, function will return a depth map of rays into the scene
#' instead of an image. If `normals`, function will return an image of scene normals, mapped from 0 to 1.
#' If `uv`, function will return an image of the uv coords. If `variance`, function will return an image
#' showing the number of samples needed to take for each block to converge. If `dpdu` or `dpdv`, function will return
#' an image showing the differential `u` and `u` coordinates. If `color`, function will return the raw albedo
#' values (with white for `metal` and `dielectric` materials). If `preview`, an image rendered with `render_preview()`
#' will be returned. Can set to `ao` to render an animation with the ambient occlusion renderer.
#' @param plot_scene Default `TRUE`. Whether to plot the rendered scene. If
#' `preview = TRUE` and `filename` is omitted, this defaults to `FALSE` so the
#' animation runs through the preview window.
#' @param parallel Default `TRUE`. Use multiple CPU workers for rendering,
#'   including lens ghosts. Set the worker count with `options(cores = 8)`.
#'   If unset, rayrender uses `getOption("Ncpus")` or the detected core count.
#'   `FALSE` limits CPU rendering to one worker. Use `integrator_type = "nee"`
#'   to select the CPU even when Metal is available.
#' @param bvh_type Default `"sah"`, "surface area heuristic". Method of building the bounding volume
#' hierarchy. Options are `"sah"`, `"equal"`, `"hlbvh"` (parallel CPU construction)
#' and `"metal"` (Metal GPU construction, CPU traversal). See [render_scene()] for
#' availability, construction/traversal tradeoffs, and core-limit behavior.
#' @param progress Default `TRUE` if interactive session, `FALSE` otherwise.
#' @param preview_light_direction Default `c(0,-1,0)`. Vector specifying the orientation for the global light using for phong shading.
#' @param preview_exponent Default `6`. Phong exponent.
#' @param verbose Default `FALSE`. Prints information and timing information about scene
#' construction and raytracing progress.
#' @param sample_dist Default `10`. Sample distance if `debug_channel = "ao"`.
#' @param transparent_background Default `FALSE`. If `TRUE`, any initial camera rays that escape the scene
#' will be marked as transparent in the final image. If for a pixel some rays escape and others hit a surface,
#' those pixels will be partially transparent.
#' @param integrator_type Default `"auto"`, selecting Metal when the package was built
#' with Metal support and a ray-tracing-capable device is available, otherwise CPU
#' `"nee"` (Next Event Estimation, with direct light sampling). Explicit choices
#' override automatic selection. Other options include `"rtiow"` (the algorithm
#' specified in the book "Raytracing in One Weekend", a basic form of path guiding)
#' and `"basic"` (basic pathtracing, for high sample reference renders and debugging only).
#' `"metal"` uses the experimental GPU wavefront integrator where supported; see
#' \code{\link{render_scene}()} for its feature coverage and CPU fallback behavior.
#' \code{nee} is selected automatically for scenes containing \code{\link{sky_light}()} or attached
#' media (including clouds and media inside instances), overriding \code{rtiow} or \code{basic}.
#' @param camera Default `NULL`. Scene-attached camera name, `"all"`, or a `ray_camera` object created with `camera()`.
#' @param times Default `NULL`. Finite output scene times in seconds, including
#'   nonmonotonic or repeated times. NULL preserves legacy timing. start_frame and
#'   end_frame select positions in this sequence; filenames use output indices.
#' @param fps Default `30`. Frame rate used to timestamp camera-motion rows as
#'   (index - 1) / fps when no explicit time column is present.
#' @param animation_motion_blur Default `c("full", "placement")`. With explicit
#'   time and animated models, "full" evaluates the complete scene, including
#'   skin and morph deformation, at one shared shutter time per image sample.
#'   Existing geometry and BVH topology are reused with tight bounds refits.
#'   The total ray budget remains `samples`; increase it for smoother blur.
#'   Adaptive stopping is disabled for these exposures, and denoising uses
#'   accumulated temporal features. "placement" freezes internal model poses at
#'   frame time while retaining outer placement and other scene motion blur.
#'   Zero-width exposures and legacy timing are unchanged. Diagnostic `debug`
#'   channels retain frame-frozen internal poses and report this when requested.
#' @param shutter_offsets Default `NULL`. Ordered exposure offsets in seconds.
#'   Nonzero intervals integrate motion using `animation_motion_blur`.
#'   Zero-width intervals sample time plus the given offset.
#'   With times, NULL freezes each requested scene time. Explicit legacy shutter
#'   controls conflict with times. Moving perspective, orthographic, and panoramic
#'   cameras sample authored keys within the exposure; projection changes are
#'   cuts at the next key. Physical cameras with fixed optics sample rigid
#'   motion per ray. For a changing focus, aperture, zoom or ISO the renderer
#'   splits the sample budget over up to eight timed optical configurations,
#'   builds the scene once per output frame and integrates linear radiance.
#'   Equal offsets take a snapshot at the requested time plus that offset.
#'   Physical lens cameras use unit exposure weighting with explicit times;
#'   offsets select poses and ISO controls brightness. Legacy weighting is unchanged.
#' @param return_frames Default `NULL`. Whether to retain rendered image arrays
#'   in the returned list. `NULL` retains frames only when they are not written
#'   to files. `TRUE` retains every image, including saved frames; memory then
#'   grows with frame count. `FALSE` releases every image after output.
#' @param async_write Default `TRUE`. Process and save file-output frames in one
#'   persistent background R worker while the next frame renders. At most one
#'   image is pending; all pending output finishes before this function returns.
#'   Worker errors and warnings are reported in the main R session. In-memory
#'   outputs and `return_frames = TRUE` use synchronous processing. Set `FALSE`
#'   to process all frames synchronously.
#' @param screen_text Default `NULL`. Screen-space labels created with `screen_text()`,
#'   or a list of label specifications. World anchors are projected for each frame;
#'   text size stays fixed in pixels and the specified occlusion mode is preserved.
#' @param screen_line Default `NULL`. Screen-space lines created with `screen_line()`,
#'   or a list of line specifications. Endpoints are projected for each frame;
#'   line width stays fixed in pixels and the specified occlusion mode is preserved.
#' @param texture_cache_mb Default `256`. Shared memory budget in MiB for
#'   \code{\link{texture_tiled}()} pages and their mapping table, from 1 to 16384.
#' @return Invisibly, a list of frame results. Retained frames are image arrays;
#'   otherwise each result is its filename, or `NA_character_` if no file was
#'   written. Per-frame diagnostic attributes are preserved on either result.
#'   Multiple cameras return a named list of camera results.
#' @export
#' @importFrom  grDevices col2rgb
#'
#' @details
#' With \code{integrator_type = "metal"}, frames in the same native animation batch
#' reuse the uploaded scene, acceleration structures, and GPU work buffers.
#' Skin and morph pose changes update the affected mesh buffers and refit
#' existing acceleration structures without rebuilding their topology.
#' Camera parameters update for each frame while image accumulation and sampling
#' restart independently. Resources are released when the batch finishes or is
#' interrupted. Changes that require new camera storage or replace a sky model
#' rebuild the Metal session. Separate \code{render_scene()} calls and camera batches
#' with incompatible metadata do not share a session.
#'
#' Returned Metal frames carry a \code{wavefront} attribute with \code{scene_reused},
#' \code{upload_seconds}, \code{sample_seconds}, and the other Metal diagnostics.
#' Reused frames with unchanged geometry report zero scene-upload time. Pose
#' changes report their update/refit time in \code{upload_seconds}; sampling time
#' remains per frame. \code{acceleration_builds} and \code{acceleration_refits}
#' count device acceleration operations in that frame's preparation, and
#' \code{geometry_bytes_updated} counts updated packed triangle bytes, excluding
#' auxiliary bounds and shading metadata. Repeated identical poses need no refit.
#'
#' Motion generated with \code{generate_camera_motion(closed = TRUE)} wraps its
#' last shutter interval toward the first frame when camera motion blur is enabled.
#' Open paths keep a stationary shutter endpoint at their final frame.
#'
#'@examplesIf interactive() || identical(Sys.getenv("IN_PKGDOWN"), "true")
#' #Create and animate flying through a scene on a simulated roller coaster
#' set.seed(3)
#' elliplist = list()
#' ellip_colors = rainbow(8)
#' for(i in 1:1200) {
#'   elliplist[[i]] = ellipsoid(x=10*runif(1)-5,y=10*runif(1)-5,z=10*runif(1)-5,
#'                              angle = 360*runif(3), a=0.1,b=0.05,c=0.1,
#'                              material=glossy(color=sample(ellip_colors,1)))
#' }
#' ellip_scene = do.call(rbind, elliplist)
#'
#' camera_pos = list(c(0,1,15),c(5,-5,5),c(-5,5,-5),c(0,1,-15))
#'
#' #Plot the camera path and render from above using the path object:
#' generate_ground(material=diffuse(checkercolor="grey20"),depth=-10) |>
#'   add_object(ellip_scene) |>
#'   add_object(sphere(y=50,radius=10,material=light(intensity=30))) |>
#'   add_object(path(camera_pos, material=diffuse(color="red"))) |>
#'   render_scene(lookfrom=c(0,20,0), width=800,height=800,samples=32,
#'                camera_up = c(0,0,1),
#'                fov=80)
#' #Side view
#' generate_ground(material=diffuse(checkercolor="grey20"),depth=-10) |>
#'   add_object(ellip_scene) |>
#'   add_object(sphere(y=50,radius=10,material=light(intensity=30))) |>
#'   add_object(path(camera_pos, material=diffuse(color="red"))) |>
#'   render_scene(lookfrom=c(20,0,0),width=800,height=800,samples=32,
#'                  fov=80)
#' #View from the start
#' generate_ground(material=diffuse(checkercolor="grey20"),depth=-10) |>
#'   add_object(ellip_scene) |>
#'   add_object(sphere(y=50,radius=10,material=light(intensity=30))) |>
#'   add_object(path(camera_pos, material=diffuse(color="red"))) |>
#'   render_scene(lookfrom=c(0,1.5,16),width=800,height=800,samples=32,
#'                  fov=80)
#' #Generate Camera movement, setting the lookat position to be same as camera position, but offset
#' #slightly in front. We'll render 12 frames, but you'd likely want more in a real animation.
#'
#' camera_motion =  generate_camera_motion(positions = camera_pos, lookats = camera_pos,
#'                                         offset_lookat = 1, fovs=80, frames=12,
#'                                         type="bezier")
#'
#' #This returns a data frame of individual camera positions, interpolated by cubic bezier curves.
#' camera_motion
#'
#' #Pass NA filename to plot to the device. We'll keep the path and offset it slightly to see
#' #where we're going. This results in a "roller coaster" effect.
#' generate_ground(material=diffuse(checkercolor="grey20"),depth=-10) |>
#'   add_object(ellip_scene) |>
#'   add_object(sphere(y=50,radius=10,material=light(intensity=30))) |>
#'   add_object(obj_model(r_obj(),x=10,y=-5,z=10,scale=7, angle=c(45,135,0),
#'                        material=dielectric(attenuation=c(1,1,0.3)))) |>
#'   add_object(pig(x=-7,y=10,z=-5,scale=1,angle=c(0,-45,80),emotion="angry")) |>
#'   add_object(pig(x=0,y=-0.25,z=-15,scale=1,angle=c(0,225,-22), order_rotation = c(3,2,1),
#'                  emotion="angry", spider=TRUE)) |>
#'   add_object(path(camera_pos, y=-0.2,material=diffuse(color="red"))) |>
#'   render_animation(camera_motion = camera_motion, samples=16,
#'                    sample_method="sobol_blue",
#'                    clamp_value=10, width=400, height=400)
#'
render_animation = function(
  scene,
  camera_motion = NULL,
  start_frame = 1,
  end_frame = NA,
  width = 400,
  height = 400,
  preview = interactive(),
  denoise = TRUE,
  camera_description_file = NA,
  camera_scale = 1,
  iso = 100,
  film_size = 22,
  samples = 100,
  min_variance = 0,
  min_adaptive_size = 8,
  sample_method = "sobol",
  ambient_occlusion = FALSE,
  keep_colors = FALSE,
  sample_dist = 10,
  max_depth = 50,
  roulette_active_depth = 10,
  ambient_light = FALSE,
  clamp_value = Inf,
  filename = NA,
  backgroundhigh = "#80b4ff",
  backgroundlow = "#ffffff",
  shutteropen = 0.0,
  shutterclose = 1.0,
  camera_motion_blur = FALSE,
  focal_distance = NULL,
  ortho_dimensions = c(1, 1),
  tonemap = "raw",
  bloom = TRUE,
  parallel = TRUE,
  bvh_type = "sah",
  environment_light = NULL,
  rotate_env = 0,
  intensity_env = 1,
  debug_channel = "none",
  plot_scene = TRUE,
  progress = interactive(),
  verbose = FALSE,
  transparent_background = FALSE,
  preview_light_direction = c(0, -1, 0),
  preview_exponent = 6,
  integrator_type = "auto",
  camera = NULL,
  times = NULL,
  fps = 30,
  shutter_offsets = NULL,
  animation_motion_blur = c("full", "placement"),
  return_frames = NULL,
  async_write = TRUE,
  screen_text = NULL,
  screen_line = NULL,
  aperture = NULL,
  f_number = NULL,
  focal_length = NULL,
  camera_flip_x = FALSE,
  shutter_speed = NULL,
  texture_cache_mb = 256
) {
  if (!is.null(shutter_speed)) {
    validate_shutter_speed(shutter_speed)
  }
  if (
    !is.logical(camera_flip_x) ||
      length(camera_flip_x) != 1L ||
      is.na(camera_flip_x)
  ) {
    stop("camera_flip_x must be a single TRUE/FALSE value.")
  }
  saved_call = saved_scene_render_call(
    scene,
    names(as.list(match.call())[-1L]),
    environment(),
    render_animation
  )
  if (!is.null(saved_call)) {
    return(do.call(render_animation, saved_call))
  }
  texture_cache_mb = texture_cache_size(texture_cache_mb)
  animation_motion_blur = match.arg(animation_motion_blur)
  if (
    !is.logical(async_write) || length(async_write) != 1L || is.na(async_write)
  ) {
    stop("async_write must be a single TRUE/FALSE value.", call. = FALSE)
  }
  if (
    !is.null(return_frames) &&
      (!is.logical(return_frames) ||
        length(return_frames) != 1L ||
        is.na(return_frames))
  ) {
    stop(
      "return_frames must be NULL or a single TRUE/FALSE value.",
      call. = FALSE
    )
  }
  if (
    !is.null(times) &&
      (!is.numeric(times) || !length(times) || any(!is.finite(times)))
  ) {
    stop(
      "times must be a nonempty finite numeric vector of scene seconds.",
      call. = FALSE
    )
  }
  timing = resolve_scene_timing(
    if (is.null(times)) NULL else times[1],
    NULL,
    fps,
    shutter_offsets,
    !missing(shutteropen) ||
      !missing(shutterclose) ||
      !missing(camera_motion_blur) ||
      !is.null(shutter_speed)
  )
  if (!is.logical(camera_motion_blur) || length(camera_motion_blur) != 1) {
    stop("camera_motion_blur must be a single TRUE/FALSE value.")
  }
  if (ambient_occlusion) {
    debug_channel = "ao"
  }

  filename_supplied = !missing(filename)
  plot_scene_supplied = !missing(plot_scene)
  plot_scene = animation_default_plot_scene(
    plot_scene = plot_scene,
    plot_scene_supplied = plot_scene_supplied,
    filename_supplied = filename_supplied,
    preview = preview
  )
  metadata_supplied = c(
    camera_description_file = !missing(camera_description_file),
    camera_scale = !missing(camera_scale),
    iso = !missing(iso),
    film_size = !missing(film_size),
    shutteropen = !missing(shutteropen),
    shutterclose = !missing(shutterclose),
    camera_motion_blur = !missing(camera_motion_blur),
    camera_flip_x = !missing(camera_flip_x),
    shutter_speed = !is.null(shutter_speed),
    filename = filename_supplied
  )
  metadata_overrides = list(
    camera_description_file = camera_description_file,
    camera_scale = camera_scale,
    iso = iso,
    film_size = film_size,
    shutteropen = shutteropen,
    shutterclose = shutterclose,
    camera_motion_blur = camera_motion_blur,
    camera_flip_x = camera_flip_x,
    shutter_speed = shutter_speed,
    filename = filename
  )

  if (!missing(camera_motion) && !is.null(camera_motion)) {
    if (inherits(camera_motion, "ray_camera")) {
      cameras = list(apply_camera_overrides(
        camera_motion,
        overrides = metadata_overrides,
        supplied = metadata_supplied
      ))
    } else {
      cameras = list(camera(
        motion = camera_motion,
        filename = if (filename_supplied) filename else NA_character_,
        camera_description_file = camera_description_file,
        camera_scale = camera_scale,
        camera_flip_x = camera_flip_x,
        shutter_speed = if (is.null(shutter_speed)) 2 else shutter_speed,
        film_size = film_size,
        shutteropen = shutteropen,
        shutterclose = shutterclose,
        camera_motion_blur = camera_motion_blur
      ))
    }
  } else {
    scene_camera_available = length(ray_scene_cameras(scene)) > 0 ||
      (!missing(camera) && !is.null(camera))
    default_camera = render_scene_legacy_camera(
      scene = scene,
      supplied = rep(FALSE, 14),
      lookfrom = c(0, 1, -10),
      lookat = c(0, 0, 0),
      camera_up = c(0, 1, 0),
      fov = 20,
      aperture = NULL,
      focal_distance = NULL,
      ortho_dimensions = c(1, 1),
      filename = if (scene_camera_available) {
        NA_character_
      } else if (filename_supplied) {
        filename
      } else {
        NA_character_
      },
      camera_description_file = camera_description_file,
      camera_scale = camera_scale,
      iso = iso[1],
      film_size = film_size,
      shutteropen = shutteropen,
      shutterclose = shutterclose,
      camera_motion_blur = camera_motion_blur,
      message_cornell = FALSE
    )
    cameras = resolve_scene_camera(
      scene,
      camera = if (missing(camera)) NULL else camera,
      allow_all = TRUE,
      default_camera = default_camera
    )
    cameras = lapply(
      cameras,
      apply_camera_overrides,
      overrides = metadata_overrides,
      supplied = metadata_supplied
    )
  }

  cameras = lapply(
    cameras,
    override_camera_motion,
    values = list(
      ortho_dimensions = ortho_dimensions,
      focal_distance = focal_distance,
      aperture = aperture,
      f_number = f_number,
      focal_length = focal_length,
      iso = iso
    ),
    supplied = names(as.list(match.call())[-1L])
  )
  if (!is.null(times)) {
    cameras = lapply(
      cameras,
      camera_at_scene_times,
      times = times,
      fps = fps,
      shutter_offsets = timing$offsets
    )
  }
  cameras = lapply(cameras, resolve_camera_optics)
  if (length(cameras) > 1) {
    validate_camera_output_filenames(
      cameras,
      mode = "animation",
      start_frame = start_frame,
      end_frame = end_frame,
      filename_override = filename,
      filename_supplied = FALSE
    )
    if (camera_batch_metadata_compatible(cameras)) {
      return(render_camera_batch(
        texture_cache_mb = texture_cache_mb,
        animation_motion_blur = animation_motion_blur,
        return_frames = return_frames,
        async_write = async_write,
        screen_text = screen_text,
        screen_line = screen_line,
        scene = scene,
        cameras = cameras,
        mode = "animation",
        start_frame = start_frame,
        end_frame = end_frame,
        width = width,
        height = height,
        preview = preview,
        denoise = denoise,
        samples = samples,
        min_variance = min_variance,
        min_adaptive_size = min_adaptive_size,
        sample_method = sample_method,
        keep_colors = keep_colors,
        sample_dist = sample_dist,
        max_depth = max_depth,
        roulette_active_depth = roulette_active_depth,
        ambient_light = ambient_light,
        clamp_value = clamp_value,
        backgroundhigh = backgroundhigh,
        backgroundlow = backgroundlow,
        focal_distance = focal_distance,
        ortho_dimensions = ortho_dimensions,
        tonemap = tonemap,
        bloom = bloom,
        parallel = parallel,
        bvh_type = bvh_type,
        environment_light = environment_light,
        rotate_env = rotate_env,
        intensity_env = intensity_env,
        debug_channel = debug_channel,
        plot_scene = plot_scene,
        progress = progress,
        verbose = verbose,
        transparent_background = transparent_background,
        preview_light_direction = preview_light_direction,
        preview_exponent = preview_exponent,
        integrator_type = integrator_type
      ))
    }
    warning(
      "Rendering cameras one at a time because their camera metadata differs."
    )
    output = lapply(cameras, function(cam) {
      render_animation_camera(
        texture_cache_mb = texture_cache_mb,
        animation_motion_blur = animation_motion_blur,
        return_frames = return_frames,
        async_write = async_write,
        screen_text = screen_text,
        screen_line = screen_line,
        scene = scene,
        camera = cam,
        start_frame = start_frame,
        end_frame = end_frame,
        width = width,
        height = height,
        preview = preview,
        denoise = denoise,
        samples = samples,
        min_variance = min_variance,
        min_adaptive_size = min_adaptive_size,
        sample_method = sample_method,
        keep_colors = keep_colors,
        sample_dist = sample_dist,
        max_depth = max_depth,
        roulette_active_depth = roulette_active_depth,
        ambient_light = ambient_light,
        clamp_value = clamp_value,
        backgroundhigh = backgroundhigh,
        backgroundlow = backgroundlow,
        focal_distance = focal_distance,
        ortho_dimensions = ortho_dimensions,
        tonemap = tonemap,
        bloom = bloom,
        parallel = parallel,
        bvh_type = bvh_type,
        environment_light = environment_light,
        rotate_env = rotate_env,
        intensity_env = intensity_env,
        debug_channel = debug_channel,
        plot_scene = plot_scene,
        progress = progress,
        verbose = verbose,
        transparent_background = transparent_background,
        preview_light_direction = preview_light_direction,
        preview_exponent = preview_exponent,
        integrator_type = integrator_type
      )
    })
    names(output) = vapply(cameras, function(cam) cam$name, character(1))
    return(invisible(output))
  }

  render_animation_camera(
    texture_cache_mb = texture_cache_mb,
    animation_motion_blur = animation_motion_blur,
    return_frames = return_frames,
    async_write = async_write,
    screen_text = screen_text,
    screen_line = screen_line,
    scene = scene,
    camera = cameras[[1]],
    start_frame = start_frame,
    end_frame = end_frame,
    width = width,
    height = height,
    preview = preview,
    denoise = denoise,
    samples = samples,
    min_variance = min_variance,
    min_adaptive_size = min_adaptive_size,
    sample_method = sample_method,
    keep_colors = keep_colors,
    sample_dist = sample_dist,
    max_depth = max_depth,
    roulette_active_depth = roulette_active_depth,
    ambient_light = ambient_light,
    clamp_value = clamp_value,
    backgroundhigh = backgroundhigh,
    backgroundlow = backgroundlow,
    focal_distance = focal_distance,
    ortho_dimensions = ortho_dimensions,
    tonemap = tonemap,
    bloom = bloom,
    parallel = parallel,
    bvh_type = bvh_type,
    environment_light = environment_light,
    rotate_env = rotate_env,
    intensity_env = intensity_env,
    debug_channel = debug_channel,
    plot_scene = plot_scene,
    progress = progress,
    verbose = verbose,
    transparent_background = transparent_background,
    preview_light_direction = preview_light_direction,
    preview_exponent = preview_exponent,
    integrator_type = integrator_type
  )
}

#' @keywords internal
render_animation_camera = function(
  scene,
  camera,
  start_frame = 1,
  end_frame = NA,
  width = 400,
  height = 400,
  preview = interactive(),
  denoise = TRUE,
  samples = 100,
  min_variance = 0,
  min_adaptive_size = 8,
  sample_method = "sobol",
  keep_colors = FALSE,
  sample_dist = 10,
  max_depth = 50,
  roulette_active_depth = 10,
  ambient_light = FALSE,
  clamp_value = Inf,
  backgroundhigh = "#80b4ff",
  backgroundlow = "#ffffff",
  focal_distance = NULL,
  ortho_dimensions = c(1, 1),
  tonemap = "raw",
  bloom = TRUE,
  parallel = TRUE,
  bvh_type = "sah",
  environment_light = NULL,
  rotate_env = 0,
  intensity_env = 1,
  debug_channel = "none",
  plot_scene = TRUE,
  progress = interactive(),
  verbose = FALSE,
  transparent_background = FALSE,
  preview_light_direction = c(0, -1, 0),
  preview_exponent = 6,
  integrator_type = "auto",
  force_no_write = FALSE,
  animation_motion_blur = "full",
  return_frames = TRUE,
  async_write = FALSE,
  screen_text = NULL,
  screen_line = NULL,
  texture_cache_mb = 256
) {
  if (!inherits(camera, "ray_camera")) {
    stop("camera must inherit from class 'ray_camera'")
  }

  camera_motion = as.data.frame(camera$motion)
  frame_range = camera_frame_range(
    nrow(camera_motion),
    start_frame = start_frame,
    end_frame = end_frame
  )
  filename_info = camera_frame_filenames(
    if (isTRUE(force_no_write)) NA_character_ else camera$filename,
    nrow(camera_motion),
    seq_len(nrow(camera_motion))
  )
  write_file = filename_info$write_image && !isTRUE(force_no_write)
  filename_str = filename_info$filenames

  scene_list = prepare_scene_list(
    scene = scene,
    width = width,
    height = height,
    fov = 0,
    samples = samples,
    camera_description_file = camera$camera_description_file,
    camera_scale = camera$camera_scale,
    iso = camera$iso,
    film_size = camera$film_size,
    min_variance = min_variance,
    min_adaptive_size = min_adaptive_size,
    sample_method = sample_method,
    max_depth = max_depth,
    roulette_active_depth = roulette_active_depth,
    ambient_light = ambient_light,
    lookfrom = c(0, 1, 10),
    lookat = c(0, 0, 0),
    camera_up = c(0, 1, 0),
    aperture = 0,
    clamp_value = clamp_value,
    filename = if (write_file) filename_str[frame_range[1]] else NA,
    backgroundhigh = backgroundhigh,
    backgroundlow = backgroundlow,
    shutteropen = camera$shutteropen,
    shutterclose = camera$shutterclose,
    camera_motion_blur = camera$camera_motion_blur,
    shutter_speed = ray_camera_shutter_speed(camera),
    camera_flip_x = isTRUE(camera$camera_flip_x),
    focal_distance = focal_distance,
    ortho_dimensions = ortho_dimensions,
    tonemap = tonemap,
    bloom = bloom,
    parallel = parallel,
    bvh_type = bvh_type,
    environment_light = environment_light,
    rotate_env = -rotate_env,
    intensity_env = intensity_env,
    debug_channel = debug_channel,
    plot_scene = plot_scene,
    progress = progress,
    verbose = verbose,
    sample_dist = sample_dist,
    keep_colors = keep_colors,
    deferred_render = FALSE,
    integrator_type = integrator_type,
    denoise = denoise,
    scene_time = camera$scene_time
  )

  camera_info = scene_list$camera_info
  camera_info$shutter_offsets = camera$shutter_offsets
  if (!is.null(camera$frame_lenses)) {
    camera_info$frame_lenses = lapply(
      camera$frame_lenses,
      read_lens_prescription
    )
  }
  camera_info$authored_cameras = list(camera$authored_motion)
  camera_motion$track_index = rep(1L, nrow(camera_motion))
  scene_info = scene_list$scene_info
  render_info = prepare_animation_screen_overlays(
    scene_list$render_info,
    screen_text,
    screen_line
  )
  render_info$texture_cache_mb = texture_cache_mb
  render_info$animation_motion_blur = animation_motion_blur
  render_info["return_frames"] = list(return_frames)
  render_info$benchmark_timing = isTRUE(getOption(
    "rayrender.benchmark_timing"
  ))
  render_info$transparent_background = transparent_background
  processed_scene = scene_info$scene
  render_info$frame_seed = sample.int(.Machine$integer.max, 1)
  camera_motion$camera_motion_blur = isTRUE(camera$camera_motion_blur)
  camera_motion$camera_motion_blur_group = 1L

  camera_info$preview = preview
  camera_info$interactive = FALSE
  if (!is.na(camera$camera_description_file)) {
    camera_description_file = resolve_lens_file(camera$camera_description_file)
    if (file.exists(camera_description_file)) {
      camera_motion$fov = -1
    } else {
      warning(
        "Camera description file `",
        camera_description_file,
        "` not found. Ignoring."
      )
    }
  }

  #Animate Scene
  attr(camera_motion, "shutter_endpoints") = camera_shutter_endpoints(
    camera_motion
  )
  writer = animation_output_writer(
    async_write && write_file && !isTRUE(return_frames),
    verbose
  )
  on.exit(writer$close(), add = TRUE)
  if (isTRUE(camera$variable_exposure)) {
    frames = lapply(frame_range, function(i) {
      image = render_optical_exposure(
        camera,
        i,
        processed_scene,
        camera_info,
        scene_info,
        render_info
      )
      output = writer$process(
        image,
        render_info$debug_channel,
        filename_str[i],
        tonemap,
        bloom,
        transparent_background,
        write_file,
        plot_scene
      )
      if (isFALSE(return_frames) || (is.null(return_frames) && write_file)) {
        output = if (write_file) filename_str[i] else NA_character_
      }
      attr(output, "texture_cache") = attr(image, "texture_cache")
      attr(output, "wavefront") = attr(image, "wavefront")
      output
    })
    return(invisible(writer$finish(frames)))
  }
  rgb_mat = render_animation_rcpp(
    scene = processed_scene,
    camera_info = camera_info,
    scene_info = scene_info,
    render_info = render_info,
    camera_movement = camera_motion,
    start_frame = frame_range[1] - 1,
    end_frame = frame_range[length(frame_range)],
    filenames = filename_str,
    post_process_frame = writer$process,
    tonemap = tonemap,
    bloom = bloom,
    write_image = write_file,
    transparent_background = transparent_background
  )
  invisible(writer$finish(rgb_mat))
}

#' @keywords internal
render_camera_batch = function(
  scene,
  cameras,
  mode = "auto",
  start_frame = 1,
  end_frame = NA,
  width = 400,
  height = 400,
  preview = interactive(),
  denoise = TRUE,
  samples = 100,
  min_variance = 0,
  min_adaptive_size = 8,
  sample_method = "sobol",
  keep_colors = FALSE,
  sample_dist = 10,
  max_depth = 50,
  roulette_active_depth = 10,
  ambient_light = FALSE,
  clamp_value = Inf,
  backgroundhigh = "#80b4ff",
  backgroundlow = "#ffffff",
  focal_distance = NULL,
  ortho_dimensions = c(1, 1),
  tonemap = "raw",
  bloom = TRUE,
  parallel = TRUE,
  bvh_type = "sah",
  environment_light = NULL,
  rotate_env = 0,
  intensity_env = 1,
  debug_channel = "none",
  plot_scene = TRUE,
  progress = interactive(),
  verbose = FALSE,
  transparent_background = FALSE,
  preview_light_direction = c(0, -1, 0),
  preview_exponent = 6,
  integrator_type = "auto",
  force_no_write = FALSE,
  animation_motion_blur = "full",
  return_frames = TRUE,
  async_write = FALSE,
  screen_text = NULL,
  screen_line = NULL,
  texture_cache_mb = 256
) {
  if (!camera_batch_metadata_compatible(cameras)) {
    stop(
      "Cannot batch render cameras with different camera metadata. ",
      "camera_description_file, camera_scale, iso, film_size, ",
      "shutteropen, shutterclose, and shutter_speed must match."
    )
  }

  plan = camera_batch_plan(
    cameras,
    mode = mode,
    start_frame = start_frame,
    end_frame = end_frame,
    force_no_write = force_no_write
  )
  camera = cameras[[1]]
  camera_motion = plan$motion
  write_file = plan$write_image && !isTRUE(force_no_write)
  filename_str = plan$filenames
  first_filename = if (write_file) {
    filename_str[which(nzchar(filename_str))[1]]
  } else {
    NA_character_
  }

  scene_list = prepare_scene_list(
    scene = scene,
    width = width,
    height = height,
    fov = 0,
    samples = samples,
    camera_description_file = camera$camera_description_file,
    camera_scale = camera$camera_scale,
    iso = camera$iso,
    film_size = camera$film_size,
    min_variance = min_variance,
    min_adaptive_size = min_adaptive_size,
    sample_method = sample_method,
    max_depth = max_depth,
    roulette_active_depth = roulette_active_depth,
    ambient_light = ambient_light,
    lookfrom = c(0, 1, 10),
    lookat = c(0, 0, 0),
    camera_up = c(0, 1, 0),
    aperture = 0,
    clamp_value = clamp_value,
    filename = first_filename,
    backgroundhigh = backgroundhigh,
    backgroundlow = backgroundlow,
    shutteropen = camera$shutteropen,
    shutterclose = camera$shutterclose,
    camera_motion_blur = camera$camera_motion_blur,
    shutter_speed = ray_camera_shutter_speed(camera),
    camera_flip_x = isTRUE(camera$camera_flip_x),
    focal_distance = focal_distance,
    ortho_dimensions = ortho_dimensions,
    tonemap = tonemap,
    bloom = bloom,
    parallel = parallel,
    bvh_type = bvh_type,
    environment_light = environment_light,
    rotate_env = -rotate_env,
    intensity_env = intensity_env,
    debug_channel = debug_channel,
    plot_scene = plot_scene,
    progress = progress,
    verbose = verbose,
    sample_dist = sample_dist,
    keep_colors = keep_colors,
    deferred_render = FALSE,
    integrator_type = integrator_type,
    denoise = denoise,
    scene_time = camera$scene_time
  )

  camera_info = scene_list$camera_info
  camera_info$shutter_offsets = camera$shutter_offsets
  camera_info$authored_cameras = lapply(cameras, function(cam) {
    cam$authored_motion
  })
  camera_motion$track_index = plan$camera_index
  scene_info = scene_list$scene_info
  render_info = prepare_animation_screen_overlays(
    scene_list$render_info,
    screen_text,
    screen_line
  )
  render_info$texture_cache_mb = texture_cache_mb
  render_info$animation_motion_blur = animation_motion_blur
  render_info["return_frames"] = list(return_frames)
  render_info$benchmark_timing = isTRUE(getOption(
    "rayrender.benchmark_timing"
  ))
  render_info$transparent_background = transparent_background
  processed_scene = scene_info$scene
  render_info$frame_seed = sample.int(.Machine$integer.max, 1)
  camera_motion$camera_motion_blur = vapply(
    plan$camera_index,
    function(index) isTRUE(cameras[[index]]$camera_motion_blur),
    logical(1)
  )
  camera_motion$camera_motion_blur_group = plan$camera_index

  camera_info$preview = preview
  camera_info$interactive = FALSE
  if (!is.na(camera$camera_description_file)) {
    camera_description_file = resolve_lens_file(camera$camera_description_file)
    if (file.exists(camera_description_file)) {
      camera_motion$fov = -1
    } else {
      warning(
        "Camera description file `",
        camera_description_file,
        "` not found. Ignoring."
      )
    }
  }

  if (!is.na(camera$camera_description_file) && all(camera_motion$fov == -1)) {
    plan$shutter_endpoints[, "fov"] = -1
  }
  attr(camera_motion, "shutter_endpoints") = plan$shutter_endpoints
  writer = animation_output_writer(
    async_write && write_file && !isTRUE(return_frames),
    verbose
  )
  on.exit(writer$close(), add = TRUE)
  frame_outputs = render_animation_rcpp(
    scene = processed_scene,
    camera_info = camera_info,
    scene_info = scene_info,
    render_info = render_info,
    camera_movement = camera_motion,
    start_frame = 0,
    end_frame = nrow(camera_motion),
    filenames = filename_str,
    post_process_frame = writer$process,
    tonemap = tonemap,
    bloom = bloom,
    write_image = write_file,
    transparent_background = transparent_background
  )

  frame_outputs = writer$finish(frame_outputs)
  output = stats::setNames(vector("list", length(cameras)), plan$camera_names)
  for (i in seq_along(cameras)) {
    frame_indices = which(plan$camera_index == i)
    frame_indices = frame_indices[frame_indices <= length(frame_outputs)]
    if (length(frame_indices) == 0) {
      output[i] = list(NULL)
    } else if (length(frame_indices) == 1) {
      output[i] = list(frame_outputs[[frame_indices]])
    } else {
      output[i] = list(frame_outputs[frame_indices])
    }
  }

  invisible(output)
}

#' @param render_info Prepared renderer settings.
#' @param screen_text Screen-space label specifications, or NULL.
#' @param screen_line Screen-space line specifications, or NULL.
#' @return Renderer settings with reusable text rasters and line specifications.
#' @keywords internal
#' @noRd
prepare_animation_screen_overlays = function(
  render_info,
  screen_text,
  screen_line
) {
  # Native composition handles every occlusion mode, including unoccluded
  # overlays. This also keeps projection independent of output workers.
  render_info$screen_text_preview = prepare_screen_text_preview(screen_text)
  render_info$screen_line_preview = prepare_screen_line_preview(screen_line)
  render_info
}

#' @param enabled Whether file output should run in a background R session.
#' @param verbose Whether to report completion of outstanding image output.
#' @return Callbacks for processing frames, collecting results, and closing the worker.
#' @keywords internal
#' @noRd
animation_output_writer = function(enabled, verbose) {
  if (!enabled) {
    return(list(
      process = post_process_frame,
      finish = identity,
      close = function() invisible(NULL)
    ))
  }

  worker = NULL
  pending = NULL
  receipts = list()
  frame_index = 0L

  # Only one frame may be outstanding. Wait for its receipt before accepting
  # another image, so neither pixel arrays nor transport files can accumulate.
  # Conditions are replayed on the main R thread, including warn = 2 behavior.
  collect = function() {
    if (is.null(pending)) {
      return(invisible(NULL))
    }
    repeat {
      worker$poll_process(100)
      reply = worker$read()
      if (is.null(reply)) {
        next
      }
      if (!is.null(reply$error)) {
        stop(
          "Image output failed for '",
          pending$filename,
          "': ",
          conditionMessage(reply$error),
          call. = FALSE
        )
      }
      if (reply$code == 200L) {
        break
      }
      if (reply$code >= 500L) {
        stop(
          "Image output worker stopped while writing '",
          pending$filename,
          "': ",
          reply$message,
          call. = FALSE
        )
      }
    }
    receipt = reply$result
    receipts[[pending$index]] <<- receipt$output
    pending <<- NULL
    for (condition in receipt$conditions) {
      if (inherits(condition, "warning")) {
        warning(condition)
      } else {
        message(condition)
      }
    }
    invisible(NULL)
  }

  process = function(
    rgb_mat,
    debug_channel,
    filename,
    tonemap,
    bloom = TRUE,
    transparent_background = FALSE,
    write_file = TRUE,
    plot_scene = TRUE
  ) {
    collect()
    frame_index <<- frame_index + 1L
    args = list(
      rgb_mat = rgb_mat,
      debug_channel = debug_channel,
      filename = filename,
      tonemap = tonemap,
      bloom = bloom,
      transparent_background = transparent_background,
      write_file = write_file,
      plot_scene = plot_scene
    )
    # Mixed camera batches can contain in-memory outputs. These stay on the
    # main thread and preserve the ordinary array and graphics-device behavior.
    if (!write_file) {
      return(do.call(post_process_frame, args))
    }

    if (is.null(worker)) {
      worker <<- callr::r_session$new(
        options = callr::r_session_options(
          libpath = .libPaths(),
          user_profile = FALSE,
          system_profile = FALSE,
          supervise = TRUE
        )
      )
      worker$run(
        function(directory) {
          setwd(directory)
          options(cores = 1L, warn = 0)
          loadNamespace("rayrender")
          NULL
        },
        list(directory = getwd())
      )
    }
    # Pass pixels and output settings only, never the scene or a renderer closure.
    # callr removes the argument/result transport files after each receipt.
    args$plot_scene = FALSE
    worker$call(
      animation_output_job,
      list(args = args),
      package = "rayrender"
    )
    pending <<- list(index = frame_index, filename = filename)
    structure(filename, rayrender_async_pending = TRUE)
  }

  finish = function(frames) {
    collect()
    # Native timing/backend attributes belong to the renderer. Merge only the
    # completed output's diagnostics into its existing lightweight result.
    for (index in seq_along(receipts)) {
      if (is.null(receipts[[index]])) {
        next
      }
      for (name in names(attributes(receipts[[index]]))) {
        attr(frames[[index]], name) = attr(receipts[[index]], name)
      }
    }
    if (!is.null(worker)) {
      print_time(verbose, "Finished image output")
    }
    frames
  }

  close = function() {
    if (!is.null(worker)) {
      # Also runs during errors and interrupts. No background process should
      # survive an abandoned render; do not mask the original error on cleanup.
      try(worker$close(grace = 0), silent = TRUE)
      try(worker$cleanup(), silent = TRUE)
      worker <<- NULL
    }
    invisible(NULL)
  }
  list(process = process, finish = finish, close = close)
}

#' @param args Named arguments for post_process_frame().
#' @return A filename with output diagnostics and captured warning/message conditions.
#' @keywords internal
#' @noRd
animation_output_job = function(args) {
  conditions = list()
  image = withCallingHandlers(
    do.call(post_process_frame, args),
    warning = function(condition) {
      conditions[[length(conditions) + 1L]] <<- condition
      invokeRestart("muffleWarning")
    },
    message = function(condition) {
      conditions[[length(conditions) + 1L]] <<- condition
      invokeRestart("muffleMessage")
    }
  )
  output = args$filename
  for (name in c("path_warnings", "path_warning_log", "volume_statistics")) {
    if (!is.null(attr(image, name))) attr(output, name) = attr(image, name)
  }
  list(output = output, conditions = conditions)
}
