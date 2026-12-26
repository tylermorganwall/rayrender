#' Render Scene
#'
#' Takes the scene description and renders an image, either to the device or to a filename. The
#' user can also interactively fly around the 3D scene if they have X11 support on their system
#' or are on Windows.
#'
#' @param scene Tibble of object locations and properties.
#' @param width Default `400`. Width of the render, in pixels.
#' @param height Default `400`. Height of the render, in pixels.
#' @param fov Default `20`. Field of view, in degrees. If this is `0`, the camera will use an orthographic projection. The size of the plane
#' used to create the orthographic projection is given in argument `ortho_dimensions`. From `0` to `180`, this uses a perspective
#' projections. If this value is `360`, a 360 degree environment image will be rendered.
#' @param samples Default `100`. The maximum number of samples for each pixel. If this is a length-2
#' vector and the `sample_method` is `stratified`, this will control the number of strata in each dimension.
#' The total number of samples in this case will be the product of the two numbers.
#' @param preview Default `interactive()`. Whether to display a real-time progressive preview of the render. Press ESC to cancel the render.
#' If `deferred_render = TRUE`, the preview stays interactive until the final render is explicitly started.
#' Lenses with \code{\link{lens_ghosts}()} enabled show reflections in the preview and in
#' Shift+Enter snapshots. A deferred preview or paused timeline keeps refining
#' reflections beyond the configured ghost sample count. Return keeps the
#' samples collected in the deferred preview for the final render.
#' Press G to hide them and pause ghost sampling. Press G again to resume.
#' The final image follows the toggle. The saved lens profile stays unchanged.
#' @param interactive Default `TRUE`. Enable camera and keyboard controls when the
#' preview is open. See Interactive preview controls in Details.
#' @param deferred_render Default `FALSE`. If `TRUE` and interactive preview is enabled, rayrender will keep
#' updating the progressive preview until Return is pressed. Pressing Return toggles the full render in the
#' same window; pressing Return again returns to deferred mode.
#' @param denoise Default `TRUE`. Denoise the scene in the preview and final image.
#' Press N in the interactive preview to toggle denoising without restarting
#' sampling. The final image uses the last setting. Lens ghosts have their own
#' reconstruction and remain independent of this switch.
#' Use \code{\link{has_denoiser}()} to check for Intel Open Image Denoise
#' (OIDN) support. For a source installation, set \code{OIDN_PATH} in
#' \file{.Renviron} to the OIDN directory containing \file{lib}, \file{bin}
#' and \file{include}, then reinstall rayrender.
#' @param camera_description_file Default `NA`. A photographic lens ID from \code{\link{camera_lenses_available}},
#' a lens description file, or a profile from \code{\link{camera_lens}}
#' (including optional reflections). Glass IDs use a polynomial profile fitted
#' once per session. Pass the original four-column file path for direct
#' surface tracing. Explicit camera arguments replace individual settings
#' on a stored camera and retain the remaining pose and lens settings.
#' @param camera_scale Default `1`. Amount to scale the camera up or down in size. Use this rather than scaling a
#' scene.
#' @param iso Default `100`. ISO sensitivity. Doubling this value doubles linear exposure.
#' @param auto_exposure Default `FALSE`. If `TRUE`, automatically adjust the exposure with
#' `rayimage::render_exposure(auto = TRUE)`. If `preview = TRUE`, the preview window exposure
#' is calibrated from the 90\% luminance quantile of the first rendered frame.
#' @param film_size Default `22`, in `mm` (scene units in `m`. Size of the film if using a realistic camera, otherwise
#' ignored.
#' @param min_variance Default `0`. Minimum acceptable variance for a block of pixels for the
#' adaptive sampler. Smaller numbers give higher quality images, at the expense of longer rendering times.
#' If this is set to zero, the adaptive sampler will be turned off and the renderer
#' will use the maximum number of samples everywhere.
#' @param min_adaptive_size Default `8`. Width of the minimum block size in the adaptive sampler.
#' @param sample_method Default `sobol`. The type of sampling method used to generate
#' random numbers. The other options are `random` (worst quality but fastest),
#' `stratified` (only implemented for completion), `sobol_blue` (best option for sample counts below 256),
#' and `sobol` (slowest but best quality, better than `sobol_blue` for sample counts greater than 256). If
#' `samples > 256` and `sobol_blue` is selected, the method will automatically switch to `sample_method = "sobol"`.
#' @param max_depth Default `NA`, automatically sets to 50. Maximum number of bounces a ray can make in a scene. Alternatively,
#' if a debugging option is chosen, this sets the bounce to query the debugging parameter (only for some options).
#' @param roulette_active_depth Default `100`. Number of ray bounces until a ray can stop bouncing via
#' Russian roulette.
#' @param ambient_light Default `FALSE`, unless there are no emitting objects in the scene.
#' If `TRUE`, the background will be a gradient varying from `backgroundhigh` directly up (+y) to
#' `backgroundlow` directly down (-y).
#' @param lookfrom Default `c(0,1,10)`. Location of the camera.
#' @param lookat Default `c(0,0,0)`. Location where the camera is pointed.
#' @param camera_flip_x Default `FALSE`. Reverse horizontal film coordinates before tracing.
#' @param camera_up Default `c(0,1,0)`. Vector indicating the "up" position of the camera.
#' @param f_number Default `NULL`. Working f-number for a photographic lens,
#'   measured at infinity before front attachments. Use either this or
#'   `aperture`. A lower value requires a wider entrance pupil.
#' @param focal_length Default `NULL`. Focal length in mm. The zoom ID moves
#'   its lens groups. Other glass designs scale uniformly. A motion track
#'   accepts one value per row for focal length, f-number and ISO.
#' @param aperture Default `NULL`. Stop diameter in mm for a photographic
#'   lens. Uses its saved opening or full aperture. A static perspective
#'   camera defaults to 0.1. Smaller apertures increase depth of field.
#' @param clamp_value Default `Inf`. If a bright light or a reflective material is in the scene, occasionally
#' there will be bright spots that will not go away even with a large number of samples. These
#' can be removed (at the cost of slightly darkening the image) by setting this to a small number greater than 1.
#' @param filename Default `NULL`. If present, the renderer will write to the filename instead
#' of the current device. Can write to JPEG/JPG, PNG, and high dynamic range EXR images. In the
#' interactive preview, press Shift+Enter to save the current preview. A source filename with an
#' extension produces numbered snapshots with the number inserted before the extension; otherwise
#' snapshots are saved as `rayrender_snapshot1.png`, `rayrender_snapshot2.png`, and so on in the
#' current directory.
#' @param backgroundhigh Default `#80b4ff`. The "high" color in the background gradient. Can be either
#' a hexadecimal code, or a numeric rgb vector listing three intensities between `0` and `1`.
#' @param backgroundlow Default `#ffffff`. The "low" color in the background gradient. Can be either
#' a hexadecimal code, or a numeric rgb vector listing three intensities between `0` and `1`.
#' @param time Default `NULL`. Scene time in seconds; NULL retains legacy timing.
#'   Explicit times sample object and camera tracks without playback history.
#' @param timeline Default `NULL`. Ordered playback range in scene seconds.
#'   With preview and interactive enabled, shows seeking and playback controls.
#'   Authored perspective, orthographic, and panoramic camera rows follow scene
#'   time, including each shutter sample. Projection changes are cuts that hold
#'   the left camera until the next key. Manual camera changes
#'   pause and override the track until the next timeline command. M plays saved
#'   camera keyframes at fps, starting at the timeline's first second.
#' @param fps Default `30`. Positive display/output frame rate.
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
#'   With explicit time, NULL resolves to c(0, 0), a frozen snapshot. Offsets are
#'   stored as frame-relative floats; absolute scene time remains double precision.
#'   Moving perspective, orthographic, and panoramic cameras sample all authored
#'   keys within the exposure. A moving physical camera with constant
#'   optics samples the pose per ray. When focus, aperture, zoom or ISO
#'   changes during exposure, the offline renderer integrates up to eight
#'   timed optical configurations in linear light. Use a zero-width exposure
#'   for interactive playback of a focus pull.
#'   Explicit time rejects explicitly supplied legacy shutter controls.
#'   In explicit-time mode, physical lens cameras use unit exposure weighting;
#'   offsets select poses and ISO controls brightness. Legacy exposure weighting
#'   is unchanged when time is NULL.
#' @param shutteropen Default `0`. Time at which the shutter is open. Only affects moving objects.
#' @param shutterclose Default `1`. Time at which the shutter is open. Only affects moving objects.
#' @param camera_motion_blur Default `FALSE`. Whether to blur camera movement over the shutter interval. Press `B` in interactive preview to toggle.
#' @param shutter_speed Default `NULL`. Optional render-time override for the
#' selected camera's frame-relative shutter speed. A value of `1` samples the
#' full frame-to-frame motion interval, `2` samples one-half, and `4` samples
#' one-quarter. Higher values produce less motion blur. `Inf` disables temporal
#' motion blur. This does not affect exposure or brightness.
#' @param focal_distance Default `NULL`. Uses the distance from `lookfrom` to
#' `lookat` unless otherwise specified. A glass lens adjusts its film spacing to
#' minimize the RMS radius of an on-axis point at this distance, at the chosen
#' aperture. An anamorphic converter also adjusts its internal air gap.
#' @param ortho_dimensions Default `c(1,1)`. Width and height of the orthographic camera, used when
#' `fov = 0` or when the interactive viewer switches to orthographic projection.
#' @param tonemap Default `raw`, no tonemapping. Choose the tone mapping function,
#' `reinhard` scales values by their individual color channels `color/(1+color)` and then performs the
#' gamma adjustment. `uncharted` uses the mapping developed for Uncharted 2 by John Hable. `hbd` uses an
#' optimized formula by Jim Hejl and Richard Burgess-Dawson.
#' @param bloom Default `TRUE`. Apply an exponential glow to bright pixels before
#'   tone mapping. Use `FALSE` to disable glow, a positive number to adjust its
#'   strength, or a matrix to supply a custom kernel.
#' @param environment_light Default `NULL`. An image to be used for the background for rays that escape
#' the scene. Supports EXR, HDR, PNG, and JPEG images. For reusable scene lights and
#' multiple environments, use \code{\link{infinite_light}()} and \code{\link{add_infinite_light}()}. This
#' argument adds a light to any infinite lights already attached to the scene.
#' @param rotate_env Default `0`. The number of degrees to rotate all infinite lights around the scene,
#' in addition to their individual rotations.
#' @param intensity_env Default `1`. The amount to increase the intensity of the environment lighting. Useful
#' if using a LDR (JPEG or PNG) image as an environment map. Applies only to the
#' `environment_light` argument; scene lights have their own intensity.
#' @param transparent_background Default `FALSE`. If `TRUE`, any initial camera rays that escape the scene
#' will be marked as transparent in the final image. If for a pixel some rays escape and others hit a surface,
#' those pixels will be partially transparent.
#' @param integrator_type Default `"auto"`. Rendering integrator. Select `"metal"`,
#' `"nee"`, `"rtiow"`, or `"basic"` explicitly, or use automatic selection.
#' See Rendering integrators in Details for selection and fallback rules.
#' @param debug_channel Default `none`. If `depth`, function will return a depth map of rays into the scene
#' instead of an image. If `normals`, function will return an image of scene normals, mapped from 0 to 1.
#' If `uv`, function will return an image of the uv coords. If `variance`, function will return an image
#' showing the number of samples needed to take for each block to converge. If `dpdu` or `dpdv`, function will return
#' an image showing the differential `u` and `u` coordinates. If `color`, function will return the raw albedo
#' values (with white for `metal` and `dielectric` materials).
#' @param plot_scene Default `TRUE`. Whether to plot the rendered scene.
#' @param parallel Default `TRUE`. Use multiple CPU workers for rendering,
#'   including lens ghosts. Set the worker count with `options(cores = 8)`.
#'   If unset, rayrender uses `getOption("Ncpus")` or the detected core count.
#'   `FALSE` limits CPU rendering to one worker. Use `integrator_type = "nee"`
#'   to select the CPU even when Metal is available.
#' @param bvh_type Default `"sah"`, "surface area heuristic". Method of building the bounding volume
#' hierarchy used for scene objects and meshes. `"equal"` uses equal-count splits;
#' `"hlbvh"` builds Morton-code treelets in parallel on the CPU, then joins them
#' with SAH. `"metal"` builds those treelets on a Metal GPU, with CPU SAH joining
#' and layout packing. Metal requires a supported macOS build and available GPU;
#' otherwise it reports an error (use `"hlbvh"` for the portable CPU path).
#' HLBVH can reduce construction time at the cost of slower traversal. This choice
#' controls scene construction; `integrator_type` selects CPU or GPU transport.
#' CPU construction honors `parallel` and
#' the renderer's core limit. Set `RAYRENDER_DISABLE_METAL=true` when installing
#' to omit the optional Metal backend. First Metal use includes shader compilation.
#' @param progress Default `interactive()` if interactive session, `FALSE` otherwise.
#' @param verbose Default `FALSE`. Prints information and timing information about scene
#' construction and raytracing progress.
#' @param print_debug_info Default `FALSE`. This will print out additional information on the compilation environment with
#' each render.
#' @param new_page Default `TRUE`. Whether to call `grid::grid.newpage()` when plotting the image (if
#' no filename specified). Set to `FALSE` for faster plotting (does not affect render time).
#' @param screen_text Default `NULL`. Optional screen-space text overlay created with `screen_text()`,
#' or a list of `screen_text()` outputs to draw in order.
#' @param screen_line Default `NULL`. Optional screen-space line overlay created with `screen_line()`,
#' or a list of `screen_line()` outputs to draw in order.
#' Labels are anchored to 3D world-space points, projected through the current camera, and drawn after
#' rendering so text size and justification are independent of scene scale and view distance.
#' @param camera Default `NULL`. Scene-attached camera name, `"all"`, or a `ray_camera` object created with `camera()`.
#' @param start_frame Default `1`. First camera frame to render when using an animated camera.
#' @param end_frame Default `NA`. Last camera frame to render when using an animated camera. If `NA`, renders through the final frame.
#' @param mode Default `"auto"`. Rendering mode. `"auto"` renders a still image for static cameras and an animation for animated cameras.
#' @param texture_cache_mb Default `256`. Shared memory budget in MiB for
#'   \code{\link{texture_tiled}()} pages and their mapping table, from 1 to 16384.
#' @export
#' @importFrom  grDevices col2rgb
#' @return A pathtraced image to the current device, or an image saved to a file. Invisibly returns the
#' array (containing either debug data or the RGB).
#' @details
#' \subsection{Interactive preview controls}{
#' Camera movement orbits around the
#' lookat point (unless the mode is switched to free flying), with the following control mapping:
#' W = Forward, S = Backward, A = Left, D = Right, Q = Up, Z = Down,
#' Shift-W/Shift-S = Pitch Camera Forward/Back, Shift-A/Shift-D = Roll Camera Left/Right,
#' E = 2x Speed (max 128), C = 0.5x Speed (min 1/128), Up Key = Zoom In (decrease FOV), Down Key = Zoom Out (increase FOV),
#' Left Key = Decrease Aperture, Right Key = Increase Aperture, 1 = Decrease Focal Distance, 2 = Increase Focal Distance,
#' 3/4 = Rotate Environment Light, G = Toggle Lens Ghosts, N = Toggle Scene Denoising,
#' Right bracket/left bracket = Increase/Decrease Preview Exposure, Shift + right bracket/left bracket = Increase/Decrease shutter speed,
#' Shift-Enter = Save Preview Snapshot, R = Reset Camera,
#' Return = Toggle between deferred and final render if `deferred_render = TRUE`, TAB: Toggle Orbit Mode,
#' Left Mouse Click: Set Look At and Focal Distance, Right Mouse Click: Set Look At.
#' For perspective and orthographic views, decreasing FOV to zero or below switches to orthographic
#' projection using `ortho_dimensions`. Increasing FOV above zero switches back to perspective.
#' Camera position and orientation are preserved; R restores the starting projection.
#' If the interactive preview window is wide enough, a status bar below the image shows the current camera, exposure, environment rotation,
#' keyframe state, and active integrator (including CPU fallback from Metal). The bar does not cover the image or appear in saved snapshots.
#' K: Save Keyframe (at the conclusion of the render, this will create the `ray_keyframes`
#' data.frame in the global environment, which can be passed to `generate_camera_motion()` to tween between those saved positions).
#' L: Reset Camera to Last Keyframe (if set), Shift-L: Toggle keyframe path open/closed,
#' < and >: Jump to previous/next keyframe, /: Delete current keyframe,
#' M: Preview/cancel keyframe motion,
#' F: Toggle Fast Travel Mode,
#' B: Toggle Camera Motion Blur,
#' H: Toggle Atmospheric Haze, Y: Toggle Altitude Queries (with `sky_light()`).
#' Haze requires altitude queries: enabling haze also enables altitude queries,
#' and disabling altitude queries also disables haze. Each change restarts sampling.
#'
#' Initial navigation distance is estimated from visible geometry near the center
#' of the image, with finite scene bounds as a fallback. The orbit target is placed
#' at that distance along the viewing direction, preserving framing and lens focus.
#' Held movement keys use elapsed time rather than keyboard repeat. Orbiting uses
#' angular speed; free-flight panning scales with viewport size at the navigation
#' distance, and orbit-mode forward/backward movement scales with orbit radius.
#' Each orbit movement step sets the perspective camera's focal distance to the
#' distance from the camera to the orbit point, keeping that point in focus.
#' Picking a surface updates the navigation distance. Free flight retains its
#' scale until another target is selected; E/C adjust the speed multiplier.
#' A long preview stall contributes at most 0.25 seconds of held movement per update.
#'
#' With \code{integrator_type = "nee"}, clicks select the first point where accumulated volume opacity
#' reaches 15\%, or the first ordinary surface if reached sooner. Picking integrates extinction
#' deterministically with a fixed shutter sample. A fitted lens tries the center
#' of the pupil first, then searches outward if the center is blocked. Thin or empty regions
#' allow selection of surfaces behind them; invisible container faces are skipped. Clicking the
#' background without reaching this opacity turns perspective and panoramic cameras toward that
#' direction, preserving focal distance and orbit radius. Orthographic background clicks leave the
#' view unchanged. Selected surface and volume points remain the orbit center when rotating.
#' Right clicking preserves the focal distance until the next orbit movement.
#' Left clicking aims the lens at the selected point and focuses at its distance.
#' A glass lens keeps its focal length and aperture during this adjustment.
#' Left and right arrows change the stop and repeat the focus calculation.
#' }
#'
#' \subsection{Rendering integrators}{
#' Automatic selection uses Metal when the package was built with Metal support
#' and a ray-tracing-capable device is available. Otherwise it uses the CPU
#' `"nee"` integrator (next event estimation with direct light sampling).
#' Other CPU integrators include `"rtiow"` (the algorithm specified in the book "Raytracing in One Weekend")
#' and `"basic"` (basic pathtracing, for high sample reference renders and debugging only).
#' `"metal"` selects the experimental Metal wavefront integrator on supported macOS GPUs.
#' It traces static meshes and instances with [diffuse()] (including rough diffuse),
#' [metal()], [microfacet()] reflection/transmission, [glossy()], [dielectric()],
#' [translucent()], [hair()], and the layered [openpbr()] material. Both [subsurface()]
#' random walks and [subsurface_diffusion()] support rough interfaces and priority overlaps.
#' Spheres and ellipsoids use analytic GPU intersections, including transformed instances,
#' textures, and area emission. Flat, cylindrical, and ribbon [bezier_curve()] objects
#' use direct GPU intersections with the CPU curve model, preserving tapered widths,
#' texture coordinates, hair shading, and animated transforms. Cylinders and disks
#' are triangulated automatically.
#'
#' [csg_object()] evaluates distance fields directly on the GPU, including blends,
#' shells, emission, and closed dielectric/subsurface boundaries.
#'
#' It supports constant/checker/gradient/image textures, legacy Perlin noise, nested checkers,
#' RGB/HSV gradients in UV or world coordinates, composable color and roughness graphs,
#' image bump and alpha maps, and imported graph bump maps. Bump filtering uses ray differentials,
#' and diffuse bump mapping uses the same energy-conserving model as CPU rendering. Area,
#' point/spot, and image/disk infinite lights are supported. Camera movement, environment rotation,
#' progressive denoising, adaptive sampling, and cancellation remain interactive. Perspective,
#' orthographic, panoramic, and physical lens cameras are supported, including camera motion
#' blur. Lens tracing retains aperture rejection, pupil sampling, and radiometric weights.
#'
#' Animated geometry and cameras use independent per-pixel shutter samples, except
#' full-pose model exposures which share a shutter time per image sample. Every
#' path retains its time through shading, shadows, emitter sampling, and volume transport.
#' Metal evaluates the native translation, quaternion rotation, and scale/shear interpolation,
#' including nested transforms, against immutable reference geometry. Each intersected
#' animation group requires a reference-frame traversal, so many independently moving
#' objects can increase traversal cost. Full-pose exposures also update skinned and
#' morphed geometry between samples. `shutter_speed = Inf` freezes
#' time at the start of the shutter interval. [texture_ptex()] uses a bounded GPU atlas
#' approximation; see its documentation for filtering differences and memory limits.
#' Unsupported geometry, materials, media, or stratified sampling produce a warning and use CPU
#' `nee` for the whole scene.
#'
#' GPU sampling uses independent sequences, so fixed seeds are reproducible within a backend
#' but do not give pixel-identical noise across backends. Mesh instances share GPU triangle
#' buffers and acceleration structures, including nested placements. Image environments
#' use luminance-weighted alias sampling in solid angle; interactive rotation reuses the table.
#'
#' Homogeneous, dense-grid, and sparse OpenVDB/NanoVDB media support absorption, HG scattering,
#' RGB and thermal emission, invisible boundaries, transformed fields, and nested regions.
#' Density and emission fields retain their native interpolation; sparse grids stay sparse.
#' Thermal spectra use a 10 K lookup spacing; spatial temperature fields above 20,000 K
#' fall back to CPU rendering.
#'
#' Prague [sky_light()] evaluates skymodelr's spectral coefficients directly on Metal for
#' altitude-dependent lighting and finite haze, preserving atmospheric light before blockers
#' and within scattering volumes. GPU arithmetic uses floats; CPU evaluation uses doubles.
#' Density-threshold haze splits the trilinear density field at every cutoff crossing on the GPU.
#' Scenes with multiple Prague skies retain batched CPU atmosphere queries, which can be slower
#' for small images. Camera movement, environment rotation,
#' haze/altitude controls, and cancellation remain available.
#'
#' The returned image's `wavefront` attribute reports use/fallback, stored triangle,
#' unique-mesh, mesh-placement, analytic-primitive, and tessellated-primitive counts,
#' scattering events, discarded paths, upload time, and sampling time. `atmosphere_seconds`
#' records CPU atmosphere work within `sample_seconds`, excluding GPU synchronization.
#' `csg_failed_queries` counts CSG queries skipped after nonfinite distances,
#' stalled progress, or 8192 marching steps; the first failure also issues a warning.
#' Other platforms retain the CPU renderer and do not require Metal.
#'
#' With `nee`, surfaces and participating media use RGB null-scattering transport.
#' For direct lighting, CPU NEE uses a spatial, power-weighted light BVH when at
#' least two bounded surface emitters are registered for importance sampling.
#' It includes instanced emitters. Point lights are sampled separately.
#' \code{nee} is selected automatically for scenes containing \code{\link{sky_light}()} or attached
#' media (including clouds and media inside instances), overriding \code{rtiow} or \code{basic}.
#' See \code{\link{set_medium}()}.
#'
#' Metal uses the same homogeneous SSS coefficients, HG phase function, dielectric
#' Fresnel boundary, and priority convention as CPU rendering. Its RGB free-flight
#' mixture supports `method = "guided"` using entry-normal direction and flight
#' proposals for eligible isotropic bodies. Missing entry guides and nonzero `g`
#' use ordinary sampling; the physical transport model is unchanged.
#' CPU and Metal use independent random sequences, so equal seeds do not produce
#' pixel-identical images. With eight or more finite emitters, Metal selects lights
#' through a spatial, power-weighted light BVH with a small uniform component;
#' infinite lights retain their individual selection probabilities.
#' Internal scattering and SSS boundary
#' reflections do not consume `max_depth`, and walks have no finite event cap.
#' Camera origins inside bodies are classified on the GPU. Denoising guides use
#' the first non-specular interaction, including scattering behind glass.
#' Invisible [light()] emitters still illuminate objects but remain hidden from
#' the camera and through purely specular paths. Transparent backgrounds use
#' independent camera-ray coverage: exposed surfaces (including glass) are opaque
#' in alpha, cutouts preserve holes, and volumes contribute partial opacity from
#' extinction. Environment lights continue to illuminate objects when hidden from
#' the camera. Finite atmospheric haze retains its radiance and opacity.
#'
#' Triangulation approximates cylinders/disks using 128 azimuth segments.
#' Supply a mesh directly when finer control is needed. Curves retain the same
#' width-dependent intersection refinement and `split_depth` as CPU rendering;
#' they are open surfaces and cannot bound dielectric/subsurface interiors.
#' Grid temperatures above 20000 kelvin and other unsupported features still select
#' CPU rendering for the whole scene.
#' GPU membership supports up to 16 simultaneous overlapping closed boundaries.
#' Overflow, unresolvable positions, and nonfinite transport weights terminate affected
#' rays and issue a summarized console warning; `wavefront$discarded_paths` counts them.
#' These terminated paths can bias the result, so inspect that count for extreme scenes.
#' }
#'
#' \subsection{Path diagnostics}{
#' Recoverable medium/subsurface tracking failures terminate only the affected
#' path, retaining its accumulated light. Rendering continues silently by default:
#' no warning is emitted and no diagnostic log file is written. These terminated paths
#' can bias the result. Diagnostics are attached to the returned array as `path_warnings`,
#' with counts by failure category and up to eight examples per category containing ray
#' origins, directions, and path state. Collection occurs only on failed paths, not on
#' successful scattering events.
#' Set the environment variable `RAYRENDER_DEBUG_PATHS=true` (or `1`) to opt into a
#' summarized warning after image output and a diagnostic log. The `path_warning_log`
#' attribute then gives its filename. Saved images use `<filename>.warnings.log`;
#' renders without a filename, or with an unwritable log directory, use a temporary log.
#' Scene validation errors and unclassified exceptions remain errors.
#' }
#'
#'@examplesIf interactive() || identical(Sys.getenv("IN_PKGDOWN"), "true")
#' # Generate a large checkered sphere as the ground
#'   scene = generate_ground(depth = -0.5,
#'                           material = diffuse(color = "white", checkercolor = "darkgreen"))
#'   render_scene(scene, parallel = TRUE, samples = 16, sample_method = "sobol")
#'   # Add a sphere to the center
#'   scene = scene |>
#'     add_object(sphere(x = 0, y = 0, z = 0, radius = 0.5, material = diffuse(color = c(1, 0, 1))))
#'   render_scene(scene, fov = 20, parallel = TRUE, samples = 16, integrator_type = "metal")
#'   # Add a marbled cube
#'   scene = scene |>
#'     add_object(cube(x = 1.1, y = 0, z = 0, material = diffuse(noise = 3)))
#'   render_scene(scene, fov = 20, parallel = TRUE, samples = 16)
#'   # Add a metallic gold sphere, using stratified sampling for a higher quality render
#'   # We also add a light, which turns off the default ambient lighting
#'   scene = scene |>
#'     add_object(sphere(x = -1.1, y = 0, z = 0, radius = 0.5,
#'                       material = metal(color = "gold", fuzz = 0.1))) |>
#'     add_object(sphere(y=10,z=-13,radius=2,material=light(intensity=40)))
#'   render_scene(scene, fov = 20, parallel = TRUE, samples = 16)
#'   # Lower the number of samples to render more quickly (here, we also use only one core).
#'   render_scene(scene, samples = 4, parallel = FALSE)
#'   # Add a floating R plot using the iris dataset as a png onto a floating 2D rectangle
#'   tempfileplot = tempfile()
#'   png(filename = tempfileplot, height = 400, width = 800)
#'   plot(iris$Petal.Length, iris$Sepal.Width, col = iris$Species, pch = 18, cex = 4)
#'   dev.off()
#'   image_array = aperm(png::readPNG(tempfileplot), c(2, 1, 3))
#'   scene = scene |>
#'     add_object(xy_rect(x = 0, y = 1.1, z = 0, xwidth = 2, angle = c(0, 0, 0),
#'                        flipped = TRUE,
#'                        material = diffuse(image_texture = image_array)))
#'   render_scene(scene, fov = 20, parallel = TRUE, samples = 16)
#'   # Move the camera
#'   render_scene(scene, lookfrom = c(7, 1.5, 10), lookat = c(0, 0.5, 0), fov = 15, parallel = TRUE)
#'   # Change the background gradient to a firey sky
#'   render_scene(scene, lookfrom = c(7, 1.5, 10), lookat = c(0, 0.5, 0), fov = 15,
#'                backgroundhigh = "orange", backgroundlow = "red", parallel = TRUE,
#'                ambient = TRUE,
#'                samples = 16)
#'   # Increase the aperture to blur objects that are further from the focal plane.
#'   render_scene(scene, lookfrom = c(7, 1.5, 10), lookat = c(0, 0.5, 0), fov = 15,
#'                aperture = 1, parallel = TRUE, samples = 16)
#'   # We can also capture a 360 environment image by setting `fov = 360` (can be used for VR).
#'   # The left edge of the image is directly where the camera is pointing--we point the image
#'   # backwards so the full cornell box is in the "center" of the environment map.
#'   generate_cornell() |>
#'     add_object(ellipsoid(x = 555 / 2, y = 100, z = 555 / 2, a = 50, b = 100, c = 50,
#'                           material = metal(color = "lightblue"))) |>
#'     add_object(cube(x = 100, y = 130 / 2, z = 200, xwidth = 130, ywidth = 130, zwidth = 130,
#'                      material = diffuse(checkercolor = "purple",
#'                                         checkerperiod = 30), angle = c(0, 10, 0))) |>
#'     add_object(pig(x = 100, y = 190, z = 200, scale = 40, angle = c(0, 30, 0))) |>
#'     add_object(sphere(x = 420, y = 555 / 8, z = 100, radius = 555 / 8,
#'                        material = dielectric(color = "orange"))) |>
#'     add_object(xz_rect(x = 555 / 2, z = 555 / 2, y = 1, xwidth = 555, zwidth = 555,
#'                        material = glossy(checkercolor = "white",
#'                                          checkerperiod = 10, color = "dodgerblue"))) |>
#'     render_scene(lookfrom = c(278, 278, -10), lookat = c(278, 278, -300), clamp_value = 100,
#'                  fov = 360,  samples = 16, width = 800, height = 800)
#'   # Spin the camera around the scene, decreasing the number of samples to render faster. To make
#'   # an animation, specify the a filename in `render_scene` for each frame and use the `av` package
#'   # or ffmpeg to combine them all into a movie.
#'   t = 1:9
#'   xpos = 10 * sin(t * 18 * pi / 180 + pi / 2)
#'   zpos = 10 * cos(t * 18 * pi / 180 + pi / 2)
#'   image_output = list()
#'   for (i in 1:9) {
#'     image_output[[i]] = render_scene(scene, samples = 16, plot_scene = FALSE,
#'                  lookfrom = c(xpos[i], 1.5, zpos[i]), lookat = c(0, 0.5, 0), parallel = TRUE)
#'   }
#'   rayimage::plot_image_grid(image_output, dim = c(3,3) )
render_scene = function(
  scene,
  width = 400,
  height = 400,
  fov = 20,
  samples = 100,
  camera_description_file = NA,
  preview = interactive(),
  interactive = TRUE,
  deferred_render = FALSE,
  denoise = TRUE,
  camera_scale = 1,
  iso = 100,
  auto_exposure = FALSE,
  film_size = 22,
  min_variance = 0,
  min_adaptive_size = 8,
  sample_method = "sobol_blue",
  max_depth = NA,
  roulette_active_depth = 100,
  ambient_light = NULL,
  lookfrom = c(0, 1, -10),
  lookat = c(0, 0, 0),
  camera_up = c(0, 1, 0),
  aperture = NULL,
  clamp_value = Inf,
  filename = NA,
  backgroundhigh = "#80b4ff",
  backgroundlow = "#ffffff",
  shutteropen = 0.0,
  shutterclose = 1.0,
  camera_motion_blur = FALSE,
  shutter_speed = NULL,
  focal_distance = NULL,
  ortho_dimensions = c(1, 1),
  tonemap = "raw",
  bloom = TRUE,
  parallel = TRUE,
  bvh_type = "sah",
  environment_light = NULL,
  rotate_env = 0,
  intensity_env = 1,
  transparent_background = FALSE,
  debug_channel = "none",
  plot_scene = TRUE,
  progress = interactive(),
  verbose = FALSE,
  print_debug_info = FALSE,
  new_page = TRUE,
  integrator_type = "auto",
  screen_text = NULL,
  screen_line = NULL,
  camera = NULL,
  start_frame = 1,
  end_frame = NA,
  mode = c("auto", "image", "animation", "preview"),
  camera_flip_x = FALSE,
  time = NULL,
  timeline = NULL,
  fps = 30,
  shutter_offsets = NULL,
  animation_motion_blur = c("full", "placement"),
  f_number = NULL,
  focal_length = NULL,
  texture_cache_mb = 256
) {
  saved_call = saved_scene_render_call(
    scene,
    names(as.list(match.call())[-1L]),
    environment(),
    render_scene
  )
  if (!is.null(saved_call)) {
    return(do.call(render_scene, saved_call))
  }
  texture_cache_mb = texture_cache_size(texture_cache_mb)
  animation_motion_blur = match.arg(animation_motion_blur)
  timing = resolve_scene_timing(
    time,
    timeline,
    fps,
    shutter_offsets,
    !missing(shutteropen) ||
      !missing(shutterclose) ||
      !missing(shutter_speed) ||
      !missing(camera_motion_blur)
  )
  mode = match.arg(mode)
  if (!is.null(timeline) && mode == "animation") {
    stop(
      "Use render_animation(times = ...) for offline output; timeline controls an interactive still preview.",
      call. = FALSE
    )
  }
  if (!is.logical(camera_motion_blur) || length(camera_motion_blur) != 1) {
    stop("camera_motion_blur must be a single TRUE/FALSE value.")
  }
  shutter_speed_supplied = !is.null(shutter_speed)
  if (shutter_speed_supplied) {
    validate_shutter_speed(shutter_speed)
  }
  camera_shutter_speed = if (shutter_speed_supplied) shutter_speed else 2
  camera_arg = if (missing(camera)) NULL else camera
  filename_supplied = !missing(filename)
  legacy_camera_supplied = c(
    lookfrom = !missing(lookfrom),
    lookat = !missing(lookat),
    camera_up = !missing(camera_up),
    fov = !missing(fov),
    aperture = !missing(aperture),
    focal_distance = !missing(focal_distance),
    ortho_dimensions = !missing(ortho_dimensions),
    camera_description_file = !missing(camera_description_file),
    camera_scale = !missing(camera_scale),
    iso = !missing(iso),
    film_size = !missing(film_size),
    shutteropen = !missing(shutteropen),
    shutterclose = !missing(shutterclose),
    camera_motion_blur = !missing(camera_motion_blur),
    camera_flip_x = !missing(camera_flip_x),
    filename = filename_supplied
  )
  metadata_supplied = legacy_camera_supplied[c(
    "camera_description_file",
    "camera_scale",
    "iso",
    "film_size",
    "shutteropen",
    "shutterclose",
    "camera_motion_blur",
    "camera_flip_x",
    "shutter_speed",
    "filename"
  )]
  metadata_overrides = list(
    camera_description_file = camera_description_file,
    camera_scale = camera_scale,
    iso = iso,
    film_size = film_size,
    shutteropen = shutteropen,
    shutterclose = shutterclose,
    camera_motion_blur = camera_motion_blur,
    shutter_speed = camera_shutter_speed,
    camera_flip_x = camera_flip_x,
    filename = filename
  )
  metadata_supplied[["shutter_speed"]] = shutter_speed_supplied
  scene_camera_available = length(ray_scene_cameras(scene)) > 0 ||
    !is.null(camera_arg)
  legacy_camera = if (!scene_camera_available) {
    render_scene_legacy_camera(
      scene = scene,
      supplied = legacy_camera_supplied,
      lookfrom = lookfrom,
      lookat = lookat,
      camera_up = camera_up,
      fov = fov,
      aperture = aperture,
      focal_distance = focal_distance,
      ortho_dimensions = ortho_dimensions,
      filename = filename,
      camera_description_file = camera_description_file,
      camera_scale = camera_scale,
      iso = iso,
      film_size = film_size,
      shutteropen = shutteropen,
      shutterclose = shutterclose,
      camera_motion_blur = camera_motion_blur,
      shutter_speed = camera_shutter_speed,
      camera_flip_x = camera_flip_x,
      message_cornell = is.null(camera_arg) &&
        length(ray_scene_cameras(scene)) == 0
    )
  }
  cameras = resolve_scene_camera(
    scene = scene,
    camera = camera_arg,
    allow_all = TRUE,
    default_camera = legacy_camera
  )
  if (scene_camera_available) {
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
      lookfrom = lookfrom,
      lookat = lookat,
      camera_up = camera_up,
      fov = fov,
      ortho_dimensions = ortho_dimensions,
      focal_distance = focal_distance,
      aperture = aperture,
      f_number = f_number,
      focal_length = focal_length,
      iso = iso
    ),
    supplied = names(as.list(match.call())[-1L])
  )
  if (!is.null(time)) {
    if (!is.null(timeline)) {
      validate_relative_scene_times(c(
        timeline - time + min(0, timing$offsets[1]),
        timeline - time + max(0, timing$offsets[2])
      ))
    }
    cameras = lapply(
      cameras,
      camera_at_scene_times,
      times = time,
      fps = fps,
      shutter_offsets = timing$offsets
    )
  }
  cameras = lapply(cameras, resolve_camera_optics)
  if (length(cameras) > 1) {
    validate_camera_output_filenames(
      cameras,
      mode = mode,
      start_frame = start_frame,
      end_frame = end_frame
    )
    batch_blockers = character()
    if (!is.null(timeline)) {
      batch_blockers = c(batch_blockers, "interactive timeline is enabled")
    }
    if (!camera_batch_metadata_compatible(cameras)) {
      batch_blockers = c(batch_blockers, "camera metadata differs")
    }
    if (!is.null(screen_text) || !is.null(screen_line)) {
      batch_blockers = c(batch_blockers, "screen overlays are enabled")
    }
    if (isTRUE(auto_exposure)) {
      batch_blockers = c(batch_blockers, "auto_exposure is enabled")
    }
    if (isTRUE(deferred_render)) {
      batch_blockers = c(batch_blockers, "deferred_render is enabled")
    }
    if (isTRUE(print_debug_info)) {
      batch_blockers = c(batch_blockers, "print_debug_info is enabled")
    }
    if (
      isTRUE(preview) &&
        isTRUE(interactive) &&
        !identical(mode, "preview")
    ) {
      batch_blockers = c(batch_blockers, "interactive preview is enabled")
    }
    if (length(batch_blockers) == 0) {
      return(render_camera_batch(
        texture_cache_mb = texture_cache_mb,
        animation_motion_blur = animation_motion_blur,
        scene = scene,
        cameras = cameras,
        mode = mode,
        start_frame = start_frame,
        end_frame = end_frame,
        width = width,
        height = height,
        preview = if (identical(mode, "preview")) TRUE else preview,
        denoise = denoise,
        samples = samples,
        min_variance = min_variance,
        min_adaptive_size = min_adaptive_size,
        sample_method = sample_method,
        keep_colors = FALSE,
        sample_dist = Inf,
        max_depth = if (is.na(max_depth)) 50 else max_depth,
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
        plot_scene = if (identical(mode, "preview")) FALSE else plot_scene,
        progress = progress,
        verbose = verbose,
        transparent_background = transparent_background,
        integrator_type = integrator_type,
        force_no_write = identical(mode, "preview")
      ))
    }
    if (length(batch_blockers)) {
      warning(
        "Rendering cameras one at a time because ",
        paste(batch_blockers, collapse = ", "),
        "."
      )
    }
    output = lapply(cameras, function(cam) {
      render_scene(
        texture_cache_mb = texture_cache_mb,
        animation_motion_blur = animation_motion_blur,
        scene = scene,
        width = width,
        height = height,
        samples = samples,
        preview = preview,
        interactive = interactive,
        deferred_render = deferred_render,
        denoise = denoise,
        auto_exposure = auto_exposure,
        min_variance = min_variance,
        min_adaptive_size = min_adaptive_size,
        sample_method = sample_method,
        max_depth = max_depth,
        roulette_active_depth = roulette_active_depth,
        ambient_light = ambient_light,
        clamp_value = clamp_value,
        backgroundhigh = backgroundhigh,
        backgroundlow = backgroundlow,
        tonemap = tonemap,
        bloom = bloom,
        parallel = parallel,
        bvh_type = bvh_type,
        environment_light = environment_light,
        rotate_env = rotate_env,
        intensity_env = intensity_env,
        transparent_background = transparent_background,
        debug_channel = debug_channel,
        plot_scene = plot_scene,
        progress = progress,
        verbose = verbose,
        print_debug_info = print_debug_info,
        new_page = new_page,
        integrator_type = integrator_type,
        screen_text = screen_text,
        screen_line = screen_line,
        camera = cam,
        start_frame = start_frame,
        end_frame = end_frame,
        mode = mode,
        time = time,
        timeline = timeline,
        fps = fps,
        shutter_offsets = shutter_offsets
      )
    })
    names(output) = vapply(cameras, function(cam) cam$name, character(1))
    return(invisible(output))
  }

  selected_camera = cameras[[1]]
  render_mode = camera_render_mode(selected_camera, mode)
  if (
    render_mode == "animation" ||
      (render_mode == "preview" && nrow(selected_camera$motion) > 1)
  ) {
    return(render_animation_camera(
      texture_cache_mb = texture_cache_mb,
      animation_motion_blur = animation_motion_blur,
      scene = scene,
      camera = selected_camera,
      start_frame = start_frame,
      end_frame = end_frame,
      width = width,
      height = height,
      preview = if (render_mode == "preview") TRUE else preview,
      denoise = denoise,
      samples = samples,
      min_variance = min_variance,
      min_adaptive_size = min_adaptive_size,
      sample_method = sample_method,
      keep_colors = FALSE,
      sample_dist = Inf,
      max_depth = if (is.na(max_depth)) 50 else max_depth,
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
      plot_scene = if (render_mode == "preview") FALSE else plot_scene,
      progress = progress,
      verbose = verbose,
      transparent_background = transparent_background,
      integrator_type = integrator_type,
      force_no_write = render_mode == "preview"
    ))
  }

  snapshot_filename = if (
    length(selected_camera$filename) == 1 &&
      !is.na(selected_camera$filename) &&
      nzchar(tools::file_ext(selected_camera$filename))
  ) {
    selected_camera$filename
  } else {
    NA_character_
  }

  frame = if (render_mode %in% c("image", "preview")) {
    camera_frame_range(nrow(selected_camera$motion), start_frame, start_frame)[
      1
    ]
  } else {
    1
  }
  camera_args = camera_frame_args(selected_camera, frame)
  lookfrom = camera_args$lookfrom
  lookat = camera_args$lookat
  camera_up = camera_args$camera_up
  fov = camera_args$fov
  aperture = camera_args$aperture
  focal_distance = camera_args$focal_distance
  ortho_dimensions = camera_args$ortho_dimensions
  camera_description_file = camera_args$camera_description_file
  camera_scale = camera_args$camera_scale
  iso = camera_args$iso
  film_size = camera_args$film_size
  shutteropen = camera_args$shutteropen
  shutterclose = camera_args$shutterclose
  camera_motion_blur = camera_args$camera_motion_blur
  shutter_speed = camera_args$shutter_speed
  camera_flip_x = camera_args$camera_flip_x
  if (!is.null(time)) {
    shutteropen = timing$offsets[1]
    shutterclose = timing$offsets[2]
    shutter_speed = 1
    camera_motion_blur = FALSE
  }
  filename = camera_image_filename(selected_camera, frame)
  if (render_mode == "preview") {
    filename = NA
    preview = TRUE
    plot_scene = FALSE
  }

  init_time()
  if (print_debug_info) {
    message(sprintf(
      "------Debug Info------
RAY_HAS_X11: %s 
HAS_SSE: %s 
HAS_SSE2: %s 
HAS_SSE3: %s 
HAS_SSE41:  %s
HAS_NEON: %s
HAS_OIDN: %s
----------------------",
      ifelse(has_gui_capability(), "TRUE", "FALSE"),
      ifelse(cppdef_HAS_SSE(), "TRUE", "FALSE"),
      ifelse(cppdef_HAS_SSE2(), "TRUE", "FALSE"),
      ifelse(cppdef_HAS_SSE3(), "TRUE", "FALSE"),
      ifelse(cppdef_HAS_SSE41(), "TRUE", "FALSE"),
      ifelse(cppdef_HAS_NEON(), "TRUE", "FALSE"),
      ifelse(cppdef_HAS_OIDN(), "TRUE", "FALSE")
    ))
  }
  if (samples > 256 && sample_method == "sobol_blue") {
    warning(
      '"sobol_blue" sample method only valid for `samples` than or equal to 256--switching to `sample_method = "sobol"`'
    )
    sample_method = "sobol"
  }

  if (width < 3 || height < 3) {
    stop("Must specify a minimum width/height of 3 or more pixels")
  }
  if (
    preview &&
      interactive &&
      has_gui_capability() &&
      !is.numeric(debug_channel) &&
      debug_channel == "none"
  ) {
    controls_lines = c(
      "------------------------ Interactive Mode Controls ------------------------",
      "Move:       W/A/S/D horizontal | Q/Z vertical | E/C speed | F fast travel",
      "Look:       Shift-W/S pitch | Shift-A/D roll | Tab toggle orbit",
      "Lens/Env:   Up/Down FOV | Left/Right aperture | 1/2 focal | 3/4 env rotate",
      "Ghosts:     G toggle lens ghosts",
      if (has_denoiser()) "Denoising:  N toggle scene denoising",
      if (is.null(timeline)) {
        "Keyframes:  K save | L last | Shift-L loop | </> prev/next | / delete | M preview/cancel"
      } else {
        "Keyframes:  K save | L last | </> prev/next | / delete | M scene-time preview/cancel"
      },
      "Mouse:      Left click lookat + focal distance | Right click lookat",
      "Status:     Wide window shows camera/exposure/env/keyframes/loop",
      if (is.null(timeline)) {
        "Exposure:   ]/[ preview exposure | Shift-]/[ shutter speed"
      } else {
        "Exposure:   ]/[ preview exposure | shutter_offsets controls scene motion blur"
      },
      if (is.null(timeline)) {
        "Blur:       B camera motion blur"
      } else {
        "Timeline:   Space play/pause | Shift-Space reverse | Ctrl-Space scene loop"
      },
      "Atmosphere: H haze | Y altitude queries (haze requires altitude queries)",
      "Snapshot:   Shift-Enter save current preview",
      "General:    P print camera | R reset camera | ESC close"
    )
    if (!is.null(timeline)) {
      controls_lines = c(
        controls_lines,
        "Timeline:   Drag slider | Home/End endpoints | Ctrl-Left/Right step | Page Up/Down rate"
      )
    }
    if (deferred_render) {
      controls_lines = c(
        controls_lines,
        "Render:     Return start final render"
      )
    }
    controls_message = paste(controls_lines, collapse = "\n")
    message(controls_message)
  }
  print_time(verbose, "Pre-processing scene")
  debug_string = debug_channel
  scene_list = prepare_scene_list(
    scene = scene,
    width = width,
    height = height,
    fov = fov,
    samples = samples,
    camera_description_file = camera_description_file,
    camera_scale = camera_scale,
    iso = iso,
    film_size = film_size,
    min_variance = min_variance,
    min_adaptive_size = min_adaptive_size,
    sample_method = sample_method,
    max_depth = max_depth,
    roulette_active_depth = roulette_active_depth,
    ambient_light = ambient_light,
    lookfrom = lookfrom,
    lookat = lookat,
    camera_up = camera_up,
    aperture = aperture,
    clamp_value = clamp_value,
    filename = filename,
    backgroundhigh = backgroundhigh,
    backgroundlow = backgroundlow,
    shutteropen = shutteropen,
    shutterclose = shutterclose,
    camera_motion_blur = camera_motion_blur,
    shutter_speed = shutter_speed,
    camera_flip_x = camera_flip_x,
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
    sample_dist = Inf,
    deferred_render = deferred_render,
    integrator_type = integrator_type,
    denoise = denoise,
    print_debug_info = print_debug_info,
    scene_time = time
  )
  print_time(verbose, "Pre-processed scene")

  camera_info = scene_list$camera_info
  camera_info$timeline = timeline
  camera_info$timeline_fps = fps
  camera_info$timeline_camera = if (!is.null(time)) {
    selected_camera$authored_motion
  } else {
    NULL
  }
  scene_info = scene_list$scene_info
  render_info = scene_list$render_info
  render_info$texture_cache_mb = texture_cache_mb
  render_info$animation_motion_blur = animation_motion_blur
  render_info$benchmark_timing = isTRUE(getOption("rayrender.benchmark_timing"))
  render_info$transparent_background = transparent_background
  processed_scene = scene_info$scene
  screen_text_native_overlay = screen_text_needs_native_overlay(screen_text)
  screen_line_native_overlay = screen_line_needs_native_overlay(screen_line)
  render_info$screen_text_preview = if (
    isTRUE(preview) || screen_text_native_overlay
  ) {
    prepare_screen_text_preview(screen_text)
  } else {
    list(active = FALSE)
  }
  render_info$screen_text_occlusion = prepare_screen_text_occlusion(screen_text)
  render_info$screen_text_native_overlay = screen_text_native_overlay
  render_info$screen_line_preview = if (
    isTRUE(preview) || screen_line_native_overlay
  ) {
    prepare_screen_line_preview(screen_line)
  } else {
    list(active = FALSE)
  }
  render_info$screen_line_occlusion = prepare_screen_line_occlusion(screen_line)
  render_info$screen_line_native_overlay = screen_line_native_overlay

  camera_info$preview = preview
  camera_info$interactive = interactive
  camera_info$auto_exposure = auto_exposure
  camera_info$camera_motion_blur = isTRUE(camera_motion_blur)
  if (isTRUE(camera_motion_blur) && frame < nrow(selected_camera$motion)) {
    endpoint = camera_frame_args(selected_camera, frame + 1L)
    groups = selected_camera$motion$camera_motion_blur_group
    same_group = is.null(groups) || identical(groups[frame], groups[frame + 1L])
    same_projection = identical(
      c(fov < 0, fov == 0, fov == 360),
      c(endpoint$fov < 0, endpoint$fov == 0, endpoint$fov == 360)
    )
    # Match animation rendering: camera cuts and projection changes end motion.
    if (same_group && same_projection) {
      camera_info$motion_endpoint = list(
        lookfrom = endpoint$lookfrom,
        lookat = endpoint$lookat,
        up = endpoint$camera_up,
        focal = endpoint$focal_distance
      )
    }
  }
  camera_info$shutter_speed = shutter_speed
  camera_info$snapshot_filename = snapshot_filename
  camera_info$keyframe_motion_args = normalize_keyframe_motion_args(
    selected_camera$keyframe_motion_args
  )
  camera_info$keyframes = if (is.null(selected_camera$keyframes)) {
    list()
  } else {
    lapply(seq_len(nrow(selected_camera$keyframes)), function(i) {
      as.list(selected_camera$keyframes[i, , drop = FALSE])
    })
  }
  debug_channel = scene_info$debug_channel # converted to numeric

  #Pathtrace Scene
  rgb_mat = if (isTRUE(selected_camera$variable_exposure)) {
    render_optical_exposure(
      selected_camera,
      frame,
      processed_scene,
      camera_info,
      scene_info,
      render_info
    )
  } else {
    render_scene_rcpp(
      scene = processed_scene,
      camera_info = camera_info,
      scene_info = scene_info,
      render_info = render_info
    )
  }
  screen_camera_info = attr(rgb_mat, "screen_camera_info")
  if (!is.null(screen_camera_info)) {
    camera_info$screen_camera_origin = screen_camera_info$origin
    camera_info$screen_camera_u = screen_camera_info$u
    camera_info$screen_camera_v = screen_camera_info$v
    camera_info$screen_camera_w = screen_camera_info$w
    camera_info$screen_camera_fov = screen_camera_info$fov
    camera_info$screen_camera_ortho_dimensions =
      screen_camera_info$ortho_dimensions
  }
  if (!is.null(attr(rgb_mat, "keyframes"))) {
    message(
      "Saving camera keyframes: Call `get_saved_keyframes()` function to return them."
    )
    keyframes = do.call(
      rbind,
      lapply(attr(rgb_mat, "keyframes"), as.data.frame)
    )
    assign("keyframes", keyframes, envir = ray_environment)
  }
  preview_exposure = attr(rgb_mat, "preview_exposure")
  if (is.null(preview_exposure)) {
    preview_exposure = 1
  }
  return_array = post_process_scene(
    rgb_mat,
    camera_info$iso,
    use_iso = FALSE,
    tonemap,
    debug_string,
    filename,
    plot_scene,
    bloom,
    new_page,
    transparent_background = transparent_background,
    auto_exposure = auto_exposure,
    verbose = verbose,
    screen_text = screen_text,
    screen_line = screen_line,
    camera_info = camera_info,
    screen_text_visible = attr(rgb_mat, "screen_text_visible"),
    screen_text_overlay = attr(rgb_mat, "screen_text_overlay"),
    screen_line_visible = attr(rgb_mat, "screen_line_visible"),
    screen_line_overlay = attr(rgb_mat, "screen_line_overlay"),
    exposure_adjustment = preview_exposure
  )
  print_time(verbose, "Post-processed image")
  attr(return_array, "bvh_build_seconds") = attr(rgb_mat, "bvh_build_seconds")
  attr(return_array, "bvh_build_count") = attr(rgb_mat, "bvh_build_count")
  attr(return_array, "trace_seconds") = attr(rgb_mat, "trace_seconds")
  attr(return_array, "animation_timing") = attr(rgb_mat, "animation_timing")
  attr(return_array, "texture_cache") = attr(rgb_mat, "texture_cache")
  attr(return_array, "wavefront") = attr(rgb_mat, "wavefront")
  attr(return_array, "timeline") = attr(rgb_mat, "timeline")

  return(invisible(return_array))
}
