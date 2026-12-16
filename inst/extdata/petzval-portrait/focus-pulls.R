# Rscript focus-pulls.R [output-directory] [width at 3:2] [samples] [lens IDs...]
# Requires rayrender, rayshader, tree3d, and ffmpeg with the libx264 encoder.
library(rayrender)
script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
examples = dirname(normalizePath(script))
source(file.path(examples, "portrait.R"))
args = commandArgs(trailingOnly = TRUE)
output = if (length(args)) args[1] else "focus-pulls"
width = if (length(args) > 1L) as.integer(args[2]) else 480L
samples = if (length(args) > 2L) as.integer(args[3]) else 96L
stopifnot(is.finite(width), width >= 96, is.finite(samples), samples >= 1)
ffmpeg = Sys.which("ffmpeg")
if (!nzchar(ffmpeg)) {
  stop("Install ffmpeg with the libx264 encoder to write MP4 clips.")
}
dir.create(output, recursive = TRUE, showWarnings = FALSE)
output = normalizePath(output)
catalog = camera_lenses_available()
ids = if (length(args) > 3L) {
  args[-(1:3)]
} else {
  unique(c("projector-swirl-75", "round-85", "split-petzval", catalog$lens))
}
stopifnot(all(ids %in% catalog$lens), !anyDuplicated(ids))
shots = catalog[match(ids, catalog$lens), ]
fps = 24L
# Half a second at each endpoint and 1.5 seconds in each direction.
t = (0:36) / 36
ease = (1 - cos(pi * t)) / 2
playback = c(
  rep(1L, 12L),
  seq_along(t),
  rep(length(t), 12L),
  rev(seq_along(t)[-c(1L, length(t))])
)
stopifnot(length(playback) == 96L)
set.seed(42)
scene = petzval_portrait_scene()

#' @param shot One catalog row.
#' @return Framing, optics, focus endpoints, and output file for the encoded clip.
#' @keywords internal
render_focus_pull = function(shot) {
  stage = tempfile("focus-frames-")
  dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  factor = (shot$focal_length / shot$film_size) / (85 / 55)
  origin = c(.1, 1.45 + .07 * factor, 2.93 * factor)
  target = c(.1, 1.45, 0)
  forward = (target - origin) / sqrt(sum((target - origin)^2))
  # Measure both subject planes along the camera axis from the film.
  near = sum((c(.1, 1.45, .05) - origin) * forward)
  far = sum((c(.1, 1.45, -2.40) - origin) * forward)
  profile = camera_lens(
    shot$lens,
    film_size = shot$film_size,
    focal_distance = near,
    filename = file.path(stage, "camera.rrlens")
  )
  optics = readRDS(profile)
  squeeze = if (is.null(optics$pupil)) 1 else optics$pupil[["squeeze"]]
  w = 2L * round(width * squeeze / 2)
  h = 2L * round(width / 3)
  f_number = optics$optics[["f_number"]]
  aperture = shot$aperture
  if (shot$lens == "meniscus") {
    aperture = aperture * f_number / 5.6
  }
  if (shot$lens == "split-petzval") {
    aperture = 15
  }
  iso = portrait_lens_iso(optics, f_number * shot$aperture / aperture)
  if (shot$lens == "split-petzval") {
    iso = 860
  }
  spp = if (shot$lens == "meniscus") 4L * samples else samples
  # Smooth in optical power so changes in defocus are distributed through the pull.
  focus = 1 / ((1 - ease) / near + ease / far)
  motion = generate_camera_motion(
    list(origin, origin),
    lookats = list(target, target),
    frames = length(t),
    type = "linear",
    progress = FALSE
  )
  motion$focal = focus
  motion$aperture = aperture
  set.seed(42)
  frames = render_animation(
    scene,
    camera_motion = motion,
    camera_description_file = profile,
    camera_scale = 2.6,
    film_size = shot$film_size,
    iso = iso,
    width = w,
    height = h,
    samples = spp,
    sample_method = if (spp > 256L) "sobol" else "sobol_blue",
    max_depth = 4,
    ambient_light = TRUE,
    backgroundhigh = "#397487",
    backgroundlow = "#456C63",
    tonemap = "hbd",
    bloom = FALSE,
    denoise = FALSE,
    min_variance = 0,
    preview = FALSE,
    progress = FALSE,
    plot_scene = FALSE,
    filename = file.path(stage, "frame-%03d.png"),
    async_write = FALSE,
    return_frames = FALSE
  )
  files = file.path(stage, sprintf("frame-%03d.png", seq_along(t)))
  stopifnot(length(frames) == length(t), all(file.size(files) > 0))
  # Reuse the exact rendered samples on the return pull for a seamless loop.
  ordered = file.path(stage, sprintf("loop-%03d.png", seq_along(playback)))
  linked = file.link(files[playback], ordered)
  if (any(!linked)) {
    stopifnot(all(file.copy(files[playback[!linked]], ordered[!linked])))
  }
  clip = tempfile(tmpdir = output, fileext = ".mp4")
  on.exit(unlink(clip), add = TRUE)
  status = system2(
    ffmpeg,
    c(
      "-nostdin",
      "-hide_banner",
      "-loglevel",
      "error",
      "-framerate",
      fps,
      "-start_number",
      1,
      "-i",
      shQuote(file.path(stage, "loop-%03d.png")),
      "-c:v",
      "libx264",
      "-preset",
      "fast",
      "-crf",
      17,
      "-pix_fmt",
      "yuv420p",
      "-movflags",
      "+faststart",
      shQuote(clip)
    )
  )
  stopifnot(status == 0L, file.size(clip) > 0)
  video = paste0(shot$lens, ".mp4")
  stopifnot(file.rename(clip, file.path(output, video)))
  backend = vapply(
    frames,
    function(frame) isTRUE(attr(frame, "wavefront")$used),
    logical(1)
  )
  data.frame(
    lens = shot$lens,
    design = shot$design,
    family = shot$family,
    video = video,
    focal_length_mm = shot$focal_length,
    film_mm = shot$film_size,
    aperture_mm = aperture,
    iso = iso,
    near_m = near,
    far_m = far,
    width = w,
    height = h,
    samples = spp,
    fps = fps,
    rendered_planes = length(t),
    frames = length(playback),
    backend = if (all(backend)) {
      "Metal"
    } else if (any(backend)) {
      "Mixed"
    } else {
      "CPU"
    }
  )
}

results = vector("list", nrow(shots))
for (i in seq_len(nrow(shots))) {
  message(sprintf("[%d/%d] %s", i, nrow(shots), shots$lens[i]))
  results[[i]] = render_focus_pull(shots[i, ])
}
settings = do.call(rbind, results)
utils::write.csv(settings, file.path(output, "settings.csv"), row.names = FALSE)
source(file.path(examples, "focus-reel.R"))
write_focus_gallery(settings, output, file.path(examples, "focus-player.html"))
