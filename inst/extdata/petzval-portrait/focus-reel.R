# Combine finished focus-pull clips into a four-up comparison.
# Rscript focus-reel.R [directory containing settings.csv and the MP4s]

#' @param settings The completed render settings.
#' @param output Directory containing the lens clips.
#' @param template_file Path to the comparison player template.
#' @return Invisibly returns the gallery index path.
#' @keywords internal
write_focus_gallery = function(settings, output, template_file) {
  write_focus_reel(settings, output)
  temp = tempfile(tmpdir = output, fileext = ".html")
  on.exit(unlink(temp), add = TRUE)
  lens_options = sprintf(
    '<option value="%s" data-near="%.9f" data-far="%.9f">%s</option>',
    settings$lens,
    settings$near_m,
    settings$far_m,
    settings$design
  )
  template = readLines(template_file)
  writeLines(
    sub(
      "<!-- LENSES -->",
      paste(lens_options, collapse = "\n"),
      template,
      fixed = TRUE
    ),
    temp
  )
  index = file.path(output, "index.html")
  stopifnot(file.rename(temp, index))
  invisible(index)
}

#' @param shots The settings table written by focus-pulls.R.
#' @param output Directory containing the lens clips.
#' @return The path of the combined MP4.
#' @keywords internal
write_focus_reel = function(shots, output) {
  stopifnot(nrow(shots) > 0L, all(shots$fps == 24L), all(shots$frames == 96L))
  # Put lenses with related highlights or focal surfaces on the same page.
  order = c(
    "round-85",
    "projector-swirl-75",
    "biotar-swirl-58",
    "petzval-vortex-85",
    "petzval",
    "split-petzval",
    "tilt-shift-45",
    "swing-90",
    "50mm",
    "anamorphic-133",
    "anamorphic-160",
    "anamorphic-2x",
    "cat-eye-85",
    "bubble-triplet-100",
    "smooth-focus-100",
    "reflex-250",
    "sweet-spot-50",
    "soft-focus-85",
    "meniscus",
    "sieve-90",
    "star-80",
    "heart-80",
    "diamond-50",
    "triangle-50",
    "hexagon-50",
    "triplet",
    "fast-normal",
    "tessar",
    "fisheye",
    "wide",
    "zoom",
    "telephoto"
  )
  ids = union(intersect(order, shots$lens), shots$lens)
  shots = shots[match(ids, shots$lens), ]
  stage = tempfile("focus-reel-")
  dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  ffmpeg = Sys.which("ffmpeg")
  stopifnot(nzchar(ffmpeg))
  tile_w = 480L
  tile_h = 320L
  label_h = 46L
  header_h = 42L
  h = header_h + 2L * (tile_h + label_h)
  w = tile_w * 2L
  pages = split(seq_len(nrow(shots)), (seq_len(nrow(shots)) - 1L) %/% 4L)
  page_files = sprintf("page-%02d.mp4", seq_along(pages))
  for (i in seq_along(pages)) {
    batch = shots[pages[[i]], ]
    labels = file.path(stage, "labels.png")
    grDevices::png(labels, width = w, height = h, bg = "#151B19")
    tryCatch(
      {
        graphics::par(mar = rep(0, 4), xaxs = "i", yaxs = "i", fg = "white")
        graphics::plot.new()
        graphics::plot.window(xlim = c(0, w), ylim = c(h, 0))
        graphics::text(
          12,
          header_h / 2,
          "Rayperson to Christmas lights and back",
          adj = c(0, .5),
          col = "white",
          cex = 1.28
        )
        graphics::text(
          w - 12,
          header_h / 2,
          sprintf("%d / %d", i, length(pages)),
          adj = c(1, .5),
          col = "#AFBDB4"
        )
        for (j in seq_len(nrow(batch))) {
          x = (j - 1L) %% 2L * tile_w
          y = header_h + (j - 1L) %/% 2L * (tile_h + label_h) + tile_h
          graphics::text(
            x + 10,
            y + 15,
            batch$design[j],
            adj = c(0, .5),
            cex = 1.28,
            col = "white"
          )
          graphics::text(
            x + 10,
            y + 34,
            sprintf(
              "%g mm   |   %.2f to %.2f m",
              batch$focal_length_mm[j],
              batch$near_m[j],
              batch$far_m[j]
            ),
            adj = c(0, .5),
            col = "#C0CDC3",
            cex = .94
          )
        }
      },
      finally = grDevices::dev.off()
    )
    inputs = c("-loop", 1, "-framerate", 24, "-i", shQuote(labels))
    filters = "[0:v]setsar=1[base0]"
    for (j in seq_len(nrow(batch))) {
      inputs = c(inputs, "-i", shQuote(file.path(output, batch$video[j])))
      x = (j - 1L) %% 2L * tile_w
      y = header_h + (j - 1L) %/% 2L * (tile_h + label_h)
      filters = c(
        filters,
        sprintf(
          "[%d:v]scale=%d:%d:force_original_aspect_ratio=decrease:force_divisible_by=2,pad=%d:%d:(ow-iw)/2:(oh-ih)/2,setsar=1[v%d]",
          j,
          tile_w,
          tile_h,
          tile_w,
          tile_h,
          j
        ),
        sprintf(
          "[base%d][v%d]overlay=%d:%d:shortest=1[base%d]",
          j - 1L,
          j,
          x,
          y,
          j
        )
      )
    }
    status = system2(
      ffmpeg,
      c(
        "-nostdin",
        "-hide_banner",
        "-loglevel",
        "error",
        inputs,
        "-filter_complex",
        shQuote(paste(filters, collapse = ";")),
        "-map",
        shQuote(sprintf("[base%d]", nrow(batch))),
        "-frames:v",
        96,
        "-an",
        "-c:v",
        "libx264",
        "-preset",
        "fast",
        "-crf",
        18,
        "-pix_fmt",
        "yuv420p",
        shQuote(file.path(stage, page_files[i]))
      )
    )
    stopifnot(status == 0L)
  }
  listfile = file.path(stage, "pages.ffconcat")
  writeLines(c("ffconcat version 1.0", paste("file", page_files)), listfile)
  tmp = tempfile(tmpdir = output, fileext = ".mp4")
  on.exit(unlink(tmp), add = TRUE)
  status = system2(
    ffmpeg,
    c(
      "-nostdin",
      "-hide_banner",
      "-loglevel",
      "error",
      "-f",
      "concat",
      "-i",
      shQuote(listfile),
      "-c",
      "copy",
      "-movflags",
      "+faststart",
      shQuote(tmp)
    )
  )
  file = file.path(output, "all-lenses.mp4")
  stopifnot(status == 0L, file.rename(tmp, file))
  file
}
if (sys.nframe() == 0L) {
  args = commandArgs(trailingOnly = TRUE)
  output = normalizePath(if (length(args)) args[1] else "focus-pulls")
  script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  template_file = file.path(dirname(normalizePath(script)), "focus-player.html")
  write_focus_gallery(
    utils::read.csv(file.path(output, "settings.csv")),
    output,
    template_file
  )
}
