# From the repository root, run:
# Rscript inst/extdata/petzval-portrait/portrait.R
# Optional arguments set the output path and the lens-and-film scale, e.g.
# Rscript inst/extdata/petzval-portrait/portrait.R portrait.jpg 2.6
# The second image, suffixed "-lights", focuses on the nearest strand.
# All scene dimensions are in metres.

library(rayrender)

petzval_portrait_scene = function() {
  person_file = system.file(
    "extdata",
    "raypeople",
    "person_woman_stop_one_hand.txt",
    package = "rayshader",
    mustWork = TRUE
  )
  scene = obj_model(
    person_file,
    load_material = FALSE,
    # Shade each triangle with its geometric face normal.
    load_normals = FALSE,
    calculate_consistent_normals = FALSE,
    angle = c(0, 25, 0),
    material = diffuse("#CE8A62")
  ) |>
    add_object(xz_rect(xwidth = 60, zwidth = 60, material = diffuse("#463F2B")))

  # Stagger the canopy at different distances so the gaps and trunks give
  # the portrait a sense of depth even where the highlights overlap.
  grove = data.frame(
    x = c(-1.65, 1.8, -1.05, 0.95, 0.0, -2.8, 2.8, 0.35, -1.8),
    z = c(-4.4, -5.1, -7.3, -7.9, -9.3, -10, -10.5, -12.4, -12.8),
    height = c(2.6, 2.9, 2.4, 2.1, 1.9, 4.0, 3.1, 3.7, 3.5),
    width = c(1.35, 1.55, 1.2, 1.0, 0.95, 1.8, 1.5, 1.4, 1.7),
    crown = c(
      "oval",
      "weeping",
      "pyramidal2",
      "oval",
      "columnar",
      "pyramidal1",
      "spreading1",
      "pyramidal2",
      "columnar"
    ),
    foliage = c("#365845", "#496646", "#748463")
  )
  for (i in seq_len(nrow(grove))) {
    mesh = tree3d::tree_mesh(
      crown_type = grove$crown[i],
      position = c(grove$x[i], 0, grove$z[i]),
      angle = i * 37,
      tree_height = grove$height[i],
      crown_width = grove$width[i],
      trunk_height_ratio = 0.22,
      crown_color = grove$foliage[i],
      trunk_color = "#795D45",
      ambient_intensity = 0
    )
    scene = add_object(scene, raymesh_model(mesh))
  }

  # Each row describes both ends of a garland and how far its middle sags.
  strands = data.frame(
    x1 = c(-1.8, -2.0, -2.7, -2.8, -3.2, -3.4, -3.8),
    x2 = c(1.9, 2.4, 2.5, 3.0, 3.4, 3.8, 4.0),
    y1 = c(2.45, 1.20, 2.85, 1.80, 1.55, 3.30, 2.35),
    y2 = c(2.15, 1.85, 1.70, 3.00, 1.25, 2.90, 2.60),
    z1 = c(-2.2, -3.5, -4.0, -4.8, -5.8, -7.3, -8.6),
    z2 = c(-2.6, -3.0, -4.6, -5.7, -6.7, -7.8, -9.6),
    sag = c(0.44, 0.36, 0.55, 0.52, 0.65, 0.75, 0.30)
  )
  for (i in seq_len(nrow(strands))) {
    scene = add_object(scene, christmas_light_strand(strands[i, ], i))
  }
  # Use visible 5 cm bulbs for the key and rim lights. Divide each light's
  # radiant intensity by its projected area to get the surface radiance.
  bulb_radius = 0.025
  projected_area = pi * bulb_radius^2
  scene |>
    add_object(sphere(
      x = -2.0,
      y = 3.3,
      z = 2.2,
      radius = bulb_radius,
      material = light("#FFE2BB", intensity = 52 / projected_area)
    )) |>
    add_object(sphere(
      x = 2.5,
      y = 3.2,
      z = -2,
      radius = bulb_radius,
      material = light("#DFE8BC", intensity = 35 / projected_area)
    ))
}

#' @param strand One row of garland endpoints and sag, in metres.
#' @param offset Offset into the repeating sequence of bulb colors.
#' @return A rayrender scene fragment containing the cord, sockets, and bulbs.
#' @keywords internal
christmas_light_strand = function(strand, offset) {
  start = c(strand$x1, strand$y1, strand$z1)
  end = c(strand$x2, strand$y2, strand$z2)
  span = end - start
  # These cubic control points reproduce a parabolic sag of strand$sag at t=0.5.
  drop = c(0, 4 * strand$sag / 3, 0)
  cord = diffuse("#183327")
  wire = bezier_curve(
    start,
    start + span / 3 - drop,
    end - span / 3 - drop,
    end,
    width = 0.005,
    material = cord
  )
  count = ceiling(sqrt(sum(span^2)) / 0.15)
  t = (seq_len(count) - 0.5) / count
  x = start[1] + t * span[1]
  y = start[2] + t * span[2] - 4 * strand$sag * t * (1 - t)
  z = start[3] + t * span[3]
  sockets = create_instances(
    cylinder(radius = 0.006, length = 0.016, material = cord),
    x = x,
    y = y - 0.008,
    z = z
  )
  colors = c("#FF0302", "#FF9D07", "#03EB21", "#152BFF", "#FFDBC0")
  color_index = (seq_len(count) + offset - 2L) %% length(colors) + 1L
  bulbs = lapply(seq_along(colors), function(i) {
    take = color_index == i
    bulb = sphere(
      radius = 0.017,
      material = light(colors[i], intensity = 30)
    )
    create_instances(bulb, x = x[take], y = y[take] - 0.032, z = z[take])
  })
  wire |> add_object(sockets) |> add_object(do.call(rbind, bulbs))
}

#' @param profile A loaded photographic lens profile.
#' @param f_number Default `profile$optics[["f_number"]]`. Shooting f-number.
#' @return ISO used for the Christmas-light portrait with this aperture.
#' @keywords internal
portrait_lens_iso = function(profile, f_number = profile$optics[["f_number"]]) {
  p = profile$pupil
  transmission = 1
  if (!is.null(p)) {
    # Approximate the open area of each shaped stop at full aperture.
    plate_area = switch(
      as.character(p["shape"]),
      "-3" = .42,
      "-2" = .73,
      "-1" = .42,
      "3" = .414,
      "4" = .637,
      "6" = .827,
      1
    )
    transmission = plate_area * (1 - p["obstruction"]^2) / p["squeeze"]
    if (p["apodization"] > 0) {
      transmission = transmission *
        (-expm1(-p["apodization"]) / p["apodization"])
    }
  }
  round(500 * (f_number / 3.4)^2 / transmission)
}

render_petzval_portrait = function(
  scene,
  lens,
  output,
  focus_distance,
  width = 840,
  height = 560,
  samples = 256,
  bokeh_scale = 2.6,
  film_size = 55,
  aperture = 19.7,
  iso = 500,
  lookfrom = c(0.10, 1.52, 2.93)
) {
  set.seed(42)
  render_scene(
    scene,
    filename = output,
    camera_description_file = lens,
    lookfrom = lookfrom,
    lookat = c(0.10, 1.45, 0),
    focal_distance = focus_distance,
    # Scale the lens and film together for larger defocus at similar framing.
    # A scale of 1 uses the original 85 mm lens. The 55 mm diagonal includes
    # the outer field where the highlight orientation changes most.
    camera_scale = bokeh_scale,
    film_size = film_size,
    aperture = aperture,
    width = width,
    height = height,
    samples = samples,
    sample_method = if (prod(samples) > 256) "sobol" else "sobol_blue",
    max_depth = 4,
    ambient_light = TRUE,
    backgroundhigh = "#397487",
    backgroundlow = "#456C63",
    iso = iso,
    tonemap = "hbd",
    bloom = FALSE,
    denoise = FALSE,
    preview = FALSE,
    plot_scene = FALSE
  )
}

if (sys.nframe() == 0L) {
  args = commandArgs(trailingOnly = TRUE)
  output = if (length(args)) args[1] else "petzval-portrait.jpg"
  bokeh_scale = if (length(args) >= 2L) as.numeric(args[2]) else 2.6
  if (!is.finite(bokeh_scale) || bokeh_scale <= 0) {
    stop("The lens-and-film scale must be a positive number.", call. = FALSE)
  }
  lights_output = paste0(
    tools::file_path_sans_ext(output),
    "-lights.",
    tools::file_ext(output)
  )
  lens = camera_lens("petzval", film_size = 55, focal_distance = 2.88)
  scene = petzval_portrait_scene()
  render_petzval_portrait(
    scene,
    lens,
    output,
    focus_distance = 2.88,
    bokeh_scale = bokeh_scale
  )
  render_petzval_portrait(
    scene,
    lens,
    lights_output,
    focus_distance = 5.33,
    bokeh_scale = bokeh_scale
  )
}
