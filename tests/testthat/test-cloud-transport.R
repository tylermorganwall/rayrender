test_that("large density grids preserve optical depth across narrow layers", {
  # Pixel-center interpolation integrates each interior plane over 1/128
  # of the slab. The peaks force many rejected density samples.
  density = array(.125, c(128, 64, 128))
  density[,, seq(4, 128, by = 8)] = 6.125
  slab = set_medium(
    cube(width = 2),
    grid_medium(
      density,
      sigma_a = 1,
      sigma_s = 0,
      bounds = rbind(rep(-1, 3), rep(1, 3)),
      haze = FALSE
    )
  )
  for (backend in c("nee", "metal")) {
    set.seed(513)
    image = suppressWarnings(render_scene(
      slab,
      integrator_type = backend,
      width = 24,
      height = 24,
      samples = 64,
      sample_method = "sobol",
      parallel = FALSE,
      preview = FALSE,
      plot_scene = FALSE,
      progress = FALSE,
      denoise = FALSE,
      bloom = FALSE,
      min_variance = 0,
      lookfrom = c(0, 0, 4),
      lookat = c(0, 0, 0),
      fov = 0,
      ortho_dimensions = c(1, 1),
      ambient_light = TRUE,
      backgroundlow = "white",
      backgroundhigh = "white",
      max_depth = 1,
      tonemap = "raw"
    ))
    if (backend == "metal") {
      report = attr(image, "wavefront")
      if (!isTRUE(report$used)) {
        expect_match(report$fallback, "not enabled|device|macOS 11")
        break
      }
      expect_equal(report$discarded_paths, 0)
      expect_equal(report$completed_samples, 64)
    }
    expect_lt(abs(mean(image[,, 1:3]) - exp(-2 * mean(density))), .015)
  }
})
