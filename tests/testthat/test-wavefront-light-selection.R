test_that("CPU NEE samples embedded mesh lights at their placed positions", {
  # Face the two tiny emitting triangles down towards the floor, outside the camera view.
  mesh = rayvertex::construct_mesh(
    vertices = rbind(
      c(-.01, 0, -.01),
      c(.01, 0, -.01),
      c(.01, 0, .01),
      c(-.01, 0, .01)
    ),
    indices = rbind(c(0L, 1L, 2L), c(0L, 2L, 3L)),
    material = rayvertex::material_list(emission = rep(30000, 3))
  )
  mesh = rayvertex::add_shape(
    mesh,
    rayvertex::construct_mesh(
      rbind(c(2, 0, 0), c(2.2, 0, 0), c(2, 0, .2)),
      matrix(0:2, 1)
    )
  )
  offset = c(1, 1.2, 0)
  receiver = xz_rect(xwidth = 5, zwidth = 5, material = diffuse("white"))
  render_floor = function(lamp) {
    set.seed(42)
    image = render_scene(
      add_object(receiver, lamp),
      integrator_type = "nee",
      lookfrom = c(0, 3, 0),
      lookat = c(0, 0, 0),
      camera_up = c(0, 0, 1),
      fov = 0,
      ortho_dimensions = c(.5, .5),
      width = 8,
      height = 8,
      samples = 512,
      sample_method = "sobol",
      max_depth = 2,
      min_variance = 0,
      clamp_value = Inf,
      ambient_light = FALSE,
      backgroundlow = "black",
      backgroundhigh = "black",
      tonemap = "raw",
      denoise = FALSE,
      bloom = FALSE,
      parallel = FALSE,
      preview = FALSE,
      plot_scene = FALSE,
      progress = FALSE
    )
    image[,, 1]
  }
  reference = render_floor(raymesh_model(
    mesh,
    x = 1,
    y = 1.2,
    importance_sample_lights = TRUE
  ))
  expect_gt(min(reference), .1)
  expect_equal(render_floor(raymesh_model(mesh, x = 1, y = 1.2)), reference)
  # Motion bounds change the light selection probabilities. At 512 samples the
  # two placements agree to within 1% despite sampling different triangles.
  placed = animate_objects(
    raymesh_model(mesh),
    start_position = offset,
    end_position = offset
  )
  expect_equal(render_floor(placed), reference, tolerance = .01)
  instanced = create_instances(raymesh_model(mesh), x = 1, y = 1.2)
  expect_equal(render_floor(instanced), reference, tolerance = .01)
  # Without direct sampling, most pixels miss these tiny emitters entirely.
  unsampled = raymesh_model(
    mesh,
    x = 1,
    y = 1.2,
    importance_sample_lights = FALSE
  )
  expect_lt(median(render_floor(unsampled)), .001)
})

test_that('Metal light BVHs preserve lighting from moving mesh instances', {
  skip_if_not_installed('rayvertex')
  source = raymesh_model(
    rayvertex::cube_mesh(),
    material = light(intensity = 3),
    override_material = TRUE
  )
  lamps = create_instances(
    source,
    x = c(-2, 0, 2),
    y = c(2, 3, 2),
    scale_x = c(.3, .5, .2),
    scale_y = c(.2, .3, .4),
    scale_z = c(.4, .3, .2)
  )
  render = function(moving, backend) {
    scene = if (moving) {
      animate_objects(
        lamps,
        end_position = c(.7, 0, 0),
        end_angle = c(0, 20, 0)
      )
    } else {
      lamps
    }
    scene = add_object(
      scene,
      xz_rect(xwidth = 10, zwidth = 10, material = diffuse('grey70'))
    ) |>
      add_infinite_light(disk_light(
        direction = c(-1, 2, 1),
        intensity = .2,
        angular_diameter = 30
      ))
    set.seed(191)
    image = suppressWarnings(render_scene(
      scene,
      integrator_type = backend,
      width = 24,
      height = 24,
      samples = 512,
      sample_method = 'sobol',
      lookfrom = c(0, 4, 7),
      lookat = c(0, 0, 0),
      fov = 40,
      aperture = 0,
      shutter_speed = 1,
      ambient_light = FALSE,
      max_depth = 3,
      min_variance = 0,
      preview = FALSE,
      plot_scene = FALSE,
      progress = FALSE,
      denoise = FALSE,
      bloom = FALSE,
      tonemap = 'raw'
    ))
    if (backend == 'metal' && !isTRUE(attr(image, 'wavefront')$used)) {
      expect_match(
        attr(image, 'wavefront')$fallback,
        'not enabled|device|macOS 11'
      )
      skip('Metal is unavailable')
    }
    image
  }
  for (moving in c(FALSE, TRUE)) {
    gpu = render(moving, 'metal')
    cpu = render(moving, 'nee')
    expect_equal(attr(gpu, 'wavefront')$discarded_paths, 0)
    expect_gt(attr(gpu, 'wavefront')$mesh_instances, 0)
    expect_lt(abs(mean(gpu[,, 1:3]) / mean(cpu[,, 1:3]) - 1), .04)
    # Exclude directly visible lamps from the floor-only transport comparison.
    floor = apply(cpu[,, 1:3], c(1, 2), max) < .8
    expect_lt(abs(mean(gpu[,, 1][floor]) / mean(cpu[,, 1][floor]) - 1), .04)
  }
})
