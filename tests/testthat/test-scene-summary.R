test_that("scene summaries count emissive rows independently of sampling", {
  expect_equal(count_scene_lights(sphere()), 0)
  expect_equal(count_scene_lights(sphere(material = openpbr())), 0)

  emitter = sphere(material = light(importance_sample = FALSE))
  spotlight = sphere(y = 2, material = light(spotlight_focus = c(0, 0, 0)))
  glowing = sphere(material = openpbr(emission_luminance = 2))
  expect_equal(count_scene_lights(emitter), 1)
  expect_equal(count_scene_lights(spotlight), 1)
  expect_equal(count_scene_lights(glowing), 1)
})

test_that("scene summaries add attached lights to emissive objects", {
  scene = sphere() |> add_light(point_light())
  expect_equal(count_scene_lights(scene), 1)

  scene = scene |> add_infinite_light(disk_light())
  expect_equal(count_scene_lights(scene), 2)

  scene = scene |>
    add_object(sphere(material = light())) |>
    add_object(sphere(material = light()))
  expect_equal(count_scene_lights(scene), 4)
})

test_that("material printing and pillar labels use material names", {
  spotlight = light(spotlight_focus = c(0, 0, 0))
  withr::local_options(list(cli.num_colors = 1L))
  expect_output(print(light()), "type: light")
  expect_output(print(spotlight), "type: spotlight")
  expect_equal(format_pillar(spotlight), "<spotlight>")
})
