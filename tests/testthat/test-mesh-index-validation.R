# The model constructors only describe a scene. Force import and BVH construction.
render_index_mesh = function(scene) {
  set.seed(417)
  render_scene(
    scene,
    integrator_type = "nee",
    width = 16,
    height = 16,
    samples = 1,
    max_depth = 2,
    lookfrom = c(0, 0, 3),
    lookat = c(0, 0, 0),
    fov = 35,
    ambient_light = TRUE,
    tonemap = "raw",
    min_variance = 0,
    parallel = FALSE,
    preview = FALSE,
    plot_scene = FALSE,
    progress = FALSE,
    denoise = FALSE,
    bloom = FALSE
  )
}

index_vertices = rbind(c(-1, -1, 0), c(1, -1, 0), c(0, 1, 0))

test_that("default OBJ imports reject invalid vertex and normal references", {
  path = tempfile(fileext = ".obj")
  on.exit(unlink(path))
  vertices = c("v -1 -1 0", "v 1 -1 0", "v 0 1 0")

  writeLines(c(vertices, "f 1 2 4"), path)
  expect_error(
    render_index_mesh(obj_model(path)),
    "vertex index 3.*3 available.*face 1, corner 3"
  )

  writeLines(c(vertices, "vn 0 0 1", "f 1//1 2//1 3//2"), path)
  expect_error(
    render_index_mesh(obj_model(path)),
    "normal index 1.*1 available.*face 1, corner 3"
  )
})

test_that("OBJ rejects invalid references before shading or refinement", {
  path = tempfile(fileext = ".obj")
  on.exit(unlink(path))
  vertices = c("v -1 -1 0 1 0 0", "v 1 -1 0 0 1 0", "v 0 1 0 0 0 1")
  render = function(face, ...) {
    writeLines(c(vertices, "vn 0 0 1", "vt 0 0", face), path)
    render_index_mesh(obj_model(path, load_material = FALSE, ...))
  }
  expect_error(
    render("f 1 2 4", vertex_colors = TRUE),
    "[.]obj.*vertex index 3.*3 available.*face 1, corner 3"
  )
  expect_error(render("f 1 4 3", recalculate_normals = TRUE), "vertex index")
  expect_error(render("f -4 -2 -1"), "vertex index -4")
  expect_error(render("f 0 2 3"), "vertex index 0")
  expect_error(render("f 1 2"), "Incomplete OBJ face")
  expect_error(render("f 1 2 3 4"), "vertex index 4")
  expect_error(render("f 1 2 3 1 5"), "vertex index 5")
  expect_error(
    render("f 1//1 2//2 3//1", calculate_consistent_normals = TRUE),
    "normal index 1.*1 available.*corner 2"
  )
  expect_error(render("f 1//1 2//2 3//1", load_normals = FALSE), "normal index")
  expect_error(
    render("f 1/1 2/1 3/2", subdivision_levels = 1),
    "texture coordinate index 1.*1 available"
  )
  expect_error(
    render("f 1/1 2/2 3/1", vertex_colors = TRUE),
    "texture coordinate index"
  )
  # These relative references would both resolve to the omitted-index sentinel.
  expect_error(render("f 1//-2 2 3"), "normal index -2")
  expect_error(render("f 1/-2 2 3"), "texture coordinate index -2")
  writeLines(c(vertices, "f 1//1 2 3"), path)
  expect_error(
    render_index_mesh(obj_model(path)),
    "normal index 0.*0 available"
  )
  writeLines(c(vertices, "f 1/1 2 3"), path)
  expect_error(
    render_index_mesh(obj_model(path)),
    "texture coordinate index 0.*0 available"
  )
})

test_that("OBJ preserves independent, relative, missing and disabled attributes", {
  path = tempfile(fileext = ".obj")
  on.exit(unlink(path))
  render = function(face, attributes = NULL, ...) {
    writeLines(c("v -1 -1 0", "v 1 -1 0", "v 0 1 0", attributes, face), path)
    as.numeric(render_index_mesh(obj_model(path, load_material = FALSE, ...)))
  }
  bare = render("f 1 2 3")
  expect_true(all(is.finite(bare)))
  expect_equal(render("f -3 -2 -1"), bare)
  # Only the last normal is referenced. The consistency table must retain its ID.
  attrs = c("vn 1 0 0", "vn 0 0 1", "vt 0 0", "vt 1 0", "vt 0 1")
  indexed = render("f 1/3/2 2/1/2 3/2/2", attrs)
  expect_true(all(is.finite(indexed)))
  expect_equal(render("f -3/-1/-1 -2/-3/-1 -1/-2/-1", attrs), indexed)
  expect_equal(render("f 1//1 2//1 3//1", attrs, load_normals = FALSE), bare)
  expect_equal(render("f 1/1/1 2//1 3/2", attrs), bare)
  expect_true(all(is.finite(render(
    "f 1/1 2 3/2",
    attrs,
    subdivision_levels = 1
  ))))
  expect_true(all(is.finite(render(
    "f 1//1 2//1 3//1",
    "vn 0 0 1",
    recalculate_normals = TRUE
  ))))
  writeLines(
    c(
      "v -1 -1 0 1 0 0",
      "v 1 -1 0 0 1 0",
      "v 0 1 0 0 0 1",
      "vt 0 0",
      "f 1/1 2/1 3/1"
    ),
    path
  )
  expect_true(all(is.finite(render_index_mesh(obj_model(
    path,
    vertex_colors = TRUE
  )))))
})

test_that("vector displacement checks UV storage before computing tangents", {
  path = tempfile(fileext = ".obj")
  texture = tempfile(fileext = ".png")
  on.exit(unlink(c(path, texture)))
  png::writePNG(array(.5, c(2, 2, 3)), texture)
  writeLines(
    c("v -1 -1 0", "v 1 -1 0", "v 0 1 0", "vt 0 0", "f 1/1 2/1 3/1"),
    path
  )
  scene = obj_model(
    path,
    displacement_texture = texture,
    displacement_vector = TRUE
  )
  expect_error(render_index_mesh(scene), "UV coords.*vertices")
})

test_that("PLY checks each face and its zero-based indices", {
  path = tempfile(fileext = ".ply")
  on.exit(unlink(path))
  render = function(faces, ...) {
    writeLines(
      c(
        "ply",
        "format ascii 1.0",
        "element vertex 5",
        "property float x",
        "property float y",
        "property float z",
        paste("element face", length(faces)),
        "property list uchar int vertex_indices",
        "end_header",
        "-1 -1 0",
        "1 -1 0",
        "1 0 0",
        "0 1 0",
        "-1 0 0",
        faces
      ),
      path
    )
    render_index_mesh(ply_model(path, ...))
  }
  expect_error(
    render("3 0 1 5", recalculate_normals = TRUE),
    "[.]ply.*vertex index 5.*face 1"
  )
  expect_error(render("3 0 -1 4", subdivision_levels = 1), "vertex index -1")
  expect_error(render(c("3 0 1 2", "2 2 3")), "incomplete PLY face 2")
  expect_error(render("5 0 1 2 3 5"), "vertex index 5.*face 1")
  expect_true(all(is.finite(render("3 0 1 4"))))
  expect_true(all(is.finite(render("5 0 1 2 3 4"))))
})

test_that("mesh3d checks shared indices, triangle width and attribute rows", {
  mesh = structure(
    list(vb = rbind(t(index_vertices), 1), it = matrix(1:3, 3)),
    class = c("mesh3d", "shape3d")
  )
  render = function(...) {
    render_index_mesh(mesh3d_model(utils::modifyList(mesh, list(...))))
  }
  expect_true(all(is.finite(render())))
  expect_error(render(it = matrix(c(1, 2, 4), 3)), "mesh3d.*vertex index 3")
  expect_error(render(it = matrix(c(0, 2, 3), 3)), "mesh3d.*vertex index -1")
  expect_error(render(it = matrix(1:2, 2)), "three vertex indices")
  expect_error(render(normals = matrix(1, 3, 2)), "normal index 2")
  expect_error(
    render(texcoords = matrix(1, 2, 2)),
    "texture coordinate index 2"
  )
  expect_error(render(normals = matrix(1, 2, 3)), "columns for normal")
  expect_error(
    render(material = list(color = matrix(1, 2, 3))),
    "vertex colors"
  )
  expect_true(all(is.finite(render(material = list(color = "red")))))
})

test_that("raymesh validates local references before shape offsets even without R validation", {
  skip_if_not_installed("rayvertex")
  single = rayvertex::construct_mesh(
    index_vertices,
    matrix(0:2, 1),
    normals = matrix(c(0, 0, 1), 1),
    norm_indices = matrix(0L, 1, 3),
    texcoords = rbind(c(0, 0), c(1, 0), c(0, 1)),
    tex_indices = matrix(2:0, 1)
  )
  mesh = single
  for (field in names(mesh)) {
    mesh[[field]] = rep(single[[field]], 2)
  }
  mesh$vertices[[2]][, 1] = mesh$vertices[[2]][, 1] + 3
  render = function(field, value, shape = 1L) {
    mesh$shapes[[shape]][[field]] = value
    render_index_mesh(raymesh_model(mesh, validate_mesh = FALSE))
  }
  expect_error(
    render("indices", matrix(c(0, 1, 3), 1)),
    "shape 1.*vertex index 3"
  )
  expect_error(
    render("indices", matrix(c(-1, 1, 2), 1), 2),
    "shape 2.*vertex index -1"
  )
  expect_error(render("norm_indices", matrix(1L, 1, 3)), "normal index 1")
  expect_error(
    render("tex_indices", matrix(3L, 1, 3)),
    "texture coordinate index 3"
  )
  expect_error(
    render("tex_indices", matrix(-2L, 1, 3), 2),
    "texture coordinate index -2"
  )
  expect_error(
    render("norm_indices", matrix(0L, 1, 2)),
    "normal index and flag counts"
  )
  expect_error(
    render("tex_indices", matrix(0L, 2, 3)),
    "texture coordinate index and flag counts"
  )
  expect_error(
    render("has_vertex_tex", logical()),
    "texture coordinate index and flag counts"
  )
  expect_error(render("material_ids", integer()), "material ID count")
  expect_error(render("material_ids", 1L), "material index 1")
  expect_true(all(is.finite(render("norm_indices", matrix(c(-1, 0, 0), 1), 2))))
  expect_true(all(is.finite(render("tex_indices", matrix(c(-1, 1, 2), 1), 2))))
})
