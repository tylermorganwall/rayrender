test_that("mesh3d renders missing normals and UVs with the default attributes", {
  mesh = structure(
    list(
      vb = rbind(
        c(-1, 0, 0, 0, 1, 1),
        c(-1, -1, 1, -1, -1, 1),
        rep(0, 6)
      ),
      it = matrix(1:6, nrow = 3)
    ),
    class = "mesh3d"
  )
  explicit = mesh
  explicit$normals = matrix(rep(c(0, 0, 1), 6), nrow = 3)
  explicit$texcoords = matrix(rep(c(0, 0, 1, 0, 1, 1), 2), nrow = 2)

  for (channel in c("normals", "uv")) {
    render = function(shape) {
      set.seed(57)
      render_scene(
        mesh3d_model(shape),
        lookfrom = c(0, 0, 3), lookat = c(0, 0, 0),
        fov = 0, ortho_dimensions = c(3, 3),
        width = 24, height = 24, samples = 1,
        debug_channel = channel, parallel = FALSE,
        plot_scene = FALSE, progress = FALSE, denoise = FALSE
      )
    }
    expected = render(explicit)
    actual = render(mesh)
    expect_true(all(is.finite(actual)))
    expect_gt(max(actual), 0)
    expect_equal(actual, expected, tolerance = 1e-7)
  }
})
