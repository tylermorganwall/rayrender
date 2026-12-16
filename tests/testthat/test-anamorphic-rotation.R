test_that("turning a fitted adapter regenerates its directional ghost calibration", {
  bare = camera_lens(
    "petzval",
    film_size = 40 * sqrt(2),
    focal_distance = 2.95
  )
  horizontal = camera_lens(
    bare,
    adapter = lens_adapter_anamorphic("horizontal"),
    ghosts = TRUE
  )
  vertical = readRDS(camera_lens(
    horizontal,
    adapter = lens_adapter_anamorphic("vertical")
  ))
  fresh = readRDS(camera_lens(
    bare,
    adapter = lens_adapter_anamorphic("vertical"),
    ghosts = TRUE
  ))
  expect_identical(vertical$ghosts$map, fresh$ghosts$map)
  expect_false(identical(readRDS(horizontal)$ghosts$map, vertical$ghosts$map))
})

test_that("matched Petzval camera rays rotate in the native exact and hybrid paths", {
  skip_if_not(
    exists("audit_primary", envir = asNamespace("rayrender"), inherits = FALSE),
    "Uses the isolated optics-audit build"
  )
  p = readRDS(camera_lens(
    "petzval",
    film_size = 40 * sqrt(2),
    focal_distance = 2.95
  ))
  lens = p$prescription
  attr(lens, "polynomial_optics") = p$coefficients
  input = rbind(c(1, .5, 2, .7), c(-3, 2, 1, -.4), c(.4, -.8, -1.7, 1.1))
  rotate = function(m) cbind(-m[, 2], m[, 1], -m[, 4], m[, 3])
  for (fit in c(FALSE, TRUE)) {
    h = audit_primary(lens, input, 2.95, 7, 1L, fit)
    v = audit_primary(lens, rotate(input), 2.95, 7, 2L, fit)
    expect_equal(h[, 1], v[, 1])
    keep = h[, 1] == 1
    expect_true(any(keep))
    expect_equal(
      rotate(h[keep, 4:7, drop = FALSE]),
      v[keep, 4:7, drop = FALSE],
      tolerance = 2e-6,
      ignore_attr = TRUE
    )
  }
})

test_that("the fitted triplet preserves total internal reflection at the front converter surface", {
  skip_if_not(
    exists("audit_primary", envir = asNamespace("rayrender"), inherits = FALSE),
    "Uses the isolated optics-audit build"
  )
  p = readRDS(camera_lens(
    "triplet",
    film_size = 40 * sqrt(2),
    focal_distance = 2.95
  ))
  lens = p$prescription
  attr(lens, "polynomial_optics") = p$coefficients
  # Film x/y followed by rear-vertex-plane x/y, in mm. The double-precision
  # reference has cos(theta_t)^2 = -4.74e-5 at front surface 1.
  ray = matrix(
    c(
      -1.42465176433325,
      -16.7306914431602,
      .737866530936441,
      -7.19802757380522
    ),
    nrow = 1
  )
  exact = audit_primary(lens, ray, 2.95, 7, 2L, FALSE)
  hybrid = audit_primary(lens, ray, 2.95, 7, 2L, TRUE)
  expect_equal(exact[1, 1], 0)
  expect_equal(hybrid[1, 1], exact[1, 1])
})
