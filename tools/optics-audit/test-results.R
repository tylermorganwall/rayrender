# test_file() sets the working directory to this file's directory.
audit_table = function(name) {
  read.csv(file.path("results", paste0(name, ".csv")))
}

test_that("both objectives project and rotate on the same physical gate", {
  m = audit_table("six_configurations")
  expect_equal(nrow(m), 6L)
  expect_equal(
    sort(m$raw_magnification),
    sort(rep(c(1 / 1.5, 1, 1.5), 2)),
    tolerance = .012
  )
  expect_true(all(abs(m$display_magnification - 1) < .012))
  bare = m[m$axis == "none", ]
  expect_true(all(abs(c(bare$near_display_q, bare$far_display_q) - 1) < .001))
  h = m[m$axis == "horizontal", ]
  v = subset(m, axis == "vertical")
  v = v[match(h$base, v$base), ]
  for (name in c("near_display_q", "far_display_q")) {
    expect_equal(v[[name]] * h[[name]], c(1, 1), tolerance = 1e-10)
  }
  sym = audit_table("direct_symmetry")
  expect_setequal(sym$check, c("rotate_H_to_V", "mirror"))
  expect_lt(max(sym$centroid_px), 1e-8)
  expect_lt(max(sym$cov_rel, sym$flux_rel, sym$normalized_L1), 1e-8)
  expect_equal(max(sym$clip_fraction), 0)
  expect_lt(max(sym$stop_mm), 1e-8)
  expect_lt(max(audit_table("display_flux")$relative), 1e-10)
})

test_that("finite points survive native inverse shooting at the measured pupil", {
  m = audit_table("primary_psf")
  expect_equal(nrow(m), 72L)
  expect_equal(max(m$clip_fraction, m$discarded_fraction), 0)
  expect_lt(max(m$centroid_px), .01)
  expect_lt(max(m$cov_rel), .002)
  expect_lt(max(m$normalized_L1), .001)
})

test_that("transmitted ghosts take their selected reflections and rotate with the optics", {
  paths = audit_table("surface_sequences")
  expect_equal(nrow(paths), 734L)
  passed = paths[paths$transmitted == 1, ]
  expect_identical(passed$observed, passed$planned)
  for (metric in c("ghost_symmetry", "field_ghosts")) {
    s = audit_table(metric)
    s = s[s$check != "reference", ]
    expect_gt(sum(is.finite(s$cov_rel)), 100)
    expect_equal(max(s$clip_fraction), 0)
    expect_lt(
      max(s$centroid_px, s$cov_rel, s$flux_rel, s$normalized_L1, na.rm = TRUE),
      1e-8
    )
  }
  iris = audit_table("stop_symmetry")
  expect_equal(max(iris$clip), 0)
  expect_lt(max(iris$xy_mm, na.rm = TRUE), 1e-8)
  ridge = audit_table("streak")
  for (channel in unique(ridge$component)) {
    a = ridge[ridge$component == channel, ]
    expect_equal(
      (a$ridge_deg[a$axis == "vertical"] -
        a$ridge_deg[a$axis == "horizontal"]) %%
        180,
      90,
      tolerance = 1e-8
    )
  }
})

test_that("ghost fits preserve film placement and irradiance on the public raster", {
  fields = audit_table("field_ghosts")
  main = audit_table("ghost_reference")
  expect_gt(sum(main$used_fit), 0)
  expect_equal(max(fields$clip_fraction, main$clip_fraction), 0)
  m = audit_table("registration")
  expect_equal(nrow(m), 18L)
  expect_lt(max(m$centroid_px), .01)
  expect_lt(max(m$cov_rel, m$normalized_L1), .001)
  expect_lt(max(m$flux_rel), .0001)
  disk = audit_table("disk_rgb")
  rgb = disk[disk$ap == 19.7, ]
  expect_equal(nrow(rgb), 3L)
  expect_true(all(abs(rgb$R - 1 / .65) < 1e-6 & abs(rgb$B - .25 / .65) < 1e-6))
})

test_that("the two displayed ghost IDs agree with the independently logged pair flux", {
  plates = readRDS(file.path("results", "plates-linear.rds"))
  shapes = audit_table("ghost_shapes")
  for (axis in c("horizontal", "vertical")) {
    p = plates[[paste("petzval", axis)]]
    for (id in c(3, 45)) {
      low = shapes[
        shapes$base == "petzval" &
          shapes$axis == axis &
          shapes$ap == 19.7 &
          shapes$mode == "exact" &
          shapes$pair == id,
      ]
      high = sum(as.matrix(p[[paste0("pair", id, "_display")]]))
      expect_equal(nrow(low), 1L)
      expect_lt(abs(low$flux / high - 1), .05)
    }
  }
})

test_that("finite garland emitters retain their opposite tilts and higher sampling resolves the direct flux", {
  a = audit_table("garland")
  expect_equal(nrow(a), 4L)
  expect_true(all(a$q < 1))
  expect_true(all(a$angle_deg[a$target == "cool"] < -70))
  expect_true(all(a$angle_deg[a$target == "warm"] > 75))
  r = audit_table("image_convergence")
  expect_equal(r$samples, c(512, 8192))
  expect_lt(r$flux_rel[2], .01)
  expect_lt(r$centroid_px[2], .03)
})
