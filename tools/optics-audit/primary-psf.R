source("tools/optics-audit/bench.R")
for (base in c("triplet", "petzval")) {
  for (axis in c("none", "horizontal", "vertical")) {
    p = readRDS(make_profile(base, axis))
    desc = p$prescription
    attr(desc, "polynomial_optics") = p$coefficients
    a = match(axis, c("none", "horizontal", "vertical")) - 1L
    A = assembly(p, axis)
    rear = sensor_gap(p, 7)
    z = rear + tail(A[, 2], 1)
    buf = list()
    for (n in sizes) {
      for (target in c("near", "far", "unequal")) {
        d = if (target == "near") 900 else 9000
        angle = if (target == "unequal") c(.173, .0865) else c(0, 0)
        Q = if (a == 2) R90 else I
        angle = as.numeric(Q %*% angle)
        targetXY = -(d - z) * angle
        inc = incident(A, turn(pupil(n, A[1, 5] / 2), Q), angle, d, z)
        m = audit_reference(A, inc$input, seq_len(nrow(A)), 3.5)
        s = spot(m, rear, inc$weight)
        hit = which(s[, 1] > 0)
        original = cbind(s[hit, 2:3], m[hit, 2:3])
        shoot = function(film, fit) {
          r = rayrender:::audit_primary(desc, film, focus, 7, a, fit)
          list(pass = r[, 1] == 1, target = r[, 4:5] - (d - z) * r[, 6:7])
        }
        for (mode in c("exact", "hybrid")) {
          film = original
          valid = rep(TRUE, length(hit))
          fit = mode == "hybrid"
          # Hold the rear-plane crossing fixed; solve the two film coordinates
          # that hit the same physical finite point. All backends use the same
          # independent entrance quadrature and weights for this shape comparison.
          for (j in 1:2) {
            b = shoot(film, fit)
            step = .00025
            dx = film
            dx[, 1] = dx[, 1] + step
            dy = film
            dy[, 2] = dy[, 2] + step
            bx = shoot(dx, fit)
            by = shoot(dy, fit)
            jx = (bx$target - b$target) / step
            jy = (by$target - b$target) / step
            det = jx[, 1] * jy[, 2] - jx[, 2] * jy[, 1]
            ok = b$pass & bx$pass & by$pass & abs(det) > 1e-6
            delta = sweep(b$target, 2, targetXY, "-")
            shift = cbind(
              jy[, 2] * delta[, 1] - jy[, 1] * delta[, 2],
              jx[, 1] * delta[, 2] - jx[, 2] * delta[, 1]
            ) /
              det
            film[ok, 1:2] = film[ok, 1:2] - shift[ok, ]
            valid = valid & ok
          }
          last = shoot(film, fit)
          valid = valid &
            last$pass &
            sqrt(rowSums(sweep(last$target, 2, targetXY, "-")^2)) < .05
          other = s
          other[hit, 2:3] = film[, 1:2]
          other[hit[!valid], 1] = 0
          # Exclude failed stencil/target solves on both sides; report their fraction separately.
          ref = s
          ref[hit[!valid], 1] = 0
          summarize(
            "primary_psf",
            list(base = base, axis = axis, n = n, field = target, mode = mode),
            c(
              compare(ref, other),
              discarded_fraction = mean(!valid),
              display_q = mom(warp(other, diag(desqueeze(axis))))[7]
            )
          )
          if (n == max(sizes)) {
            buf[[paste(target, mode, "raw", sep = "_")]] = raster_spot(other)
            buf[[paste(target, mode, "display", sep = "_")]] = raster_spot(
              other,
              desqueeze(axis)
            )
          }
        }
      }
    }
    saveRDS(buf, file.path(out, paste0("matched-", base, "-", axis, ".rds")))
    flush_tables()
  }
}
