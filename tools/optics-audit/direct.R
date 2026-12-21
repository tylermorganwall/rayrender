source("tools/optics-audit/bench.R")
fields = list(
  near = c(0, 0, 900),
  far = c(0, 0, 9000),
  focus = c(0, 0, 2950),
  dx = c(.002, 0, 2950),
  dy = c(0, .002, 2950),
  axis_x = c(.123, 0, 9000),
  axis_y = c(0, .123, 9000),
  diag = c(.093, .093, 9000),
  unequal = c(.173, .0865, 9000)
)
for (base in c("triplet", "petzval")) {
  matched = list()
  for (axis in c("none", "horizontal", "vertical")) {
    p = readRDS(make_profile(base, axis))
    lens = assembly(p, axis)
    desc = p$prescription
    attr(desc, "polynomial_optics") = p$coefficients
    rear = attr(
      rayrender:::audit_primary(
        desc,
        matrix(0, 1, 4),
        focus,
        stop_diameter,
        0,
        FALSE
      ),
      "rear_mm"
    )
    Z = rear + tail(lens[, 2], 1)
    a = match(axis, c("none", "horizontal", "vertical")) - 1L
    D = desqueeze(axis)
    buffers = list()
    for (n in sizes) {
      disk = pupil(n, lens[1, 5] / 2)
      for (name in names(fields)) {
        f = fields[[name]]
        transforms = if (name %in% c("unequal", "diag", "axis_x", "axis_y")) {
          frames
        } else {
          list(I = I)
        }
        for (sym in names(transforms)) {
          Q = transforms[[sym]]
          rotated = if (a == 2) R90 %*% Q else Q
          source = incident(
            lens,
            turn(disk, rotated),
            as.numeric(rotated %*% f[1:2]),
            f[3],
            Z
          )
          m = audit_reference(
            lens,
            source$input,
            seq_len(nrow(lens)),
            stop_diameter / 2
          )
          s = spot(m, rear, source$weight)
          key = list(base = base, axis = axis, n = n, field = name, sym = sym)
          val = mom(s)
          summarize(
            "direct",
            key,
            setNames(
              c(val, mom(warp(s, diag(D)))[7], mean(s[, 1])),
              c(
                "flux",
                "cx",
                "cy",
                "Cxx",
                "Cyy",
                "Cxy",
                "q",
                "angle_deg",
                "display_q",
                "accepted"
              )
            )
          )
          tag = paste(n, name, sym)
          if (a == 1) {
            matched[[tag]] = list(s = s, stop = m[, 9:10])
          }
          check = function(orig, op, kind) {
            err = compare(orig$s, s, op)
            both = orig$s[, 1] * s[, 1] > 0
            err = c(
              err,
              stop_mm = max(abs(
                turn(orig$stop[both, , drop = FALSE], op) - m[both, 9:10]
              ))
            )
            summarize("direct_symmetry", c(key, list(check = kind)), err)
          }
          if (a == 2) {
            check(matched[[tag]], R90, "rotate_H_to_V")
          }
          if (sym == "I") {
            first = list(s = s, stop = m[, 9:10])
          } else {
            check(first, if (a == 2) R90 %*% Q %*% t(R90) else Q, "mirror")
          }
          if (n == max(sizes) && sym == "I") {
            buffers[[paste0(name, "_raw")]] = raster_spot(s)
            buffers[[paste0(name, "_display")]] = raster_spot(s, D)
            if (name %in% c("near", "far")) {
              buffers[[paste0(name, "_detail")]] = raster_spot(
                s,
                D,
                window = 3,
                step = .0125
              )
            }
          }
          # Reciprocity exercises the real base exact/fitted ray followed by the production adapter.
          # Reverse each accepted forward ray from its film hit via its rear-plane intercept.
          ids = which(m[, 1] == 1)
          input = cbind(s[ids, 2:3, drop = FALSE], m[ids, 2:3, drop = FALSE])
          for (fit in c(FALSE, TRUE)) {
            b = rayrender:::audit_primary(
              desc,
              input,
              focus,
              stop_diameter,
              a,
              fit
            )
            ok = b[, 1] == 1
            expected = source$input[ids, , drop = FALSE]
            expected[, 1:2] = expected[, 1:2] - m[ids, 11] * expected[, 3:4]
            errs = abs(b[ok, 4:7, drop = FALSE] - expected[ok, , drop = FALSE])
            summarize(
              "reciprocity",
              c(key, list(mode = if (fit) "hybrid" else "exact")),
              c(
                rays = length(ids),
                blocked = sum(!ok),
                used_fit = sum(b[, 2]),
                max_front_mm = max(errs[, 1:2]),
                max_slope = max(errs[, 3:4])
              )
            )
            if (any(!ok) && !exists("reverse_example", logs)) {
              k = which(!ok)[1]
              summarize(
                "reverse_example",
                c(key, list(fitted = fit)),
                c(
                  film_x = input[k, 1],
                  film_y = input[k, 2],
                  rear_x = input[k, 3],
                  rear_y = input[k, 4],
                  base_pass = b[k, 3],
                  used_fit = b[k, 2]
                )
              )
            }
          }
        }
      }
      # Independent reverse samples include rays clipped by the objective and attachment.
      set.seed(seed + 17)
      inputs = cbind(
        matrix(runif(n * 2, -18, 18), n, 2),
        matrix(runif(n * 2, -1, 1), n, 2) * tail(lens[, 5], 1) / 2
      )
      exact = rayrender:::audit_primary(
        desc,
        inputs,
        focus,
        stop_diameter,
        a,
        FALSE
      )
      fit = rayrender:::audit_primary(
        desc,
        inputs,
        focus,
        stop_diameter,
        a,
        TRUE
      )
      both = exact[, 1] * fit[, 1] > 0
      summarize(
        "primary_cache",
        list(base = base, axis = axis, n = n),
        c(
          masks = mean(exact[, 1] != fit[, 1]),
          base_masks = mean(exact[, 3] != fit[, 3]),
          used_fit = sum(fit[, 2]),
          max_front_mm = max(abs(fit[both, 4:5] - exact[both, 4:5])),
          max_slope = max(abs(fit[both, 6:7] - exact[both, 6:7]))
        )
      )
    }
    saveRDS(buffers, file.path(out, paste0("direct-", base, "-", axis, ".rds")))
    flush_tables()
    message("Finished direct ", base, " ", axis)
  }
}
