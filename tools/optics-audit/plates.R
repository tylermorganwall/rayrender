source("tools/optics-audit/bench.R")
# Large independent quadrature for display. Stream small batches so the full
# path set can be accumulated without holding every ray at once.
plates = list()
n = 524288L
step = 16384L
for (base in c("triplet", "petzval")) {
  for (ax in c("none", "horizontal", "vertical")) {
    p = readRDS(make_profile(base, ax))
    l = assembly(p, ax)
    D = desqueeze(ax)
    rear = sensor_gap(p, 7)
    O = if (ax == "vertical") R90 else I
    Z = rear + tail(l[, 2], 1)
    ids = which(l[, 4] > 0)
    # Native path IDs enumerate the rear reflection first.
    indices = which(
      upper.tri(matrix(FALSE, length(ids), length(ids))),
      arr.ind = TRUE
    )
    pairs = rbind(ids[indices[, 1]], ids[indices[, 2]])
    pathset = list(
      near = seq_len(nrow(l)),
      far = seq_len(nrow(l)),
      dx = seq_len(nrow(l)),
      dy = seq_len(nrow(l))
    )
    accum = list()
    numer = c(dx = 0, dy = 0)
    denom = numer
    fluxes = numeric(ncol(pairs))
    for (first in seq(0, n - 1, by = step)) {
      k = first + seq_len(step) - .5
      r = l[1, 5] / 2 * sqrt(k / n)
      phi = k * pi * (3 - sqrt(5))
      xy = turn(cbind(r * cos(phi), r * sin(phi)), O)
      store = function(key, img) {
        accum[[key]] <<- if (is.null(accum[[key]])) img else accum[[key]] + img
      }
      for (label in names(pathset)) {
        depth = switch(label, near = 900, far = 9000, 2950)
        f = switch(label, dx = c(.002, 0), dy = c(0, .002), c(0, 0))
        inc = incident(l, xy, f, depth, Z)
        m = audit_reference(l, inc$input, pathset[[label]], 3.5)
        s = spot(m, rear, inc$weight * step / n)
        if (label %in% c("near", "far")) {
          store(
            paste0(label, "_detail"),
            raster_spot(s, D, window = 3, step = .0125)
          )
        } else {
          numer[label] = numer[label] +
            sum(s[, 4] * s[, if (label == "dx") 2 else 3])
          denom[label] = denom[label] + sum(s[, 4])
        }
      }
      if (base == "petzval" && ax != "none") {
        inc = incident(l, xy, as.numeric(O %*% c(.0523, -.1041)), Inf, Z)
        rear_full = sensor_gap(p, 19.7)
        for (j in seq_len(ncol(pairs))) {
          path = visits(pairs[1, j], pairs[2, j], nrow(l))
          m = audit_reference(l, inc$input, path, 19.7 / 2)
          s = spot(m, rear_full, inc$weight * step / n, TRUE)
          for (space in c("raw", "display")) {
            img = raster_spot(s, if (space == "raw") c(1, 1) else D)
            store(paste0("flare_", space), img)
            if (j %in% c(3, 45)) store(paste0("pair", j, "_", space), img)
          }
        }
      }
    }
    plates[[paste(base, ax)]] = accum
    mag = (numer / denom) / .002
    record(
      "projection",
      base = base,
      axis = ax,
      n = n,
      mx_mm = mag[1],
      my_mm = mag[2],
      raw_x_y = mag[1] / mag[2],
      display_x_y = mag[1] * D[1] / (mag[2] * D[2])
    )
    flush_tables()
  }
}
saveRDS(plates, file.path(out, "plates-linear.rds"))
