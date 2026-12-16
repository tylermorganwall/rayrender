source("tools/optics-audit/bench.R")
p = readRDS(make_profile("triplet", "vertical"))
desc = p$prescription
attr(desc, "polynomial_optics") = p$coefficients
n = 16384L
set.seed(seed + 17)
inputs = cbind(
  matrix(runif(n * 2, -18, 18), n, 2),
  matrix(runif(n * 2, -1, 1), n, 2) * tail(desc[, 4], 1) / 2
)
for (axis in 0:2) {
  ray = function(m, fit) {
    rayrender:::audit_primary(desc, m, focus, stop_diameter, axis, fit)
  }
  b = ray(inputs, FALSE)
  h = ray(inputs, TRUE)
  valid = b[, 1] * h[, 1] > 0
  to_unit = function(q) {
    d = cbind(q[, 6:7, drop = FALSE], 1)
    d / sqrt(rowSums(d^2))
  }
  slope = sqrt(rowSums((b[, 6:7] - h[, 6:7])^2))
  dir = sqrt(rowSums((to_unit(b) - to_unit(h))^2))
  k = which.max(ifelse(valid, slope, -1))
  summarize(
    "edge_ray",
    list(axis = axis, row = k),
    c(
      setNames(inputs[k, ], c("fx", "fy", "rx", "ry")),
      base_fit = h[k, 2],
      max_slope = slope[k],
      direction_chord = dir[k],
      max_chord = max(dir[valid]),
      exact_u = b[k, 6],
      exact_v = b[k, 7],
      hybrid_u = h[k, 6],
      hybrid_v = h[k, 7]
    )
  )
}
flush_tables()
# Scan the critical exit near the worst retained angular residual, followed
# by bisection. The regular field grid never targets an aperture boundary.
x = inputs[8966, , drop = FALSE]
series = x[rep(1, 2001), , drop = FALSE]
series[, 2] = series[, 2] + seq(-1, 1, length.out = nrow(series))
a = ray(series, FALSE)
b = ray(series, TRUE)
crossings = which(diff(a[, 1]) != 0 & a[-1, 3] == 1 & head(a[, 3], -1) == 1)
brackets = list()
for (index in crossings) {
  # Resolve both native transition locations and take the midpoint of the
  # disagreement interval, away from either single-precision tie.
  boundary = function(fitted) {
    left = series[max(1, index - 2), 2]
    right = series[min(nrow(series), index + 3), 2]
    x[, 2] = left
    status = ray(x, fitted)[1]
    x[, 2] = right
    if (ray(x, fitted)[1] == status) {
      return(NA_real_)
    }
    for (j in 1:22) {
      x[, 2] = (left + right) / 2
      if (ray(x, fitted)[1] == status) left = x[, 2] else right = x[, 2]
    }
    (left + right) / 2
  }
  x[, 2] = mean(c(boundary(FALSE), boundary(TRUE)))
  if (is.finite(x[, 2]) && ray(x, FALSE)[1] != ray(x, TRUE)[1]) {
    brackets = list(x)
    break
  }
}
for (input in c(list(inputs[8966, , drop = FALSE]), brackets)) {
  for (axis in 0:2) {
    lens = assembly(p, c("none", "horizontal", "vertical")[axis + 1])
    rear = sensor_gap(p, 7)
    rev = lens[nrow(lens):1, , drop = FALSE]
    rev[, 1] = -rev[, 1]
    rev[, 2] = rear + tail(lens[, 2], 1) - rev[, 2]
    rev[, 3:4] = cbind(
      ifelse(rev[, 4] == 0, 1, rev[, 4]),
      ifelse(rev[, 4] == 0, 0, rev[, 3])
    )
    rev = rbind(c(0, 0, 1, 1, 200, 0), rev)
    ref = audit_reference(
      rev,
      cbind(
        input[, 1:2, drop = FALSE],
        (input[, 3:4, drop = FALSE] - input[, 1:2, drop = FALSE]) / rear
      ),
      seq_len(nrow(rev)),
      stop_diameter / 2
    )
    ex = ray(input, FALSE)
    fit = ray(input, TRUE)
    chord = function(v) {
      d = c(v[6:7], 1)
      r = c(-ref[4:5], 1)
      sqrt(sum((d / sqrt(sum(d^2)) - r / sqrt(sum(r^2)))^2))
    }
    summarize(
      "edge_reference",
      list(axis = axis),
      c(
        setNames(as.numeric(input), c("fx", "fy", "rx", "ry")),
        independent = ref[1],
        exact = ex[1],
        hybrid = fit[1],
        base_pass = fit[3],
        used_fit = fit[2],
        chord_exact = if (ref[1] * ex[1]) chord(ex) else NA,
        chord_hybrid = if (ref[1] * fit[1]) chord(fit) else NA
      )
    )
  }
}
flush_tables()
# Feed either base exit into each converter separately to locate the first decision change.
cases = read.csv(file.path(out, "edge_reference.csv"))
for (k in which(cases$axis == 2)) {
  film = as.matrix(cases[k, c("fx", "fy", "rx", "ry")])
  main = assembly(p, "none")
  mainZ = tail(main[, 2], 1)
  rear = sensor_gap(p, 7)
  glass = main[nrow(main):1, , drop = FALSE]
  glass[, 1] = -glass[, 1]
  glass[, 2] = rear + mainZ - glass[, 2]
  glass[, 3:4] = cbind(
    ifelse(glass[, 4] == 0, 1, glass[, 4]),
    ifelse(glass[, 4] == 0, 0, glass[, 3])
  )
  glass = rbind(c(0, 0, 1, 1, 200, 0), glass)
  inc = cbind(
    film[, 1:2, drop = FALSE],
    (film[, 3:4, drop = FALSE] - film[, 1:2, drop = FALSE]) / rear
  )
  truth = audit_reference(glass, inc, seq_len(nrow(glass)), stop_diameter / 2)
  len = 35 + 2 / 3
  combined = assembly(p, "vertical")
  adapter = combined[4:1, , drop = FALSE]
  adapter[, 1] = -adapter[, 1]
  adapter[, 2] = len - adapter[, 2]
  adapter[, 3:4] = adapter[, 4:3]
  adapter = rbind(c(0, 0, 1, 1, 200, 0), adapter)
  for (kind in c("double", "native_exact", "native_hybrid")) {
    if (kind == "double") {
      slope = -truth[4:5]
      surface = c(truth[14:15], len + rear + mainZ - truth[16])
      vertex = truth[2:3]
    } else {
      b = rayrender:::audit_primary(
        desc,
        film,
        focus,
        stop_diameter,
        0,
        kind == "native_hybrid"
      )
      slope = b[6:7]
      surface = c(b[8:9], len + b[10])
      vertex = b[4:5]
    }
    d = audit_reference(adapter, matrix(c(vertex, -slope), 1), seq_len(5), Inf)
    f = audit_converter(
      surface[1],
      surface[2],
      surface[3],
      slope[1],
      slope[2],
      2L
    )
    record(
      "boundary",
      fy = film[2],
      base = kind,
      base_x = vertex[1],
      base_y = vertex[2],
      u = slope[1],
      v = slope[2],
      double_adapter = d[1],
      float_adapter = f[1],
      last_reverse_visit = d[12],
      final_cos2_t = d[13],
      double_u = -d[4],
      double_v = -d[5],
      float_u = f[5],
      float_v = f[6]
    )
  }
}
flush_tables()
