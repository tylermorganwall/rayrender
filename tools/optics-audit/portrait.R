source("tools/optics-audit/bench.R")
p = readRDS(make_profile("petzval", "vertical"))
lens = assembly(p, "vertical")
rear = sensor_gap(p, 19.7)
Z = rear + tail(lens[, 2], 1)
eye = c(.1, 1.52, 3)
look = c(.1, 1.41, 0)
forward = (look - eye) / sqrt(sum((look - eye)^2))
t = (c(9, 20) - .5) / 25
world = cbind(
  -1.8 + 3.7 * t,
  2.45 - .30 * t - 4 * .44 * t * (1 - t) - .032,
  -2.2 - .4 * t
)
delta = sweep(world, 2, eye)
basis = cbind(c(-1, 0, 0), c(0, -forward[3], forward[2]), forward)
camera = delta %*% basis * 1000
targets = rbind(
  axis_at_first_depth = c(0, 0, camera[1, 3]),
  cool = camera[1, ],
  warm = camera[2, ]
)
for (n in c(16384L, 65536L)) {
  for (label in rownames(targets)) {
    target = targets[label, ]
    ray = incident(
      lens,
      pupil(n, lens[1, 5] / 2),
      -target[1:2] / (target[3] - Z),
      target[3],
      Z
    )
    ref = audit_reference(lens, ray$input, seq_len(nrow(lens)), 19.7 / 2)
    hit = spot(ref, rear, ray$weight)
    v = mom(warp(hit, diag(desqueeze("vertical"))))
    summarize(
      "portrait",
      list(target = label, n = n, z_m = target[3] / 1000),
      setNames(
        v,
        c("flux", "cx", "cy", "Cxx", "Cyy", "Cxy", "display_q", "angle_deg")
      )
    )
  }
}
flush_tables()
