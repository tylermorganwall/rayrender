source("tools/optics-audit/bench.R")
for (base in c("triplet", "petzval")) {
  for (group in list("none", c("horizontal", "vertical"))) {
    configs = lapply(group, function(axis) {
      p = readRDS(make_profile(base, axis))
      exact = p$ghosts
      exact["map"] = list(NULL)
      lens = assembly(p, axis)
      surfaces = which(lens[, 4] > 0)
      pairs = which(
        upper.tri(matrix(0, length(surfaces), length(surfaces))),
        arr.ind = TRUE
      )
      list(
        axis = axis,
        p = p,
        e = exact,
        l = lens,
        pairs = matrix(surfaces[pairs], ncol = 2)
      )
    })
    for (ap in c(7, if (base == "petzval") 19.7)) {
      for (idx in seq_along(configs)) {
        configs[[idx]]$rear = sensor_gap(configs[[idx]]$p, ap)
      }
      for (n in sizes) {
        maps = list()
        for (k in seq_len(nrow(configs[[1]]$pairs))) {
          h = list()
          for (g in configs) {
            axis = g$axis
            key = list(base = base, axis = axis, n = n, ap = ap, pair = k)
            full = axis == "vertical"
            orient = if (full) R90 else I
            i = g$pairs[k, 1]
            j = g$pairs[k, 2]
            path = visits(i, j, nrow(g$l))
            xy = pupil(n, g$l[1, 5] / 2)
            sources = lapply(frames, function(q) {
              op = orient %*% q
              incident(
                g$l,
                turn(xy, op),
                as.numeric(op %*% c(.0523, -.1041)),
                Inf,
                0
              )
            })
            inputs = rows(lapply(sources, "[[", "input"))
            nat = lapply(
              list(exact = g$e, hybrid = g$p$ghosts),
              function(spec) {
                rayrender:::ghost_transfers_rcpp(
                  g$p$prescription,
                  spec,
                  inputs,
                  k,
                  ap / 2
                )
              }
            )
            traces = audit_reference(g$l, inputs, path, ap / 2)
            for (b in seq_along(frames)) {
              idx = (b - 1) * n + seq_len(n)
              q = frames[[b]]
              sym = names(frames)[b]
              w = sources[[b]]$weight
              ref = traces[idx, , drop = FALSE]
              sr = spot(ref, g$rear, w, TRUE)
              if (b == 1 && n == max(sizes) && ap == 7) {
                choose = which(ref[, 1] > 0)[1]
                if (is.na(choose)) {
                  choose = 1L
                }
                obs = rayrender:::audit_visits_rcpp(
                  g$p$prescription,
                  g$e,
                  inputs[idx[choose], ],
                  k,
                  ap / 2
                )
                record(
                  "paths",
                  base = base,
                  axis = axis,
                  pair = k,
                  front = i,
                  rear = j,
                  accepted = ref[choose, 1],
                  input = paste(
                    signif(inputs[idx[choose], ], 9),
                    collapse = " "
                  ),
                  expected = paste(path, collapse = " "),
                  observed = paste(obs, collapse = " ")
                )
              }
              for (mode in names(nat)) {
                a = nat[[mode]][idx, , drop = FALSE]
                s = spot(a, g$rear, w, TRUE, TRUE)
                both = ref[, 1] * a[, 1] > 0
                err = compare(sr, s)
                if (any(both)) {
                  err = c(
                    err,
                    sensor_hit_mm = max(abs(s[both, 2:3] - sr[both, 2:3])),
                    iris_mm = max(abs(a[both, 8] - ref[both, 7])),
                    hard_radius = max(abs(a[both, 7] - ref[both, 6])),
                    throughput_abs = max(abs(a[both, 10] - ref[both, 8]))
                  )
                } else {
                  err = c(
                    err,
                    sensor_hit_mm = NA,
                    iris_mm = NA,
                    hard_radius = NA,
                    throughput_abs = NA
                  )
                }
                summarize(
                  "ghost_reference",
                  c(key, list(sym = sym, mode = mode)),
                  c(
                    err,
                    transmitted = sum(both),
                    used_fit = sum(a[, 2] * a[, 1])
                  )
                )
                discrep = which(ref[, 1] != a[, 1])
                if (length(discrep)) {
                  d = discrep[1]
                  summarize(
                    "clip_examples",
                    c(key, list(sym = sym, mode = mode)),
                    c(
                      x = inputs[idx[d], 1],
                      y = inputs[idx[d], 2],
                      u = inputs[idx[d], 3],
                      v = inputs[idx[d], 4],
                      expected = ref[d, 1],
                      actual = a[d, 1],
                      used_fit = a[d, 2]
                    )
                  )
                }
                storekey = paste(mode, sym)
                if (axis == "horizontal") {
                  h[[storekey]] = s
                }
                if (full) {
                  summarize(
                    "ghost_symmetry",
                    c(key, list(sym = sym, mode = mode, check = "rotate")),
                    compare(h[[storekey]], s, R90)
                  )
                }
                if (b == 1) {
                  if (mode == "exact") exact0 = s else hybrid0 = s
                } else {
                  summarize(
                    "ghost_symmetry",
                    c(key, list(sym = sym, mode = mode, check = "mirror")),
                    compare(
                      if (mode == "exact") exact0 else hybrid0,
                      s,
                      orient %*% q %*% t(orient)
                    )
                  )
                }
                if (b == 1 && n == max(sizes)) {
                  det = s[
                    s[, 1] > 0 &
                      abs(s[, 2]) <= gate / 2 &
                      abs(s[, 3]) <= gate / 2,
                    ,
                    drop = FALSE
                  ]
                  val = mom(warp(det, diag(desqueeze(axis))))
                  summarize(
                    "ghost_shapes",
                    c(key, list(mode = mode)),
                    setNames(
                      val,
                      c(
                        "flux",
                        "cx",
                        "cy",
                        "Cxx",
                        "Cyy",
                        "Cxy",
                        "q",
                        "angle_deg"
                      )
                    )
                  )
                  prefix = paste(axis, mode, sep = "_")
                  maps[[prefix]][[paste0("pair", k, "_raw")]] = raster_spot(s)
                  maps[[prefix]][[paste0("pair", k, "_display")]] = raster_spot(
                    s,
                    desqueeze(axis)
                  )
                  if (mode == "exact") {
                    maps[[paste0(axis, "_reference")]][[paste0(
                      "pair",
                      k,
                      "_raw"
                    )]] = raster_spot(sr)
                    maps[[paste0(axis, "_reference")]][[paste0(
                      "pair",
                      k,
                      "_display"
                    )]] = raster_spot(sr, desqueeze(axis))
                  }
                }
              }
              if (axis == "horizontal") {
                h[[paste0("iris", sym)]] = ref
              }
              if (full) {
                old = h[[paste0("iris", sym)]]
                both = old[, 1] * ref[, 1] > 0
                summarize(
                  "stop_symmetry",
                  c(key, list(sym = sym)),
                  c(
                    clip = mean(ref[, 1] != old[, 1]),
                    xy_mm = if (any(both)) {
                      max(abs(
                        turn(old[both, 9:10, drop = FALSE], R90) -
                          ref[both, 9:10, drop = FALSE]
                      ))
                    } else {
                      NA
                    }
                  )
                )
              }
            }
          }
        }
        for (label in names(maps)) {
          buffers = maps[[label]]
          for (space in c("raw", "display")) {
            buffers[[paste0("flare_", space)]] = Reduce(
              "+",
              buffers[
                endsWith(names(buffers), paste0("_", space)) &
                  startsWith(names(buffers), "pair")
              ]
            )
          }
          saveRDS(
            buffers,
            file.path(out, paste0("ghost-", base, "-", label, "-", ap, ".rds"))
          )
        }
        flush_tables()
        message(paste(base, paste(group, collapse = "/"), ap, n))
      }
    }
  }
}
