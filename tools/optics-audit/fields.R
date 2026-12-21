source("tools/optics-audit/bench.R")
for (base in c("triplet", "petzval")) {
  for (group in list("none", c("horizontal", "vertical"))) {
    models = lapply(group, function(axis) {
      p = readRDS(make_profile(base, axis))
      l = assembly(p, axis)
      z = sensor_gap(p, 7)
      ids = which(l[, 4] > 0)
      list(
        p = p,
        l = l,
        z = z,
        pairs = which(
          upper.tri(matrix(0, length(ids), length(ids))),
          arr.ind = TRUE
        ),
        ids = ids
      )
    })
    fields = rbind(
      x = c(.123, 0),
      y = c(0, .123),
      diag = c(.093, .093),
      unequal = c(.173, .0865)
    )
    n = 2048L
    design = expand.grid(
      sym = names(frames),
      field = rownames(fields),
      stringsAsFactors = FALSE
    )
    for (k in seq_len(nrow(models[[1]]$pairs))) {
      h = list()
      for (gid in seq_along(group)) {
        g = models[[gid]]
        axis = group[gid]
        O = if (axis == "vertical") R90 else I
        disk = pupil(n, g$l[1, 5] / 2)
        sources = lapply(seq_len(nrow(design)), function(i) {
          Q = O %*% frames[[design$sym[i]]]
          incident(
            g$l,
            turn(disk, Q),
            as.numeric(Q %*% fields[design$field[i], ]),
            Inf,
            0
          )
        })
        input = rows(lapply(sources, "[[", "input"))
        id = g$ids[g$pairs[k, ]]
        ref = audit_reference(g$l, input, visits(id[1], id[2], nrow(g$l)), 3.5)
        a = rayrender:::ghost_transfers_rcpp(
          g$p$prescription,
          g$p$ghosts,
          input,
          k,
          3.5
        )
        for (i in seq_len(nrow(design))) {
          take = (i - 1) * n + seq_len(n)
          m = a[take, , drop = FALSE]
          r = ref[take, , drop = FALSE]
          s = spot(m, g$z, sources[[i]]$weight, TRUE, TRUE)
          sr = spot(r, g$z, sources[[i]]$weight, TRUE)
          key = list(
            base = base,
            axis = axis,
            field = design$field[i],
            sym = design$sym[i],
            pair = k,
            n = n
          )
          summarize(
            "field_ghosts",
            c(key, list(check = "reference")),
            compare(sr, s)
          )
          if (gid == 1) {
            h[[i]] = s
          } else {
            summarize(
              "field_ghosts",
              c(key, list(check = "rotate")),
              compare(h[[i]], s, R90)
            )
          }
          if (design$sym[i] == "I") {
            first = s
          } else {
            Q = O %*% frames[[design$sym[i]]] %*% t(O)
            summarize(
              "field_ghosts",
              c(key, list(check = "mirror")),
              compare(first, s, Q)
            )
          }
          f = which(r[, 1] != m[, 1])
          if (length(f)) {
            j = f[1]
            summarize(
              "field_clip_examples",
              key,
              c(
                x = input[take[j], 1],
                y = input[take[j], 2],
                u = input[take[j], 3],
                v = input[take[j], 4],
                independent = r[j, 1],
                actual = m[j, 1],
                used_fit = m[j, 2]
              )
            )
          }
        }
      }
    }
    flush_tables()
  }
}
