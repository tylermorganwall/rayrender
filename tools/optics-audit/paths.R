source("tools/optics-audit/bench.R")
for (base in c("triplet", "petzval")) {
  for (axis in c("none", "horizontal", "vertical")) {
    p = readRDS(make_profile(base, axis))
    l = assembly(p, axis)
    p$ghosts["map"] = list(NULL)
    ids = which(l[, 4] > 0)
    pairs = which(
      upper.tri(matrix(0, length(ids), length(ids))),
      arr.ind = TRUE
    )
    disk = pupil(4096, l[1, 5] / 2)
    O = if (axis == "vertical") R90 else I
    inputs = incident(
      l,
      turn(disk, O),
      as.numeric(O %*% c(.0523, -.1041)),
      Inf,
      0
    )$input
    for (ap in c(7, if (base == "petzval") 19.7)) {
      for (k in seq_len(nrow(pairs))) {
        ij = ids[pairs[k, ]]
        path = visits(ij[1], ij[2], nrow(l))
        a = audit_reference(l, inputs, path, ap / 2)
        id = which(a[, 1] > 0)[1]
        if (is.na(id)) {
          id = 1L
        }
        for (sample in c("field", "axis")) {
          input = if (sample == "axis") numeric(4) else inputs[id, ]
          native = rayrender:::audit_visits_rcpp(
            p$prescription,
            p$ghosts,
            input,
            k,
            ap / 2
          )
          record(
            "surface_sequences",
            base = base,
            axis = axis,
            ap = ap,
            pair = k,
            i = ij[1],
            j = ij[2],
            sample = sample,
            x = input[1],
            y = input[2],
            u = input[3],
            v = input[4],
            transmitted = if (sample == "axis") 1 else a[id, 1],
            planned = paste(path, collapse = " "),
            observed = paste(native, collapse = " ")
          )
        }
      }
    }
  }
}
flush_tables()
