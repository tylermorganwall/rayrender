library(grid)
library(Matrix)
out = "tools/optics-audit/results"
plates = readRDS(file.path(out, "plates-linear.rds"))
direct = unname(plates)
ghost = unname(plates[c("petzval horizontal", "petzval vertical")])
# Crop or zero-pad around the optical axis on a common physical grid.
frame = function(z, n) {
  z = as.matrix(z)
  take = function(m) seq_len(n) + floor((m - n) / 2)
  y = take(nrow(z))
  x = take(ncol(z))
  ok = y >= 1 & y <= nrow(z)
  use = x >= 1 & x <= ncol(z)
  a = matrix(0, n, n)
  a[ok, use] = z[y[ok], x[use], drop = FALSE]
  a
}
directPanels = list()
for (name in c("near", "far")) {
  for (i in seq_along(direct)) {
    # detail buffers have square .0125 mm display pixels.
    directPanels[[paste(name, i)]] = frame(
      direct[[i]][[paste0(name, "_detail")]],
      72
    )
  }
}
ghostPanels = list()
for (space in c("raw", "display")) {
  for (path in c("flare", "pair3", "pair45")) {
    for (i in 1:2) {
      ghostPanels[[paste(space, path, i)]] = frame(
        ghost[[i]][[paste(path, space, sep = "_")]],
        480
      )
    }
  }
}
jpeg(
  file.path(out, "contact-sheet.jpg"),
  width = 1680,
  height = 1360,
  quality = 94,
  res = 132
)
grid.newpage()
write_label = function(
  label,
  x,
  y,
  size = 10,
  color = "#20303B",
  bold = FALSE,
  left = FALSE
) {
  grid.text(
    label,
    x = unit(x, "npc"),
    y = unit(y, "npc"),
    just = if (left) c("left", "centre") else "centre",
    gp = gpar(
      fontsize = size,
      col = color,
      fontface = if (bold) "bold" else "plain"
    )
  )
}
write_label(
  "Petzval and Cooke triplet  /  90-degree rotation audit",
  .035,
  .966,
  22,
  bold = TRUE,
  left = TRUE
)
write_label(
  "Independent surface trace   |   optical x increases right and y increases up   |   each section shares a single asinh intensity scale",
  .035,
  .93,
  11,
  left = TRUE
)
xs = seq(.195, .925, length.out = 6)
draw = function(z, x, y, peak) {
  level = asinh(180 * z / peak) / asinh(180)
  im = as.raster(matrix(gray(pmin(1, pmax(0, level))), nrow(z), ncol(z)))
  grid.raster(
    im[nrow(z):1, , drop = FALSE],
    x = unit(x, "npc"),
    y = unit(y, "npc"),
    width = unit(.135, "npc"),
    height = unit(.135 * 1680 / 1360, "npc"),
    interpolate = FALSE
  )
}
write_label(
  "Direct point spread  /  after desqueeze",
  .035,
  .887,
  14,
  bold = TRUE,
  left = TRUE
)
write_label(
  "0.90 mm square per panel   |   7 mm stop   |   film-to-subject focus 2.95 m",
  .035,
  .861,
  10,
  left = TRUE
)
for (i in 1:6) {
  write_label(
    paste(
      rep(c("Triplet", "Petzval"), each = 3)[i],
      rep(c("bare", "H", "V"), 2)[i]
    ),
    xs[i],
    .826,
    11,
    bold = TRUE
  )
}
for (j in 1:2) {
  y = c(.727, .543)[j]
  write_label(c("Near", "Far")[j], .025, y + .015, 12, bold = TRUE, left = TRUE)
  write_label(c("0.90 m", "9.00 m")[j], .025, y - .011, 10, left = TRUE)
  for (i in 1:6) {
    draw(
      directPanels[[(j - 1) * 6 + i]],
      xs[i],
      y,
      max(vapply(directPanels, max, numeric(1)))
    )
  }
}
write_label(
  "Petzval internal reflections  /  individual paths and their sum",
  .035,
  .435,
  14,
  bold = TRUE,
  left = TRUE
)
write_label(
  "60 mm square per panel   |   19.7 mm stop   |   same off-axis light rotated with the adapter   |   black margins outside the gate",
  .035,
  .410,
  10,
  left = TRUE
)
for (i in 1:6) {
  write_label(
    c(
      "All paths H",
      "All paths V",
      "Streak 3 H",
      "Streak 3 V",
      "Broad 45 H",
      "Broad 45 V"
    )[i],
    xs[i],
    .382,
    11,
    bold = TRUE
  )
}
for (j in 1:2) {
  y = c(.284, .099)[j]
  write_label(c("Raw", "Display")[j], .025, y, 11, bold = TRUE, left = TRUE)
  for (i in 1:6) {
    draw(
      ghostPanels[[(j - 1) * 6 + i]],
      xs[i],
      y,
      max(vapply(ghostPanels, max, numeric(1)))
    )
  }
}
dev.off()

# Same 36 by 36 pixel crop, linear exposure and sampling scale for both practicals.
garland = readRDS(file.path(out, "garland-linear.rds"))
stats = read.csv(file.path(out, "garland.csv"))
stats = stats[stats$mode == "exact", ]
aspect = 715 / 500 * 1.5
width = sqrt(54.12^2 + 25.58^2) * aspect / sqrt(1 + aspect^2)
images = list()
for (i in seq_len(nrow(stats))) {
  col = round((.5 - stats$cx[i] / width) * 715 + .5)
  row = round(.5 * 500 + stats$cy[i] / width * 715 + .5)
  for (mode in c("exact direct", "hybrid direct")) {
    images[[paste(stats$target[i], mode)]] = garland[[mode]][
      row + (-17:18),
      col + (-17:18),
      ,
      drop = FALSE
    ]
  }
}
peak = max(vapply(images, max, numeric(1)))
jpeg(
  file.path(out, "garland.jpg"),
  width = 1000,
  height = 650,
  res = 130,
  quality = 94
)
grid.newpage()
write_label(
  "Garland bulbs at the portrait settings",
  .04,
  .94,
  19,
  bold = TRUE,
  left = TRUE
)
write_label(
  "36 × 36 native display pixels per panel   |   equal exposure   |   19.7 mm stop, vertical Petzval",
  .04,
  .88,
  11,
  left = TRUE
)
for (i in seq_len(nrow(stats))) {
  label = stats$target[i]
  y = c(.60, .23)[i]
  write_label(
    sprintf("%s bulb", tools::toTitleCase(label)),
    .05,
    y + .035,
    13,
    bold = TRUE,
    left = TRUE
  )
  write_label(
    sprintf("width / height  %.2f", stats$q[i]),
    .05,
    y - .025,
    10,
    left = TRUE
  )
  for (m in 1:2) {
    mode = c("exact direct", "hybrid direct")[m]
    image = images[[paste(label, mode)]] / peak
    # Preserve the actual RGB ratios under a common display gamma.
    image = pmax(image, 0)^(1 / 2.2)
    dim(image) = c(36, 36, 3)
    x = c(.48, .78)[m]
    if (i == 1) {
      write_label(
        c("Surface trace", "Polynomial camera")[m],
        x,
        .80,
        12,
        bold = TRUE
      )
    }
    grid.raster(
      as.raster(image),
      x = x,
      y = y,
      width = unit(.21, "npc"),
      height = unit(.21 * 1000 / 650, "npc"),
      interpolate = FALSE
    )
  }
}
dev.off()
