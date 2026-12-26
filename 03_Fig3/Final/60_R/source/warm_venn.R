# Use this source directory as the working directory.
# Draw two area-proportional sets. Coordinates and radii are in millimetres.
draw_warm_venn <- function(sets, labels, x_mid, y_mid, radius, expected, family,
                           label_style = c("sides", "above")) {
  label_style <- match.arg(label_style)
  sizes <- lengths(sets)
  overlap <- length(intersect(sets[[1]], sets[[2]]))
  counts <- c(sizes[1] - overlap, overlap, sizes[2] - overlap)
  stopifnot(identical(as.integer(counts), as.integer(expected)), overlap > 0L,
            overlap < min(sizes))
  radii <- radius * sqrt(sizes / max(sizes))
  r1 <- radii[1]
  r2 <- radii[2]
  lens_area <- function(d) {
    if (d <= abs(r1 - r2)) return(pi * min(radii)^2)
    if (d >= r1 + r2) return(0)
    a <- acos((d^2 + r1^2 - r2^2) / (2 * d * r1))
    b <- acos((d^2 + r2^2 - r1^2) / (2 * d * r2))
    r1^2 * (a - sin(2*a)/2) + r2^2 * (b - sin(2*b)/2)
  }
  area <- pi * r1^2 * overlap / sizes[1]
  distance <- uniroot(function(d) lens_area(d) - area,
                      c(abs(r1-r2), r1+r2), tol = 1e-8)$root
  cx <- x_mid + (r1-r2-distance)/2 + c(0, distance)
  left <- cx - radii
  right <- cx + radii
  fills <- c("#F7DEC2", "#F4D3D2")
  borders <- c("#B16C32", "#A95A66")
  mm <- function(v) grid::unit(v, "mm")
  yy <- function(v) grid::unit(1, "npc") - mm(v)
  draw_circles <- function(fill, stroke) {
    for (i in seq_along(radii)) {
      grid::grid.circle(mm(cx[i]), yy(y_mid), mm(radii[i]),
                        gp = grid::gpar(fill = fill[i], col = stroke[i], lwd = .9))
    }
  }
  draw_circles(fills, rep(NA, 2))
  seam <- (distance^2 + r1^2 - r2^2) / (2*distance)
  aa <- acos(seam / r1)
  bb <- acos((seam-distance) / r2)
  arc1 <- seq(-aa, aa, length.out = 181)
  arc2 <- seq(bb, 2*pi-bb, length.out = 181)
  grid::grid.polygon(mm(c(cx[1] + r1*cos(arc1), cx[2] + r2*cos(arc2))),
                     yy(y_mid + c(r1*sin(arc1), r2*sin(arc2))),
                     gp = grid::gpar(fill = "#DFA78D", col = NA))
  draw_circles(rep(NA, 2), borders)
  text <- function(x, y, value, size, just = "centre") {
    grid::grid.text(value, mm(x), yy(y), just = c(just, "centre"),
                    gp = grid::gpar(col = "black", fontfamily = family, fontsize = size))
  }
  positions <- c(mean(left), (left[2] + right[1])/2, mean(right))
  text(positions, y_mid, counts, 8.0)
  if (label_style == "sides") {
    text(left[1] - 1.55, y_mid, labels[1], 10.2, "right")
    text(right[2] + 1.55, y_mid, labels[2], 10.2, "left")
  } else {
    text(cx[1], y_mid - max(radii) - 1.9, labels[1], 7.8)
    text(cx[2], y_mid - max(radii) - 1.9, labels[2], 7.8)
  }
}
