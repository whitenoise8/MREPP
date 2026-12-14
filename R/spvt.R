# ---------------------------------------------------------------------------
# Support-Points-based Voronoi Tessellation with overlap (SPVT)
#   Algorithm D.1 of the supplementary material.
#
# Region k is S_k = {s : dist(s, V_k) <= delta}, V_k the (convex) Voronoi cell
# of support point u_k clipped to the bounding box. Membership and the
# distances needed for the localisation kernels are computed exactly:
#   * s belongs to V_k iff u_k is its nearest seed;
#   * if dist(s, V_k) <= delta then ||s - u_k|| <= d_1(s) + 2 delta, where
#     d_1(s) is the distance to the nearest seed, so only these seeds are
#     candidates; for them dist(s, V_k) is the distance to the cell's edges.
# ---------------------------------------------------------------------------

make_bbox <- function(X, pad = 0.1) {
  c(min(X[, 1]) - pad, max(X[, 1]) + pad, min(X[, 2]) - pad, max(X[, 2]) + pad)
}

# Overlap parameter -> buffer width delta (as in the original implementation:
# 5% of `overlap` times the diagonal of the bounding box).
overlap_to_delta <- function(bbox, overlap) {
  sqrt((bbox[2] - bbox[1])^2 + (bbox[4] - bbox[3])^2) * overlap * 0.05
}

spvt_seeds <- function(locs, K, nmax = 10000, omp = TRUE) {
  if (K == 1L) return(matrix(colMeans(locs), nrow = 1))
  n <- nrow(locs)
  Xs <- if (n > nmax) locs[sample.int(n, nmax), , drop = FALSE] else locs
  support::sp(K, 2L, dist.samp = Xs, par.flg = omp)$sp
}

spvt_geometry <- function(seeds, bbox, delta) {
  seeds <- unique(as.matrix(seeds))
  K <- nrow(seeds)
  if (K == 1L) {
    tiles <- list(rbind(c(bbox[1], bbox[3]), c(bbox[2], bbox[3]),
                        c(bbox[2], bbox[4]), c(bbox[1], bbox[4])))
  } else {
    tl <- suppressMessages(suppressWarnings(
      deldir::tile.list(deldir::deldir(seeds[, 1], seeds[, 2], rw = bbox))
    ))
    if (length(tl) != K) stop("Voronoi tessellation failed (duplicated seeds?).", call. = FALSE)
    tiles <- vector("list", K)
    for (t in tl) tiles[[t$ptNum]] <- cbind(t$x, t$y)
  }
  list(seeds = seeds, tiles = tiles, bbox = bbox, delta = delta, K = K)
}

# Distance from the points P to the boundary of the polygon with vertices V.
dist_to_boundary <- function(P, V) {
  d2 <- rep(Inf, nrow(P))
  nv <- nrow(V)
  for (j in seq_len(nv)) {
    a <- V[j, ]
    b <- V[if (j == nv) 1L else j + 1L, ]
    ab <- b - a
    L2 <- sum(ab^2)
    t <- if (L2 > 0) ((P[, 1] - a[1]) * ab[1] + (P[, 2] - a[2]) * ab[2]) / L2 else 0
    t <- pmin(pmax(t, 0), 1)
    d2 <- pmin(d2, (P[, 1] - a[1] - t * ab[1])^2 + (P[, 2] - a[2] - t * ab[2])^2)
  }
  sqrt(d2)
}

# Distances from X[ii, ] to the boundary of tile kk (vectorised by region).
pair_dist <- function(X, ii, kk, tiles) {
  out <- numeric(length(ii))
  if (!length(ii)) return(out)
  grp <- split(seq_along(ii), kk)
  for (g in names(grp)) {
    idx <- grp[[g]]
    out[idx] <- dist_to_boundary(X[ii[idx], , drop = FALSE], tiles[[as.integer(g)]])
  }
  out
}

# Assign the rows of X to the overlapping regions.
# Returns a data.frame with one row per (point, region) pair:
#   i    row of X;  k  region;  own  TRUE if s lies in the Voronoi cell V_k;
#   dout dist(s, V_k) (0 if own);  din dist(s, boundary of V_k) if own
#   (only when inner = TRUE, needed by the "smooth" kernel).
spvt_assign <- function(geom, X, inner = FALSE) {
  n <- nrow(X)
  K <- geom$K
  if (n == 0L) {
    return(data.frame(i = integer(0), k = integer(0), own = logical(0),
                      dout = numeric(0), din = numeric(0)))
  }
  if (K == 1L) {
    din <- if (inner) dist_to_boundary(X, geom$tiles[[1]]) else NA_real_
    return(data.frame(i = seq_len(n), k = 1L, own = TRUE, dout = 0, din = din))
  }
  delta <- geom$delta
  q <- min(K, 8L)
  repeat {
    nn <- FNN::get.knnx(geom$seeds, X, k = q)
    if (q == K || all(nn$nn.dist[, q] > nn$nn.dist[, 1] + 2 * delta)) break
    q <- min(K, 2L * q)
  }
  own_k <- nn$nn.index[, 1]
  ii <- kk <- integer(0)
  dout <- numeric(0)
  if (delta > 0 && q > 1L) {
    cand <- nn$nn.dist[, -1, drop = FALSE] <= nn$nn.dist[, 1] + 2 * delta
    ii <- row(cand)[cand]
    kk <- nn$nn.index[, -1, drop = FALSE][cand]
    dout <- pair_dist(X, ii, kk, geom$tiles)
    keep <- dout <= delta
    ii <- ii[keep]; kk <- kk[keep]; dout <- dout[keep]
  }
  din <- if (inner) pair_dist(X, seq_len(n), own_k, geom$tiles) else rep(NA_real_, n)
  data.frame(i = c(seq_len(n), ii), k = c(own_k, kk),
             own = c(rep(TRUE, n), rep(FALSE, length(ii))),
             dout = c(rep(0, n), dout), din = c(din, rep(NA_real_, length(ii))))
}

# Localisation-kernel weights pi_k(s | S_k), normalised over the regions
# containing s (computed on the log scale to avoid underflow).
#   "hard":   K(s, u_k) = exp(-||s - u_k||^2 / (2 eps)), truncated to S_k;
#             the truncation creates jumps at region boundaries (original code)
#   "smooth": K(s, u_k) = exp(-||s - u_k||^2 / dist(s, dS_k)^2), which tends to
#             0 at the boundary of S_k: continuous patching (Section 3.1)
spvt_weights <- function(geom, asg, X, kernel = "hard", eps = 10) {
  if (!nrow(asg)) return(numeric(0))
  if (geom$K == 1L) return(rep(1, nrow(asg)))
  u <- geom$seeds[asg$k, , drop = FALSE]
  d2 <- rowSums((X[asg$i, , drop = FALSE] - u)^2)
  lw <- if (kernel == "hard") {
    -0.5 * d2 / eps
  } else {
    db <- ifelse(asg$own, asg$din + geom$delta, geom$delta - asg$dout)
    ifelse(db > 0, -d2 / db^2, -Inf)
  }
  # row-wise log-sum-exp normalisation
  mx <- rep(-Inf, max(asg$i))
  o <- order(lw)
  mx[asg$i[o]] <- lw[o]
  w <- exp(lw - mx[asg$i])
  s <- rowsum(w, asg$i, reorder = FALSE)
  w / s[match(asg$i, as.integer(rownames(s)))]
}

#' Support-points-based Voronoi tessellation with overlap (SPVT)
#'
#' Partitions the spatial domain into `K` overlapping regions: the sites are
#' `K` support points of the observed locations, each site induces a Voronoi
#' cell (clipped to the bounding box of the data), and each cell is enlarged
#' by a buffer of width \eqn{\delta} so that neighbouring regions overlap
#' (Algorithm D.1 of the supplementary material). `mrepp()` and `epp()` call
#' this internally; the function is exported to inspect and plot partitions.
#'
#' @param locs `n` by 2 matrix of observed locations.
#' @param K Number of regions.
#' @param newlocs Optional matrix of prediction locations (they enlarge the
#'   bounding box and are assigned to regions as well).
#' @param overlap Size of the overlap: the buffer width is
#'   \eqn{\delta = 0.05 \times} `overlap` \eqn{\times} the diagonal of the
#'   bounding box. `overlap = 0` gives a plain Voronoi partition.
#' @param nmax Support points are computed from at most `nmax` randomly chosen
#'   locations.
#' @param pad Padding added to each side of the bounding box of
#'   `rbind(locs, newlocs)`.
#' @param seeds Optional `K` by 2 matrix of sites; if given, `K` and `nmax`
#'   are ignored.
#'
#' @return An object of class `"spvt"` with the `seeds`, Voronoi `tiles`
#'   (vertex matrices), bounding box `bbox`, buffer width `delta`, the list
#'   `members` of row indices of `locs` in each region, their `sizes`, and
#'   `members_new` for `newlocs` (if supplied).
#' @examples
#' set.seed(1)
#' s <- matrix(runif(1000, -3, 3), ncol = 2)
#' part <- spvt(s, K = 10)
#' part
#' plot(part)
#' @export
spvt <- function(locs, K, newlocs = NULL, overlap = 0.1, nmax = 10000, pad = 0.1,
                 seeds = NULL) {
  locs <- as.matrix(locs)
  if (ncol(locs) != 2L) stop("SPVT is implemented for 2-dimensional locations.", call. = FALSE)
  if (!is.null(newlocs)) newlocs <- as.matrix(newlocs)
  bbox <- make_bbox(rbind(locs, newlocs), pad)
  if (is.null(seeds)) seeds <- spvt_seeds(locs, as.integer(K), nmax)
  geom <- spvt_geometry(seeds, bbox, overlap_to_delta(bbox, overlap))
  members <- split_by_region(spvt_assign(geom, locs), geom$K)
  out <- c(geom, list(members = members, sizes = lengths(members), locs = locs))
  if (!is.null(newlocs)) {
    out$members_new <- split_by_region(spvt_assign(geom, newlocs), geom$K)
  }
  structure(out, class = "spvt")
}

split_by_region <- function(asg, K) {
  lapply(unname(split(asg$i, factor(asg$k, levels = seq_len(K)))), sort.int)
}

#' @export
print.spvt <- function(x, ...) {
  cat("SPVT partition with", x$K, "overlapping regions\n")
  cat("  buffer width delta:", signif(x$delta, 3), "\n")
  cat("  points per region : min", min(x$sizes), "/ median", stats::median(x$sizes),
      "/ max", max(x$sizes), "\n")
  cat("  points in >1 region:", sum(x$sizes) - nrow(x$locs), "extra assignments\n")
  invisible(x)
}

#' Plot an SPVT partition
#'
#' Draws the observed locations coloured by Voronoi cell, the cell borders and
#' the sites (support points).
#'
#' @param x An `"spvt"` object.
#' @param col_points Optional colours for the points (recycled over regions).
#' @param ... Further arguments passed to [graphics::plot()].
#' @return `x`, invisibly.
#' @export
plot.spvt <- function(x, col_points = NULL, ...) {
  own <- FNN::get.knnx(x$seeds, x$locs, k = 1)$nn.index[, 1]
  if (is.null(col_points)) col_points <- grDevices::hcl.colors(min(x$K, 12), "Set 2")
  col_points <- rep_len(col_points, x$K)
  graphics::plot(x$locs, col = col_points[own], pch = 16, cex = 0.5, asp = 1,
                 xlab = "s1", ylab = "s2", ...)
  for (tile in x$tiles) graphics::polygon(tile, border = "grey30")
  graphics::points(x$seeds, pch = 21, bg = "black", col = "white", cex = 1.2)
  invisible(x)
}
