# ---------------------------------------------------------------------------
# EPP and MREPP (Definitions 1 and 3, Algorithm D.2)
# ---------------------------------------------------------------------------

# SPVT partition of one resolution (sites, regions and their members).
level_partition <- function(locs, K, nmax, bbox, delta, inner, omp) {
  geom <- spvt_geometry(spvt_seeds(locs, K, nmax, omp = omp), bbox, delta)
  asg <- spvt_assign(geom, locs, inner = inner)
  list(geom = geom, asg = asg, members = split_by_region(asg, geom$K))
}

# Number of support points of a resolution (optionally shrunk, see epp()).
level_m <- function(members, m, shrink_m) {
  sz <- lengths(members)
  if (shrink_m && any(sz > 0) && min(sz[sz > 0]) < m) m <- max(1L, round(0.7 * min(sz[sz > 0])))
  m
}

# Partitions and knots of all resolutions.
#  cores = 1: resolutions are built one after the other (seeds, then knots of
#    each region), which reproduces the random-number sequence of the
#    original implementation; support::sp() may use OpenMP threads.
#  cores > 1: (i) the partitions of all resolutions are computed in parallel,
#    then (ii) the knots of all regions of all resolutions, as one pool of
#    jobs; support::sp() then runs single-threaded inside each worker.
build_levels <- function(locs, K, m, full_max, nmax, full_finest, shrink_m,
                         bbox, delta, inner, cores) {
  L <- length(K)
  force_full <- full_finest & seq_len(L) == L
  if (cores <= 1L) {
    return(lapply(seq_len(L), function(l) {
      lev <- level_partition(locs, K[l], nmax, bbox, delta, inner, omp = TRUE)
      lev$m <- level_m(lev$members, m[l], shrink_m)
      lev$knots <- lapply(lev$members, function(idx) {
        select_knots(locs[idx, , drop = FALSE], lev$m, full_max, nmax, force_full[l], omp = TRUE)
      })
      lev
    }))
  }
  levs <- par_lapply(seq_len(L), function(l) {
    level_partition(locs, K[l], nmax, bbox, delta, inner, omp = FALSE)
  }, cores)
  kjobs <- list()
  for (l in seq_len(L)) {
    levs[[l]]$m <- level_m(levs[[l]]$members, m[l], shrink_m)
    for (k in seq_len(levs[[l]]$geom$K)) kjobs[[length(kjobs) + 1L]] <- c(l, k)
  }
  # largest regions first, for better load balance
  sz <- vapply(kjobs, function(j) length(levs[[j[1]]]$members[[j[2]]]), integer(1))
  kjobs <- kjobs[order(sz, decreasing = TRUE)]
  kn <- par_lapply(kjobs, function(j) {
    idx <- levs[[j[1]]]$members[[j[2]]]
    select_knots(locs[idx, , drop = FALSE], levs[[j[1]]]$m, full_max, nmax,
                 force_full[j[1]], omp = FALSE)
  }, cores)
  for (l in seq_len(L)) levs[[l]]$knots <- vector("list", levs[[l]]$geom$K)
  for (i in seq_along(kjobs)) levs[[kjobs[[i]][1]]]$knots[[kjobs[[i]][2]]] <- kn[[i]]
  levs
}

# Group (point, weight) pairs of an assignment by region.
split_pairs <- function(asg, w, K) {
  f <- factor(asg$k, levels = seq_len(K))
  list(i = unname(split(asg$i, f)), w = unname(split(w, f)))
}

# Sum w * value per (point, level) into an npts x L matrix.
accumulate <- function(rows, lev, val, npts, L) {
  out <- matrix(0, npts, L)
  if (!length(rows)) return(out)
  key <- (lev - 1L) * npts + rows
  agg <- rowsum(val, key, reorder = FALSE)
  out[as.integer(rownames(agg))] <- agg[, 1]
  out
}

ensemble_fit <- function(y, locs, newlocs, theta, K, m, alpha, overlap, kernel, eps,
                         calib_frac, full_gp_max, full_gp_finest, shrink_m, nmax,
                         pad, nsim, cores, method) {
  theta <- check_theta(theta)
  inp <- check_inputs(y, locs, newlocs)
  y <- inp$y; locs <- inp$locs; newlocs <- inp$newlocs
  cores <- max(1L, as.integer(cores))
  if (ncol(locs) != 2L) stop("EPP/MREPP are implemented for 2-dimensional locations.", call. = FALSE)
  K <- as.integer(K)
  L <- length(K)
  if (L < 1L || any(K < 1L)) stop("`K` must contain positive integers.", call. = FALSE)
  if (is.unsorted(K)) warning("`K` is usually increasing (coarse to fine resolutions).", call. = FALSE)
  m <- rep_len(as.integer(m), L)
  if (any(m < 1L)) stop("`m` must contain positive integers.", call. = FALSE)
  eps <- rep_len(eps, L)
  n <- nrow(locs)
  nt <- nrow(newlocs)
  if (max(K) > n / 2) stop("Too many regions for the number of observations.", call. = FALSE)
  inner <- kernel == "smooth"

  # Calibration split, drawn first (as in the original implementation).
  is_cal <- rep(FALSE, n)
  if (L > 1L) {
    if (!(calib_frac > 0 && calib_frac < 1)) stop("`calib_frac` must be in (0, 1).", call. = FALSE)
    train_idx <- sample.int(n, round((1 - calib_frac) * n))
    is_cal <- rep(TRUE, n)
    is_cal[train_idx] <- FALSE
  }
  cal_rows <- which(is_cal)

  bbox <- make_bbox(rbind(locs, newlocs), pad)
  delta <- overlap_to_delta(bbox, overlap)

  # ---- 1. partitions, knots and localisation weights --------------------
  t_part <- system.time({
    levs <- build_levels(locs, K, m, full_gp_max, nmax, full_gp_finest, shrink_m,
                         bbox, delta, inner, cores)
    levels <- vector("list", L)
    jobs <- list()
    for (l in seq_len(L)) {
      lev <- levs[[l]]
      geom <- lev$geom
      asg_new <- spvt_assign(geom, newlocs, inner = inner)
      tst <- split_pairs(asg_new, spvt_weights(geom, asg_new, newlocs, kernel, eps[l]), geom$K)
      asg_cal <- lev$asg[is_cal[lev$asg$i], , drop = FALSE]
      cal <- split_pairs(asg_cal, spvt_weights(geom, asg_cal, locs, kernel, eps[l]), geom$K)
      for (k in seq_len(geom$K)) {
        jobs[[length(jobs) + 1L]] <- list(
          l = l, idx = lev$members[[k]], kn = lev$knots[[k]],
          test_i = tst$i[[k]], test_w = tst$w[[k]],
          cal_i = cal$i[[k]], cal_w = cal$w[[k]])
      }
      levels[[l]] <- data.frame(
        level = l, K = geom$K, m = lev$m,
        full_gp_regions = sum(vapply(lev$knots, function(z) isTRUE(z$full), logical(1))),
        median_region_size = stats::median(lengths(lev$members)))
    }
  })[["elapsed"]]

  # ---- 2. resolution weights p(l) on the calibration set ----------------
  p <- 1
  cal_mse <- NULL
  t_cal <- system.time({
    if (L > 1L) {
      cjobs <- Filter(function(j) length(j$cal_i) > 0L, jobs)
      cres <- par_lapply(cjobs, function(j) {
        tr <- j$idx[!is_cal[j$idx]]
        mu <- if (length(tr)) {
          local_krige(locs[tr, , drop = FALSE], y[tr], j$kn,
                      locs[j$cal_i, , drop = FALSE], theta, var = FALSE)$mean
        } else rep(0, length(j$cal_i))
        list(l = j$l, i = j$cal_i, w = j$cal_w, mu = mu)
      }, cores)
      pos <- match(unlist(lapply(cres, `[[`, "i")), cal_rows)
      lv <- unlist(lapply(cres, function(z) rep.int(z$l, length(z$i))))
      w <- unlist(lapply(cres, `[[`, "w"))
      mu <- unlist(lapply(cres, `[[`, "mu"))
      ncal <- length(cal_rows)
      A <- accumulate(pos, lv, w * mu, ncal, L)
      D <- accumulate(pos, lv, w, ncal, L)
      y_cal <- y[cal_rows]
      obj <- function(x) {
        x <- pmax(x, 0)
        if (sum(x) <= 0) return(Inf)
        x <- x / sum(x)
        den <- drop(D %*% x)
        den[den == 0] <- 1
        mean((y_cal - drop(A %*% x) / den)^2)
      }
      opt <- stats::optim(rep(1 / L, L), obj, method = "L-BFGS-B", lower = rep(0, L))
      p <- pmax(opt$par, 0)
      p <- if (sum(p) > 0) p / sum(p) else rep(1 / L, L)
      Dl <- D
      Dl[Dl == 0] <- 1
      cal_mse <- colMeans((y_cal - A / Dl)^2)
      names(cal_mse) <- paste0("l", seq_len(L))
    }
  })[["elapsed"]]

  # ---- 3. local predictions and mixing -----------------------------------
  t_pred <- system.time({
    pjobs <- Filter(function(j) length(j$test_i) > 0L, jobs)
    pres <- par_lapply(pjobs, function(j) {
      pr <- if (length(j$idx)) {
        local_krige(locs[j$idx, , drop = FALSE], y[j$idx], j$kn,
                    newlocs[j$test_i, , drop = FALSE], theta)
      } else {
        list(mean = rep(0, length(j$test_i)),
             var = rep(theta[["sigma2"]] + theta[["tau2"]], length(j$test_i)))
      }
      list(l = j$l, i = j$test_i, w = j$test_w, mu = pr$mean, v = pr$var)
    }, cores)
    ii <- unlist(lapply(pres, `[[`, "i"))
    lv <- unlist(lapply(pres, function(z) rep.int(z$l, length(z$i))))
    w <- unlist(lapply(pres, `[[`, "w"))
    mu <- unlist(lapply(pres, `[[`, "mu"))
    v <- unlist(lapply(pres, `[[`, "v"))
    M <- accumulate(ii, lv, w * mu, nt, L)
    S <- accumulate(ii, lv, w * (v + mu^2), nt, L)
    D <- accumulate(ii, lv, w, nt, L)
    den <- drop(D %*% p)
    mean <- drop(M %*% p) / den
    var <- pmax(drop(S %*% p) / den - mean^2, theta[["tau2"]])
    Dl <- D
    Dl[Dl == 0] <- NA
    res_mean <- M / Dl
    colnames(res_mean) <- paste0("l", seq_len(L))
  })[["elapsed"]]

  names(p) <- paste0("l", seq_len(L))
  out <- new_prediction(mean, var, alpha, method,
                        c(partition = t_part, calibration = t_cal, prediction = t_pred),
                        weights = p, resolution_mean = res_mean,
                        resolutions = do.call(rbind, levels),
                        calibration_mse = cal_mse)
  if (nsim > 0) {
    out$draws <- matrix(stats::rnorm(nsim * nt, out$mean, out$sd), nsim, nt, byrow = TRUE)
  }
  out
}

#' Multi-Resolution Ensemble of Predictive Processes (MREPP)
#'
#' Spatial prediction with the MREPP (Definition 3 and Algorithm D.2 of the
#' paper). For each resolution \eqn{l = 1, \dots, L} the domain is split into
#' \eqn{K_l} overlapping regions by [spvt()], a predictive process with
#' \eqn{m_l} support-point knots is fitted in every region, and the local
#' predictions are combined with localisation-kernel weights
#' \eqn{\pi_k(s \mid S_{l,k})}. The resolutions are then mixed with weights
#' \eqn{p(l)} that minimise the squared prediction error on a held-out
#' calibration set, so that coarse (robust) and fine (accurate) resolutions
#' are balanced automatically.
#'
#' The predictive distribution at each location is summarised by its mean and
#' variance (moment matching of the mixture in Definition 3); intervals are
#' the corresponding Gaussian central intervals, which equal the HPD
#' intervals of that Gaussian.
#'
#' @inheritParams gp_full
#' @param K Integer vector of the number of regions \eqn{K_1 < \dots < K_L}
#'   per resolution. `K[l] = 1` gives a global predictive process at that
#'   resolution.
#' @param m Integer vector (recycled to length \eqn{L}) of the number of
#'   support points per region at each resolution, typically decreasing.
#'   [default_resolutions()] gives the paper's choice of `K` and `m`.
#' @param overlap Overlap between neighbouring regions, see [spvt()].
#' @param kernel How local predictions are patched within a resolution,
#'   with weights \eqn{\pi_k(s \mid S_k) \propto K(s, u_k) I(s \in S_k)}:
#'   * `"hard"` (default): \eqn{K(s, u_k) = \exp(-\|s - u_k\|^2 /
#'     (2\epsilon))}. Because of the truncation to \eqn{S_k}, the weights,
#'     and hence the predictive mean, jump where a location enters or leaves
#'     a region: no continuity across region boundaries. This is the kernel
#'     used for the experiments in the paper.
#'   * `"smooth"`: the kernel of Section 3.1, \eqn{K(s, u_k) =
#'     \exp(-\|s - u_k\|^2 / \mathrm{dist}(s, \partial S_k)^2)}, which
#'     vanishes on the boundary of \eqn{S_k}, so the predictive mean is
#'     continuous. The transition between neighbouring regions takes place
#'     within the overlap: a larger `overlap` (e.g. 1) gives a gentler
#'     transition; with the default 0.1 it is continuous but steep.
#' @param eps Variance \eqn{\epsilon} of the `"hard"` kernel (squared units
#'   of the coordinates), recycled over resolutions. Small values approach
#'   assignment to the nearest site, large values give equal weights to all
#'   regions covering a location. Ignored by `"smooth"`.
#' @param calib_frac Fraction of the observations held out to estimate the
#'   resolution weights (only used when there is more than one resolution).
#' @param full_gp_max Regions with at most this many observations use all of
#'   them as knots, i.e. a local full GP, instead of a predictive process.
#' @param full_gp_finest If `TRUE`, the finest resolution always uses local
#'   full GPs.
#' @param nmax Support points are computed from at most `nmax` randomly chosen
#'   locations.
#' @param pad Padding of the bounding box, see [spvt()].
#' @param nsim If positive, `nsim` draws from the predictive distribution are
#'   returned in `draws` (an `nsim` by `N` matrix), e.g. for sample-based
#'   scores.
#' @param cores Number of cores for parallel computation (default 1). With
#'   `cores > 1` the SPVT partitions of all resolutions are built in
#'   parallel, then the support points of all regions, the calibration fits
#'   and the local predictions are each distributed over `cores` workers
#'   (forked processes on Linux/macOS; a socket cluster on Windows, which
#'   needs the package to be installed). With `cores = 1` everything runs in
#'   one R process, although [support::sp()] may itself use several OpenMP
#'   threads. Runs with `cores > 1` are reproducible after
#'   `RNGkind("L'Ecuyer-CMRG"); set.seed(...)`, but differ from runs with
#'   `cores = 1` because random numbers are drawn in a different order.
#'
#' @return An object of class `"spatial_prediction"` (see [gp_full()]) with,
#'   in addition,
#'   \item{weights}{the estimated resolution weights \eqn{p(l)};}
#'   \item{resolution_mean}{an `N` by `L` matrix with the EPP predictive mean
#'     of each resolution;}
#'   \item{resolutions}{a data frame describing each resolution (`K`, `m`,
#'     number of regions that use a local full GP, median region size);}
#'   \item{calibration_mse}{the calibration MSE of each resolution;}
#'   \item{runtime}{seconds spent on partitioning (including support points),
#'     calibration and prediction;}
#'   \item{draws}{predictive draws if `nsim > 0`.}
#'
#' @seealso [epp()], [pp()], [gp_full()], [default_resolutions()],
#'   [score_predictions()]
#' @examples
#' d <- simulate_gp_data(n = 1000, n_test = 200, outlier_frac = 0.01, seed = 1)
#' res <- default_resolutions(1000, alpha = c(0, 0.2, 0.4, 0.5), mmax = 100)
#' fit <- mrepp(d$y, d$locs, d$newlocs, d$theta, K = res$K, m = res$m)
#' fit
#' score_predictions(d$y_test, fit)
#' @export
mrepp <- function(y, locs, newlocs, theta, K, m, alpha = 0.1, overlap = 0.1,
                  kernel = c("hard", "smooth"), eps = 10, calib_frac = 0.2,
                  full_gp_max = 250, full_gp_finest = TRUE, nmax = 10000, pad = 0.1,
                  nsim = 0, cores = 1) {
  kernel <- match.arg(kernel)
  ensemble_fit(y, locs, newlocs, theta, K, m, alpha, overlap, kernel, eps,
               calib_frac, full_gp_max, full_gp_finest, shrink_m = FALSE, nmax,
               pad, nsim, cores, method = sprintf("MREPP(L = %d)", length(K)))
}

#' Ensemble of Predictive Processes (EPP)
#'
#' Spatial prediction with the EPP(K, m) of Definition 1: the domain is split
#' into `K` overlapping regions by [spvt()], a predictive process with `m`
#' support-point knots is fitted in each region, and the local predictive
#' distributions are mixed with localisation-kernel weights. This is the
#' MREPP with a single resolution.
#'
#' @inheritParams mrepp
#' @param K Number of regions.
#' @param m Number of support points per region.
#' @param shrink_m If `TRUE` (as in the original implementation) and the
#'   smallest region has fewer than `m` observations, `m` is reduced to 70% of
#'   the smallest region size.
#'
#' @return A `"spatial_prediction"` object, see [mrepp()].
#' @seealso [mrepp()]
#' @examples
#' d <- simulate_gp_data(n = 1000, n_test = 200, seed = 1)
#' K <- round(1000^0.4)
#' fit <- epp(d$y, d$locs, d$newlocs, d$theta, K = K, m = round(0.5 * 1000 / K))
#' score_predictions(d$y_test, fit)
#' @export
epp <- function(y, locs, newlocs, theta, K, m, alpha = 0.1, overlap = 0.1,
                kernel = c("hard", "smooth"), eps = 10, full_gp_max = 250,
                shrink_m = TRUE, nmax = 10000, pad = 0.1, nsim = 0, cores = 1) {
  kernel <- match.arg(kernel)
  if (length(K) != 1L || length(m) != 1L) stop("`K` and `m` must be single numbers.", call. = FALSE)
  ensemble_fit(y, locs, newlocs, theta, K, m, alpha, overlap, kernel, eps,
               calib_frac = NA, full_gp_max, full_gp_finest = FALSE, shrink_m = shrink_m,
               nmax, pad, nsim, cores, method = sprintf("EPP(K = %d)", as.integer(K)))
}
