# ---------------------------------------------------------------------------
# Low-level predictors shared by all methods
# ---------------------------------------------------------------------------

# Cholesky factor with an adaptive jitter fallback for near-singular matrices.
safe_chol <- function(A) {
  R <- tryCatch(chol(A), error = function(e) NULL)
  if (!is.null(R)) return(R)
  scale <- mean(diag(A))
  jit <- 1e-10 * scale
  for (i in 1:8) {
    R <- tryCatch(chol(A + diag(jit, nrow(A))), error = function(e) NULL)
    if (!is.null(R)) {
      if (jit > 1e-6 * scale) {
        warning(sprintf("Matrix close to singular: added jitter %.2e to the diagonal.", jit),
                call. = FALSE)
      }
      return(R)
    }
    jit <- jit * 10
  }
  stop("Covariance matrix is not positive definite, even after adding jitter.",
       call. = FALSE)
}

# Kriging with an exact GP: predictive mean and variance (nugget included) at
# Xnew given observations y at X. Implements (A.2) of the supplement.
gp_krige <- function(X, y, Xnew, theta, var = TRUE) {
  if (nrow(Xnew) == 0L) return(list(mean = numeric(0), var = numeric(0)))
  R <- safe_chol(matern_cov(X, theta = theta) + diag(theta[["tau2"]], nrow(X)))
  Ctn <- matern_cov(Xnew, X, theta)
  a <- backsolve(R, backsolve(R, y, transpose = TRUE))
  mu <- drop(Ctn %*% a)
  if (!var) return(list(mean = mu))
  V <- backsolve(R, t(Ctn), transpose = TRUE)
  v <- theta[["sigma2"]] + theta[["tau2"]] - colSums(V^2)
  list(mean = mu, var = pmax(v, theta[["tau2"]]))
}

# Kriging with a predictive process with knots `knots`: (A.4) of the
# supplement, computed with the Woodbury identity in O(n m^2).
pp_krige <- function(X, y, knots, Xnew, theta, var = TRUE) {
  if (nrow(Xnew) == 0L) return(list(mean = numeric(0), var = numeric(0)))
  tau2 <- theta[["tau2"]]
  Cns <- matern_cov(X, knots, theta)
  Cts <- matern_cov(Xnew, knots, theta)
  Css <- matern_cov(knots, theta = theta)
  RA <- safe_chol(crossprod(Cns) + tau2 * Css)
  b <- backsolve(RA, backsolve(RA, crossprod(Cns, y), transpose = TRUE))
  mu <- drop(Cts %*% b)
  if (!var) return(list(mean = mu))
  Rs <- safe_chol(Css)
  q1 <- colSums(backsolve(Rs, t(Cts), transpose = TRUE)^2) # c' Css^-1 c
  q2 <- colSums(backsolve(RA, t(Cts), transpose = TRUE)^2) # c' A^-1 c
  v <- theta[["sigma2"]] + tau2 - q1 + tau2 * q2
  list(mean = mu, var = pmax(v, tau2))
}

# Dispatch: `kn` is the output of select_knots(). When the knots are the data
# themselves the PP coincides with the exact GP, which is computed directly
# (better conditioned than the Woodbury form).
local_krige <- function(X, y, kn, Xnew, theta, var = TRUE) {
  if (isTRUE(kn$full)) gp_krige(X, y, Xnew, theta, var)
  else pp_krige(X, y, kn$knots, Xnew, theta, var)
}

# Knot selection in a region: support points of the region's locations, or
# all locations ("full" local GP) when the region is small.
#   m        number of support points
#   full_max regions with at most this many points use all of them
#   nmax     at most nmax randomly chosen locations are used to compute SPs
select_knots <- function(X, m, full_max = 0, nmax = 10000, force_full = FALSE,
                         omp = TRUE) {
  nr <- nrow(X)
  if (force_full || nr <= full_max || m >= nr) {
    return(list(knots = X, full = TRUE))
  }
  Xs <- if (nr > nmax) X[sample.int(nr, nmax), , drop = FALSE] else X
  sp <- support::sp(m, ncol(X), dist.samp = Xs, par.flg = omp)$sp
  list(knots = sp, full = FALSE)
}

# ---------------------------------------------------------------------------
# Output object
# ---------------------------------------------------------------------------

new_prediction <- function(mean, var, alpha, method, runtime, ...) {
  sd <- sqrt(var)
  z <- stats::qnorm(1 - alpha / 2)
  structure(
    c(list(mean = mean, sd = sd,
           lower = mean - z * sd, upper = mean + z * sd,
           alpha = alpha, method = method,
           runtime = runtime_vector(runtime)),
      list(...)),
    class = "spatial_prediction"
  )
}

runtime_vector <- function(x) {
  out <- c(partition = 0, calibration = 0, prediction = 0)
  out[names(x)] <- x
  c(out, total = sum(out))
}

#' @export
print.spatial_prediction <- function(x, ...) {
  cat("Spatial prediction:", x$method, "\n")
  cat("  test locations :", length(x$mean), "\n")
  cat(sprintf("  intervals      : %g%% central (Gaussian)\n", 100 * (1 - x$alpha)))
  if (!is.null(x$weights)) {
    cat("  resolution weights p(l):",
        paste(formatC(x$weights, digits = 3, format = "f"), collapse = " "), "\n")
  }
  cat("  runtime (sec)  :",
      paste(names(x$runtime), formatC(x$runtime, digits = 2, format = "f"),
            sep = " = ", collapse = ", "), "\n")
  invisible(x)
}

#' @export
as.data.frame.spatial_prediction <- function(x, ...) {
  data.frame(mean = x$mean, sd = x$sd, lower = x$lower, upper = x$upper)
}

check_inputs <- function(y, locs, newlocs) {
  locs <- as.matrix(locs)
  newlocs <- as.matrix(newlocs)
  if (!is.numeric(locs) || !is.numeric(newlocs)) {
    stop("`locs` and `newlocs` must be numeric matrices.", call. = FALSE)
  }
  if (ncol(locs) != ncol(newlocs)) {
    stop("`locs` and `newlocs` must have the same number of columns.", call. = FALSE)
  }
  if (!is.numeric(y) || length(y) != nrow(locs)) {
    stop("`y` must be numeric with one value per row of `locs`.", call. = FALSE)
  }
  if (anyNA(y) || anyNA(locs) || anyNA(newlocs)) {
    stop("Missing values are not allowed in `y`, `locs` or `newlocs`.", call. = FALSE)
  }
  dimnames(locs) <- NULL
  dimnames(newlocs) <- NULL
  list(y = as.numeric(y), locs = locs, newlocs = newlocs)
}

# ---------------------------------------------------------------------------
# Exported baselines
# ---------------------------------------------------------------------------

#' Prediction with the full Gaussian process
#'
#' Exact kriging with a zero-mean Gaussian process with Matérn covariance and
#' Gaussian nugget. Costs \eqn{O(n^3)}; use it as a benchmark for moderate `n`.
#'
#' @param y Numeric vector of `n` observations (centre it first: the model has
#'   zero mean).
#' @param locs `n` by 2 matrix of observed locations.
#' @param newlocs `N` by 2 matrix of prediction locations.
#' @param theta Covariance parameters `c(sigma2, range, tau2, nu)`, see
#'   [check_theta()].
#' @param alpha Miscoverage level of the predictive intervals (default `0.1`
#'   gives 90% intervals).
#'
#' @return An object of class `"spatial_prediction"`: a list with the
#'   predictive `mean`, standard deviation `sd` (nugget included), interval
#'   bounds `lower`/`upper`, `alpha`, `method` and `runtime` (seconds).
#' @seealso [mrepp()], [epp()], [pp()], [score_predictions()]
#' @examples
#' d <- simulate_gp_data(n = 300, n_test = 50, seed = 1)
#' fit <- gp_full(d$y, d$locs, d$newlocs, d$theta)
#' score_predictions(d$y_test, fit)
#' @export
gp_full <- function(y, locs, newlocs, theta, alpha = 0.1) {
  theta <- check_theta(theta)
  inp <- check_inputs(y, locs, newlocs)
  tm <- system.time(pr <- gp_krige(inp$locs, inp$y, inp$newlocs, theta))[["elapsed"]]
  new_prediction(pr$mean, pr$var, alpha, "GP", c(prediction = tm))
}

#' Prediction with a global predictive process with support-point knots
#'
#' The predictive process (PP) of Banerjee et al. (2008) with `m` knots chosen
#' as support points of the observed locations (Song, Dai and Genton, 2025).
#' This is the MREPP with a single resolution and a single region.
#'
#' @inheritParams gp_full
#' @param m Number of knots (support points).
#' @param nmax Support points are computed from at most `nmax` randomly chosen
#'   locations (for speed with very large `n`).
#' @param knots Optional matrix of knots; if given, `m` and `nmax` are ignored.
#'
#' @return A `"spatial_prediction"` object, see [gp_full()], with the `knots`
#'   used.
#' @references Song, Y., Dai, W. and Genton, M. G. (2025). Large-scale low-rank
#'   Gaussian process prediction with support points. *Journal of the American
#'   Statistical Association*, 120(550), 1189-1200.
#' @examples
#' d <- simulate_gp_data(n = 500, n_test = 50, seed = 1)
#' fit <- pp(d$y, d$locs, d$newlocs, d$theta, m = 50)
#' score_predictions(d$y_test, fit)
#' @export
pp <- function(y, locs, newlocs, theta, m, alpha = 0.1, nmax = 10000, knots = NULL) {
  theta <- check_theta(theta)
  inp <- check_inputs(y, locs, newlocs)
  t1 <- system.time({
    kn <- if (is.null(knots)) select_knots(inp$locs, m, full_max = 0, nmax = nmax)
          else list(knots = as.matrix(knots), full = FALSE)
  })[["elapsed"]]
  t3 <- system.time(pr <- local_krige(inp$locs, inp$y, kn, inp$newlocs, theta))[["elapsed"]]
  new_prediction(pr$mean, pr$var, alpha, "PP", c(partition = t1, prediction = t3),
                 knots = kn$knots)
}
