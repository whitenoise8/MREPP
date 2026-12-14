#' Matérn covariance matrix
#'
#' Computes the (latent, nugget-free) Matérn covariance between two sets of
#' locations,
#' \deqn{c(s, s') = \sigma^2 \frac{2^{1-\nu}}{\Gamma(\nu)}
#'   (d/\phi)^\nu K_\nu(d/\phi), \qquad d = \|s - s'\|_2,}
#' which is the parameterisation of `fields::stationary.cov(...,
#' Covariance = "Matern")` and of `GpGp::matern_isotropic`.
#'
#' @param x1 Numeric matrix of locations (one row per location).
#' @param x2 Optional second matrix of locations. If `NULL`, the covariance of
#'   `x1` with itself is returned.
#' @param theta Covariance parameters, see [check_theta()]:
#'   `c(sigma2, range, tau2, nu)`. Only `sigma2`, `range` and `nu` are used
#'   here; the nugget `tau2` is *not* added to the diagonal.
#'
#' @return A `nrow(x1)` by `nrow(x2)` covariance matrix.
#' @examples
#' s <- matrix(runif(10), ncol = 2)
#' matern_cov(s, theta = c(1, 0.2, 0.1, 1.5))
#' @export
matern_cov <- function(x1, x2 = NULL, theta) {
  theta <- check_theta(theta)
  x1 <- as.matrix(x1)
  x2 <- if (is.null(x2)) x1 else as.matrix(x2)
  d <- cross_dist(x1, x2)
  theta[["sigma2"]] * matern_corr(d / theta[["range"]], theta[["nu"]])
}

# Euclidean cross-distance matrix computed from coordinate differences
# (avoids the cancellation error of the |x|^2 + |y|^2 - 2xy trick, which matters
# for e.g. longitude/latitude coordinates).
cross_dist <- function(x1, x2) {
  d2 <- 0
  for (j in seq_len(ncol(x1))) {
    d2 <- d2 + outer(x1[, j], x2[, j], "-")^2
  }
  sqrt(d2)
}

# Matérn correlation as a function of the scaled distance r = d / range.
matern_corr <- function(r, nu) {
  if (nu == 0.5) return(exp(-r))
  if (nu == 1.5) return((1 + r) * exp(-r))
  if (nu == 2.5) return((1 + r + r^2 / 3) * exp(-r))
  out <- r
  pos <- r > 0
  out[!pos] <- 1
  rp <- r[pos]
  out[pos] <- (2^(1 - nu) / gamma(nu)) * rp^nu * besselK(rp, nu)
  out
}

#' Check and name covariance parameters
#'
#' All functions in the package use the parameter vector
#' `theta = c(sigma2, range, tau2, nu)`:
#' \describe{
#'   \item{sigma2}{marginal variance \eqn{\eta^2} of the latent process;}
#'   \item{range}{Matérn range \eqn{\phi};}
#'   \item{tau2}{nugget variance \eqn{\tau^2};}
#'   \item{nu}{Matérn smoothness \eqn{\nu}.}
#' }
#' Unnamed vectors are interpreted in this order. Named vectors may be given
#' in any order.
#'
#' @param theta Numeric vector of length 4.
#' @return The named parameter vector.
#' @seealso [theta_from_gpgp()] to convert a `GpGp::fit_model()` fit.
#' @examples
#' check_theta(c(1.5, 0.21, 0.25, 1.5))
#' @export
check_theta <- function(theta) {
  nms <- c("sigma2", "range", "tau2", "nu")
  if (!is.numeric(theta) || length(theta) != 4L || anyNA(theta)) {
    stop("`theta` must be a numeric vector c(sigma2, range, tau2, nu).", call. = FALSE)
  }
  if (!is.null(names(theta)) && all(nms %in% names(theta))) {
    theta <- theta[nms]
  } else {
    names(theta) <- nms
  }
  if (any(theta[c("sigma2", "range", "nu")] <= 0) || theta[["tau2"]] < 0) {
    stop("`theta` needs sigma2, range, nu > 0 and tau2 >= 0.", call. = FALSE)
  }
  theta
}

#' Convert a GpGp Matérn fit to `theta`
#'
#' `GpGp::fit_model(..., covfun_name = "matern_isotropic")` returns
#' `covparms = c(variance, range, smoothness, nugget_ratio)`, where the nugget
#' variance is `variance * nugget_ratio`. This helper returns the
#' corresponding `theta = c(sigma2, range, tau2, nu)` used by this package.
#'
#' @param fit A fitted object returned by `GpGp::fit_model()` with the
#'   `"matern_isotropic"` covariance, or its numeric `covparms` vector.
#' @return Named numeric vector `c(sigma2, range, tau2, nu)`.
#' @examples
#' theta_from_gpgp(c(0.92, 6.82, 0.23, 0.00065))
#' @export
theta_from_gpgp <- function(fit) {
  cp <- unname(if (is.list(fit)) fit$covparms else fit)
  if (length(cp) != 4L) {
    stop("Expected the 4 'matern_isotropic' covariance parameters.", call. = FALSE)
  }
  check_theta(c(sigma2 = cp[1], range = cp[2], tau2 = cp[1] * cp[4], nu = cp[3]))
}
