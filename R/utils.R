# Parallel lapply: forked workers on Unix-alikes, a PSOCK cluster elsewhere
# (options(MREPP.backend = "psock") forces the cluster, e.g. for testing).
par_lapply <- function(X, FUN, cores = 1L) {
  cores <- as.integer(cores)
  if (cores <= 1L || length(X) <= 1L) return(lapply(X, FUN))
  cores <- min(cores, length(X))
  backend <- getOption("MREPP.backend", if (.Platform$OS.type == "unix") "fork" else "psock")
  if (backend == "fork") {
    out <- parallel::mclapply(X, FUN, mc.cores = cores, mc.preschedule = TRUE)
    bad <- vapply(out, inherits, logical(1), what = "try-error")
    if (any(bad)) stop("A parallel worker failed: ", conditionMessage(attr(out[[which(bad)[1]]], "condition")),
                       call. = FALSE)
    return(out)
  }
  cl <- parallel::makeCluster(cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterSetRNGStream(cl, sample.int(.Machine$integer.max, 1))
  parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(MREPP)))
  # round-robin chunks (jobs are often sorted by size) and one transfer of FUN
  # per worker
  chunk <- (seq_along(X) - 1L) %% cores + 1L
  idx <- split(seq_along(X), chunk)
  res <- parallel::parLapply(cl, lapply(idx, function(i) X[i]),
                             function(xs, .work) lapply(xs, .work), .work = FUN)
  out <- vector("list", length(X))
  for (j in seq_along(idx)) out[idx[[j]]] <- res[[j]]
  out
}

#' Default coarse-to-fine resolutions
#'
#' Builds the number of regions \eqn{K_l = n^{\alpha_l}} and the number of
#' support points per region
#' \eqn{m_l = \min\{m_{max}, (n/K_l)^{2/\gamma}, 0.5\, n/K_l\}}
#' used in the paper (Section 5.1). The term \eqn{(n/K_l)^{2/\gamma}} is used
#' only when `gamma` is supplied and larger than 2.
#'
#' @param n Number of observations.
#' @param alpha Increasing exponents \eqn{\alpha_1 < \dots < \alpha_L} in
#'   \[0, 1); \eqn{\alpha_1 = 0} gives a global PP as the coarsest resolution.
#' @param mmax Upper bound on the number of support points per region.
#' @param gamma Optional eigenvalue-decay parameter \eqn{\gamma} (roughly
#'   \eqn{\nu + 1} for a Matérn process in two dimensions).
#'
#' @return A list with integer vectors `K` and `m`.
#' @examples
#' default_resolutions(7000, alpha = c(0, 0.2, 0.4, 0.5), mmax = 100)
#' @export
default_resolutions <- function(n, alpha = c(0, 0.2, 0.4, 0.5), mmax = 100, gamma = NULL) {
  if (any(alpha < 0 | alpha >= 1)) stop("`alpha` must lie in [0, 1).", call. = FALSE)
  K <- as.integer(round(n^sort(alpha)))
  m <- pmin(mmax, round(0.5 * n / K))
  if (!is.null(gamma) && gamma > 2) m <- pmin(m, round((n / K)^(2 / gamma)))
  list(K = K, m = as.integer(pmax(m, 1)))
}

#' Scores for probabilistic spatial predictions
#'
#' Point and probabilistic scores of Gaussian predictive distributions, as
#' used in the paper: root mean squared error, mean absolute error, continuous
#' ranked probability score (closed form for the Gaussian), log predictive
#' score (negative log density), empirical coverage and mean width of the
#' predictive intervals, and the interval score of Gneiting and Raftery
#' (2007). Smaller is better for every score except coverage.
#'
#' @param y Observed values at the prediction locations.
#' @param pred A `"spatial_prediction"` object, or any list/data frame with
#'   elements `mean`, `sd`, `lower` and `upper`.
#' @param alpha Miscoverage level of the intervals; taken from `pred` if
#'   available, else `0.1`.
#' @return A named numeric vector of averaged scores.
#' @references Gneiting, T. and Raftery, A. E. (2007). Strictly proper scoring
#'   rules, prediction, and estimation. *Journal of the American Statistical
#'   Association*, 102(477), 359-378.
#' @examples
#' d <- simulate_gp_data(n = 300, n_test = 50, seed = 1)
#' score_predictions(d$y_test, gp_full(d$y, d$locs, d$newlocs, d$theta))
#' @export
score_predictions <- function(y, pred, alpha = NULL) {
  if (is.null(alpha)) alpha <- if (!is.null(pred$alpha)) pred$alpha else 0.1
  mu <- pred$mean; s <- pred$sd; lo <- pred$lower; up <- pred$upper
  z <- (y - mu) / s
  crps <- s * (z * (2 * stats::pnorm(z) - 1) + 2 * stats::dnorm(z) - 1 / sqrt(pi))
  lps <- -stats::dnorm(y, mu, s, log = TRUE)
  is <- (up - lo) + 2 / alpha * (lo - y) * (y < lo) + 2 / alpha * (y - up) * (y > up)
  c(RMSE = sqrt(mean((y - mu)^2)), MAE = mean(abs(y - mu)), CRPS = mean(crps),
    LPS = mean(lps), coverage = mean(y > lo & y < up), width = mean(up - lo),
    interval_score = mean(is))
}

#' Simulate data from a Gaussian process
#'
#' Draws locations uniformly on a square, a zero-mean Matérn Gaussian process
#' plus Gaussian nugget at training and test locations, and optionally
#' contaminates a fraction of the training observations by setting them to a
#' fixed value (Scenario 3 of the paper). Uses a dense Cholesky factorisation,
#' so keep `n + n_test` at a few thousand.
#'
#' @param n Number of training locations.
#' @param n_test Number of test locations.
#' @param theta Covariance parameters `c(sigma2, range, tau2, nu)`. The
#'   default is the paper's simulation setting (effective range 1).
#' @param domain Range of both coordinates.
#' @param outlier_frac Fraction of training observations to contaminate.
#' @param outlier_value Value assigned to the contaminated observations.
#' @param seed Optional seed passed to [set.seed()].
#'
#' @return A list with `locs`, `y` (possibly contaminated), `y_clean`,
#'   `newlocs`, `y_test` (never contaminated), `outliers` (indices into `y`)
#'   and `theta`.
#' @examples
#' d <- simulate_gp_data(n = 500, n_test = 100, outlier_frac = 0.01, seed = 1)
#' str(d)
#' @export
simulate_gp_data <- function(n, n_test = 500, theta = c(1.5, 0.21, 0.25, 1.5),
                             domain = c(-3, 3), outlier_frac = 0, outlier_value = 10,
                             seed = NULL) {
  theta <- check_theta(theta)
  if (!is.null(seed)) set.seed(seed)
  N <- n + n_test
  if (N > 8000) warning("Simulating ", N, " locations with a dense Cholesky can be slow.",
                        call. = FALSE)
  S <- matrix(stats::runif(2 * N, domain[1], domain[2]), ncol = 2)
  R <- safe_chol(matern_cov(S, theta = theta) + diag(1e-8 * theta[["sigma2"]], N))
  w <- drop(crossprod(R, stats::rnorm(N)))
  yall <- w + stats::rnorm(N, sd = sqrt(theta[["tau2"]]))
  y <- yall[seq_len(n)]
  out <- integer(0)
  if (outlier_frac > 0) {
    out <- sort(sample.int(n, max(1L, round(outlier_frac * n))))
  }
  y_cont <- y
  y_cont[out] <- outlier_value
  list(locs = S[seq_len(n), , drop = FALSE], y = y_cont, y_clean = y,
       newlocs = S[n + seq_len(n_test), , drop = FALSE], y_test = yall[n + seq_len(n_test)],
       outliers = out, theta = theta)
}
