#' MREPP: Multi-Resolution Ensembles of Predictive Processes
#'
#' Scalable and robust spatial prediction with Gaussian processes, following
#' Bianco and Klein, "Scalable and Robust Spatial Prediction via
#' Multi-Resolution Ensembles of Predictive Processes".
#'
#' Main functions:
#' \describe{
#'   \item{[mrepp()]}{multi-resolution ensemble of predictive processes;}
#'   \item{[epp()]}{ensemble of predictive processes on a single partition;}
#'   \item{[spvt()]}{support-points-based Voronoi tessellation with overlap;}
#'   \item{[gp_full()], [pp()]}{baselines: full GP and global predictive
#'     process with support points;}
#'   \item{[default_resolutions()], [score_predictions()],
#'     [simulate_gp_data()], [theta_from_gpgp()]}{helpers.}
#' }
#'
#' All methods take the covariance parameters
#' `theta = c(sigma2, range, tau2, nu)` of a zero-mean Matérn GP with nugget
#' as given (see [check_theta()]); estimate them beforehand, e.g. with
#' `GpGp::fit_model()` and [theta_from_gpgp()].
#'
#' @keywords internal
"_PACKAGE"
