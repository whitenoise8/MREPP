#' Precipitation anomalies in the United States, 1962
#'
#' Annual total precipitation anomalies observed in 1962 at 7352 weather
#' stations in the contiguous United States, spatially non-uniformly
#' distributed. This is the "Anomalies" dataset of Section 5.2 of the paper,
#' also analysed by Song, Dai and Genton (2025).
#'
#' @format A data frame with 7352 rows and 3 columns:
#' \describe{
#'   \item{lon}{longitude (degrees);}
#'   \item{lat}{latitude (degrees);}
#'   \item{z}{precipitation anomaly (not centred).}
#' }
#' @source As used in Song, Y., Dai, W. and Genton, M. G. (2025). Large-scale
#'   low-rank Gaussian process prediction with support points. *Journal of the
#'   American Statistical Association*, 120(550), 1189-1200.
#' @examples
#' data(anom1962)
#' plot(anom1962$lon, anom1962$lat, col = hcl.colors(20)[cut(anom1962$z, 20)],
#'      pch = 16, cex = 0.4, asp = 1, xlab = "Longitude", ylab = "Latitude")
"anom1962"
