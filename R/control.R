#' Control parameters for [qfmix()]
#'
#' @param ridge_jitter Small value added to the QP Hessian diagonal for numerical
#'   positive-definiteness. Default `1e-8`.
#' @param mono_grid Number of grid points for the monotonicity constraint
#'   `D lambda >= 0`. Default `200`.
#' @return A list of class `"qfmix_control"`.
#' @export
qfmix_control <- function(ridge_jitter = 1e-8, mono_grid = 200L) {
  structure(list(ridge_jitter = ridge_jitter, mono_grid = as.integer(mono_grid)),
            class = "qfmix_control")
}
