## Quantile basis families and the L-moment weighting functions. --------------

#' Orthonormal shifted Legendre polynomials on the unit interval
#'
#' Columns 1..L are `phi_0, ..., phi_{L-1}` with
#' `phi_k(u) = sqrt(2k+1) P_k(2u - 1)`, orthonormal on `[0, 1]`. The generalized
#' moment `integral Q(u) phi_{r-1}(u) du` is the projection of the quantile
#' function onto `phi_{r-1}`; it equals Hosking's (1990) classical L-moment up to
#' the `sqrt(2r-1)` orthonormalisation factor (`phi_0 = 1`, so the first equals
#' the mean). These orthonormal moments -- not Hosking's classical scaling -- are
#' what `qfmix` matches and reports.
#'
#' @param u Numeric vector in `[0, 1]`.
#' @param L Number of polynomials.
#' @return An `length(u) x L` matrix.
#' @export
shifted_legendre <- function(u, L) {
  x <- 2 * u - 1
  P <- matrix(0, length(u), L)
  P[, 1] <- 1
  if (L >= 2) P[, 2] <- x
  if (L >= 3) for (k in 3:L) {
    kk <- k - 1
    P[, k] <- ((2 * kk - 1) * x * P[, k - 1] - (kk - 1) * P[, k - 2]) / kk
  }
  sweep(P, 2, sqrt(2 * (0:(L - 1)) + 1), "*")
}

#' Construct a quantile basis
#'
#' @param type One of `"polynomial"`, `"legendre"`, `"pareto"`, `"gev"`,
#'   `"empirical"`.
#' @param p Number of basis functions (sieve dimension). Ignored for
#'   `"empirical"` (set by the controls).
#' @param controls For `"empirical"`: a list of numeric vectors (or a matrix with
#'   one column per control unit) of control observations whose empirical quantile
#'   functions form the basis.
#' @return An object of class `"qfmix_basis"` with `eval(u)` and `deriv(u)`.
#' @export
qfmix_basis <- function(type = c("polynomial", "legendre", "pareto", "gev",
                                 "empirical"),
                        p = 4L, controls = NULL) {
  type <- match.arg(type)
  if (type == "empirical") {
    if (is.matrix(controls)) controls <- asplit(controls, 2)
    if (is.null(controls)) stop("`controls` required for the empirical basis.",
                                call. = FALSE)
    p <- length(controls)
    eval <- function(u) vapply(controls, function(cj)
      stats::quantile(cj, probs = u, names = FALSE, type = 7, na.rm = TRUE),
      numeric(length(u)))
  } else {
    eval <- switch(type,
      polynomial = function(u) outer(u, 0:(p - 1), `^`),
      legendre   = function(u) shifted_legendre(u, p),
      pareto     = function(u) vapply(1:p, function(k) (1 - (1 - u)^k) / k,
                                      numeric(length(u))),
      gev        = function(u) {
        tt <- -log(pmin(pmax(u, 1e-12), 1 - 1e-12))
        vapply(1:p, function(k) (1 - tt^k) / k, numeric(length(u)))
      })
  }
  ## Generic numeric derivative (central difference); used for density inversion
  ## and the L-moment covariance kernel.
  deriv <- function(u) {
    h <- 1e-5
    up <- pmin(u + h, 1 - 1e-9); dn <- pmax(u - h, 1e-9)
    (eval(up) - eval(dn)) / (up - dn)
  }
  structure(list(type = type, p = p, eval = eval, deriv = deriv),
            class = "qfmix_basis")
}

#' @export
print.qfmix_basis <- function(x, ...) {
  cat(sprintf("qfmix quantile basis: type = %s, p = %d\n", x$type, x$p))
  invisible(x)
}
