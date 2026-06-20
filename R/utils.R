## Integration grid and target-quantile helpers. ------------------------------

#' Gauss-Legendre nodes and weights on the trimming window (Golub-Welsch).
#'
#' An open rule: nodes lie strictly inside `(a, b)`, so the divergent Pareto/GEV
#' bases are never evaluated at the endpoints. Far more accurate than the trapezoid
#' rule for the smooth L-moment integrands. Nodes are returned in ascending order
#' (the covariance cumsum identity relies on it).
#' @noRd
quad_grid <- function(n_grid, trim = c(0, 1)) {
  a <- trim[1]; b <- trim[2]
  if (n_grid < 2L) return(list(u = (a + b) / 2, w = b - a))
  k <- seq_len(n_grid - 1L)
  beta <- k / sqrt(4 * k^2 - 1)                    # Jacobi off-diagonal
  J <- matrix(0, n_grid, n_grid)
  J[cbind(k, k + 1L)] <- beta; J[cbind(k + 1L, k)] <- beta
  ev <- eigen(J, symmetric = TRUE)
  x <- ev$values; w <- 2 * (ev$vectors[1, ])^2     # weights from first eigvec row
  o <- order(x)
  list(u = (b - a) / 2 * x[o] + (a + b) / 2, w = (b - a) / 2 * w[o])
}

#' Coerce a target into a quantile-function closure plus a sample size.
#' @noRd
as_quantile_target <- function(q) {
  if (is.numeric(q) && is.null(dim(q))) {
    if (length(q) == 0L || !any(is.finite(q)))
      stop("`q` is empty or has no finite values.", call. = FALSE)
    n <- sum(is.finite(q))
    Qhat <- function(u) stats::quantile(q, probs = u, names = FALSE,
                                        type = 7, na.rm = TRUE)
    list(Qhat = Qhat, n = n)
  } else if (is.function(q)) {
    list(Qhat = q, n = NA_integer_)
  } else if (inherits(q, "qfmix")) {
    list(Qhat = q$Qhat, n = q$n)
  } else {
    stop("`q` must be a numeric sample, a quantile function, or a qfmix object.",
         call. = FALSE)
  }
}
