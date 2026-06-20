#' Simulate from a known quantile-function mixture
#'
#' Draws `u ~ U(0,1)` and returns `x = Q_mu(u)` for a mixture
#' `Q_mu = sum_j lambda_j Q_j` on the chosen basis -- a ground truth for
#' recovery checks.
#'
#' @param n Sample size.
#' @param basis Basis name (see [qfmix_basis()]).
#' @param p Sieve dimension.
#' @param lambda True weights (length `p`); default a decaying non-negative vector.
#' @return A numeric sample with attribute `"true_lambda"`.
#' @export
sim_qmix <- function(n = 1000L, basis = "pareto", p = 3L, lambda = NULL) {
  B <- qfmix_basis(basis, p = p)
  if (is.null(lambda)) lambda <- 0.5^(seq_len(p) - 1)
  u <- stats::runif(n)
  x <- as.numeric(B$eval(u) %*% lambda)
  structure(x, true_lambda = lambda, basis = basis)
}
