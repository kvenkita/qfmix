## Sieve GMLM estimator: L-moment matching -> convex QP. ----------------------

#' Solve `min 1/2 y' H y - rhs' y  s.t.  ||y||_2 <= M` (KKT secular equation).
#'
#' The proper ridge-ball solution `y = (H + nu I)^{-1} rhs` with `nu >= 0` chosen
#' so `||y|| = M` (or `nu = 0` if the unconstrained solution is interior). This is
#' the H-metric projection, not a naive Euclidean radial clip; used by both the
#' estimator and the constrained bootstrap.
#' @keywords internal
ridge_ball_solve <- function(H, rhs, M) {
  p <- ncol(H)
  y <- as.numeric(solve(H, rhs))
  if (sqrt(sum(y^2)) <= M) return(y)
  f <- function(nu) sqrt(sum(solve(H + nu * diag(p), rhs)^2)) - M
  nu <- tryCatch(stats::uniroot(f, c(0, 1e6))$root, error = function(e) NA)
  if (is.na(nu)) return(y / sqrt(sum(y^2)) * M)
  as.numeric(solve(H + nu * diag(p), rhs))
}

#' Solve the GMLM quadratic program `min 1/2 lambda' H lambda + g' lambda`.
#'
#' @param H,g QP data (`H` PSD).
#' @param constraint Weight set.
#' @param M Radius/budget for `"ridge"`.
#' @param Dmono Optional monotonicity inequality matrix (`Dmono lambda >= 0`).
#' @return The weight vector `lambda`.
#' @keywords internal
solve_qp <- function(H, g, constraint, M = 1, Dmono = NULL) {
  p <- ncol(H)
  H <- (H + t(H)) / 2

  if (constraint == "unconstrained" && is.null(Dmono)) {
    return(as.numeric(solve(H, -g)))
  }
  if (constraint == "ridge") {
    return(ridge_ball_solve(H, -g, M))             # KKT secular ball solution
  }

  ## quadprog: min 1/2 b' D b - d' b  s.t.  A' b >= b0  (first meq are equalities)
  Dmat <- H; dvec <- -g
  Amat <- NULL; bvec <- NULL; meq <- 0L
  if (constraint == "nonneg") {
    Amat <- diag(p); bvec <- rep(0, p)
  } else if (constraint == "simplex") {
    Amat <- cbind(rep(1, p), diag(p)); bvec <- c(1, rep(0, p)); meq <- 1L
  } else {                                     # unconstrained + monotone
    Amat <- matrix(0, p, 0); bvec <- numeric(0)
  }
  if (!is.null(Dmono)) {
    Amat <- cbind(Amat, t(Dmono)); bvec <- c(bvec, rep(0, nrow(Dmono)))
  }
  sol <- quadprog::solve.QP(Dmat, dvec, Amat, bvec, meq = meq)
  sol$solution
}

#' Fit a sieve quantile-function mixture (GMLM)
#'
#' Approximates a target quantile function by `Q_mu(u) = sum_j lambda_j Q_j(u)`
#' over a quantile basis, estimating the weights by matching the first `L` sample
#' L-moments to the mixture's L-moments (Alvarez & Orestes 2024, eq. 2). The
#' problem reduces to a convex quadratic program.
#'
#' @param q Target: a numeric sample, a quantile function, or a `qfmix` object.
#' @param basis A basis name (see [qfmix_basis()]) or a `qfmix_basis` object.
#' @param p Sieve dimension (number of basis functions). Default `4`.
#' @param L Number of L-moments matched (`>= p`). Default `max(p, p + 2)`.
#' @param constraint Weight set: `"unconstrained"`, `"ridge"`, `"nonneg"`, or
#'   `"simplex"`. (The `"lasso"` set and an `osqp` backend are planned; this
#'   version solves the constrained programs with `quadprog`.)
#' @param M Radius for `"ridge"` (default `1`, the DSC choice).
#' @param weight L-moment weighting matrix: `"identity"` or `"optimal"` (two-step).
#' @param trim Trimming window `c(a, b)` for the L-moment integrals.
#' @param monotone If `TRUE`, add grid constraints forcing `Q_mu` nondecreasing.
#' @param n_grid Integration grid resolution.
#' @param controls For the empirical basis: control observations (see
#'   [qfmix_basis()]).
#' @param control A [qfmix_control()] list.
#' @return An object of class `"qfmix"`.
#'
#' @references Alvarez, L. A. F. & Orestes, V. M. (2024). Quantile Mixture
#'   Models: Estimation and Inference.
#'
#' @examples
#' set.seed(1)
#' x <- qexp(runif(500))                       # an exponential sample
#' fit <- qfmix(x, basis = "legendre", p = 4)
#' predict(fit, c(0.25, 0.5, 0.75))
#'
#' @export
qfmix <- function(q, basis = "legendre", p = 4L, L = NULL,
                  constraint = c("unconstrained", "ridge", "nonneg", "simplex"),
                  M = 1, weight = c("identity", "optimal"), trim = c(0, 1),
                  monotone = FALSE, n_grid = 1000L, controls = NULL,
                  control = qfmix_control()) {
  cl <- match.call()
  constraint <- match.arg(constraint)
  weight <- match.arg(weight)
  B <- if (inherits(basis, "qfmix_basis")) basis
       else qfmix_basis(basis, p = p, controls = controls)
  p <- B$p
  if (is.null(L)) L <- max(p, p + 2L)
  if (L < p) stop("`L` must be >= `p`.", call. = FALSE)

  if (length(trim) != 2L || trim[1] >= trim[2] || trim[1] < 0 || trim[2] > 1)
    stop("`trim` must be c(a, b) with 0 <= a < b <= 1.", call. = FALSE)
  tg <- as_quantile_target(q)
  gq <- quad_grid(n_grid, trim)
  ug <- gq$u; wq <- gq$w
  P <- shifted_legendre(ug, L)
  J <- B$eval(ug)
  qh <- tg$Qhat(ug)

  A <- crossprod(P, wq * J)                       # L x p
  cvec <- as.numeric(crossprod(P, wq * qh))       # L
  if (identical(B$type, "polynomial") && p >= 6L &&
      kappa(crossprod(A)) > 1e8)
    warning("the monomial (polynomial) basis is ill-conditioned at p = ", p,
            " (Remark 2); prefer basis = \"legendre\" for a stable fit.",
            call. = FALSE)
  Wmat <- diag(L)
  fit_lambda <- function(W) {
    H <- crossprod(A, W %*% A)
    H <- H + control$ridge_jitter * diag(p)
    g <- -as.numeric(crossprod(A, W %*% cvec))
    Dmono <- if (monotone) {
       um <- seq(trim[1], trim[2], length.out = control$mono_grid)
      diff(B$eval(um))                            # (mono_grid-1) x p first differences
    } else NULL
    list(lambda = solve_qp(H, g, constraint, M, Dmono), H = H, g = g)
  }
  res <- fit_lambda(Wmat)

  if (weight == "optimal") {
    ## two-step: V-hat from the first-step fit, W = ginv(V-hat) (Remark 5)
    Vhat <- lmoment_cov(B, res$lambda, P, ug, wq, tg$n)
    Wmat <- ginv_sym(Vhat)
    res <- fit_lambda(Wmat)
  }
  lambda <- res$lambda

  Qhat_fit <- function(u) as.numeric(B$eval(u) %*% lambda)
  structure(list(
    call = cl, weights = lambda, basis = B, constraint = constraint, M = M,
    weight = weight, A = A, c = cvec, H = res$H, g = res$g, W = Wmat,
    P = P, ug = ug, wq = wq, qh = qh, J = J,
    Lmoments_sample = cvec, Lmoments_fitted = as.numeric(A %*% lambda),
    p = p, L = L, trim = trim, monotone = monotone, n = tg$n,
    Qhat = Qhat_fit,
    objective = as.numeric(0.5 * t(lambda) %*% res$H %*% lambda + res$g %*% lambda)
  ), class = "qfmix")
}

#' Symmetric generalized inverse (SVD).
#' @keywords internal
ginv_sym <- function(A, tol = 1e-10) {
  s <- svd((A + t(A)) / 2); d <- s$d
  dinv <- ifelse(d > tol * max(d), 1 / d, 0)
  s$v %*% (dinv * t(s$u))
}
