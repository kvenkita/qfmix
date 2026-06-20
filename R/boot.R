## Numerical-bootstrap inference (Alvarez & Orestes 2024, Algorithm 1). --------
##
## Not a resampling bootstrap: a simulation from the analytic strong-approximation
## limit of the quantile process. sqrt(n)(Q_hat - Q) -> Gaussian process B_0 with
## Brownian-bridge-type kernel Sigma0(u,v) = Q'(u) Q'(v) (u^v - uv); the law of
## sqrt(n)(lambda_hat - lambda_0) is the argmin of the same program with Q_hat
## replaced by the Gaussian draw.

#' L-moment covariance V_n = Var(integral P_L B_0), kernel Sigma0.
#'
#' Uses the Brownian-bridge prefix-sum identity for `K %*% a`
#' (`K(u,v) = min(u,v) - uv`), so the cost is `O(n_grid * L)` rather than the dense
#' `O(n_grid^2)` kernel. Relies on `ug` being ascending (quad_grid guarantees it).
#' @keywords internal
lmoment_cov <- function(B, lambda, P, ug, wq, n) {
  qd <- as.numeric(B$deriv(ug) %*% lambda)        # Q'(u) from the fitted mixture
  G <- (wq * P) * qd                              # n_grid x L : w_i P_l(u_i) Q'(u_i)
  m <- length(ug)
  KG <- apply(G, 2L, function(a) {
    S1 <- cumsum(a * ug); S2 <- cumsum(a)
    S1 + ug * (S2[m] - S2) - ug * S1[m]           # (K a)(i) via prefix sums
  })
  V <- crossprod(G, KG)                           # L x L
  (V + t(V)) / 2
}

#' Numerical-bootstrap inference for a qfmix fit
#'
#' Runs Algorithm 1 of Alvarez & Orestes (2024): draws `Z_s ~ N(0, V_hat)` from
#' the L-moment covariance and re-solves the (local) program to obtain the
#' sampling law of the weights, then forms confidence bands for the weights or
#' for the mixture quantile function.
#'
#' @param fit A `"qfmix"` object (fit on a numeric sample, so `n` is known).
#' @param S Number of simulation draws. Default `500`.
#' @param kappa Local-set scaling for constrained sets; `"sqrt_n"` (default) or a
#'   number. Ignored when `constraint = "unconstrained"`.
#' @param level Confidence level. Default `0.95`.
#' @param target `"quantile"` (bands for `Q_mu(u)`) or `"weights"`.
#' @param band `"pointwise"` (default) or `"uniform"`. The uniform band is a
#'   simultaneous (sup-t) band: a single critical value from the bootstrap
#'   distribution of the max studentized deviation, valid jointly over the grid by
#'   the anti-concentration argument of Chernozhukov, Chetverikov & Kato (the
#'   hyperrectangle validity the paper cites via Nazarov).
#' @param u Probability grid for `target = "quantile"`.
#' @return A list with the point estimate, `lower`/`upper` bands, and the
#'   simulated `delta`.
#' @export
qfmix_boot <- function(fit, S = 500L, kappa = "sqrt_n", level = 0.95,
                       target = c("quantile", "weights"),
                       band = c("pointwise", "uniform"), u = ppoints(100)) {
  target <- match.arg(target)
  band <- match.arg(band)
  if (is.na(fit$n)) stop("Bootstrap needs the sample size; fit `qfmix()` on a ",
                         "numeric sample.", call. = FALSE)
  n <- fit$n; p <- fit$p
  Vhat <- lmoment_cov(fit$basis, fit$weights, fit$P, fit$ug, fit$wq, n)
  Lc <- tryCatch(chol(Vhat + 1e-10 * diag(fit$L)),
                 error = function(e) chol(ginv_sym(ginv_sym(Vhat)) + 1e-6 * diag(fit$L)))
  kap <- if (identical(kappa, "sqrt_n")) sqrt(n) else kappa
  AW <- crossprod(fit$A, fit$W)                   # p x L

  delta <- matrix(0, S, p)
  for (s in seq_len(S)) {
    Z <- as.numeric(crossprod(Lc, stats::rnorm(fit$L)))
    if (fit$constraint == "unconstrained") {
      delta[s, ] <- as.numeric(solve(fit$H, AW %*% Z))
    } else {
      delta[s, ] <- local_qp(fit, AW %*% Z, kap)
    }
  }

  if (target == "weights") {
    if (band == "uniform") {
      se <- apply(delta, 2L, stats::sd)
      tmax <- apply(abs(sweep(delta, 2L, pmax(se, 1e-12), "/")), 1L, max)
      crit <- stats::quantile(tmax, level, names = FALSE)
      hw <- crit * se / sqrt(n)
      return(list(target = "weights", band = band, estimate = fit$weights,
                  lower = fit$weights - hw, upper = fit$weights + hw, delta = delta))
    }
    qs <- t(apply(delta, 2, stats::quantile, probs = c((1 - level) / 2,
                                                       1 - (1 - level) / 2)))
    return(list(target = "weights", band = band, estimate = fit$weights,
                lower = fit$weights - qs[, 2] / sqrt(n),
                upper = fit$weights - qs[, 1] / sqrt(n), delta = delta))
  }
  ## target == "quantile": Q_s(u) = J(u) (lambda_hat - delta_s/sqrt(n))
  Ju <- fit$basis$eval(u)                          # length(u) x p
  Qest <- as.numeric(Ju %*% fit$weights)
  Qdraws <- Ju %*% (fit$weights - t(delta) / sqrt(n))   # length(u) x S
  if (band == "uniform") {
    se <- apply(Qdraws, 1L, stats::sd)
    tmax <- apply(abs((Qdraws - Qest) / pmax(se, 1e-12)), 2L, max)  # per draw
    crit <- stats::quantile(tmax, level, names = FALSE)
    lo <- Qest - crit * se; hi <- Qest + crit * se
  } else {
    lo <- apply(Qdraws, 1, stats::quantile, probs = (1 - level) / 2)
    hi <- apply(Qdraws, 1, stats::quantile, probs = 1 - (1 - level) / 2)
  }
  list(target = "quantile", band = band, u = u, estimate = Qest,
       lower = lo, upper = hi, delta = delta)
}

#' Local QP for the constrained numerical bootstrap: argmin over kappa*(Lambda - lambda_hat).
#' @keywords internal
local_qp <- function(fit, b, kap) {
  p <- fit$p; H <- fit$H; lam <- fit$weights
  if (fit$constraint == "ridge") {
    ## min 1/2 x'Hx - b'x  s.t.  ||lambda_hat + x/kap|| <= M.
    ## Substitute y = x + kap*lambda_hat (so ||y|| <= kap*M) and solve the KKT
    ## secular ball problem in the H-metric (matches the estimator's ridge path).
    g2 <- as.numeric(H %*% (kap * lam) + b)
    y <- ridge_ball_solve(H, g2, kap * fit$M)
    return(y - kap * lam)
  }
  ## nonneg / simplex: lambda_hat + x/kap in Lambda
  if (fit$constraint == "nonneg") {
    Amat <- diag(p); bvec <- -kap * lam; meq <- 0L
  } else {                                         # simplex
    Amat <- cbind(rep(1, p), diag(p)); bvec <- c(0, -kap * lam); meq <- 1L
  }
  sol <- tryCatch(quadprog::solve.QP(H, b, Amat, bvec, meq = meq),
                  error = function(e) list(solution = as.numeric(solve(H, b))))
  sol$solution
}
