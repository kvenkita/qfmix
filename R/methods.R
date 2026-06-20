## S3 methods for qfmix. ------------------------------------------------------

#' @export
print.qfmix <- function(x, digits = 4, ...) {
  cat("Sieve quantile-function mixture (qfmix)\n")
  cat(sprintf("  basis = %s   p = %d   L = %d   constraint = %s\n",
              x$basis$type, x$p, x$L, x$constraint))
  cat(sprintf("  trim = [%g, %g]   GMLM objective = %.4g\n",
              x$trim[1], x$trim[2], x$objective))
  cat("\nWeights (lambda):\n")
  w <- x$weights; names(w) <- paste0("b", seq_along(w))
  print(round(w, digits))
  invisible(x)
}

#' Summarize a qfmix fit
#' @param object A `"qfmix"` object.
#' @param ... Unused.
#' @return An object of class `"summary.qfmix"`.
#' @export
summary.qfmix <- function(object, ...) {
  lm_tab <- cbind(sample = object$Lmoments_sample,
                  fitted = object$Lmoments_fitted,
                  residual = object$Lmoments_sample - object$Lmoments_fitted)
  rownames(lm_tab) <- paste0("L", seq_len(object$L))
  structure(list(basis = object$basis$type, p = object$p, L = object$L,
                 constraint = object$constraint, objective = object$objective,
                 weights = object$weights, lmoments = lm_tab,
                 edf = sum(abs(object$weights) > 1e-8)),
            class = "summary.qfmix")
}

#' @export
print.summary.qfmix <- function(x, digits = 4, ...) {
  cat("Sieve quantile-function mixture (qfmix) -- summary\n")
  cat(sprintf("  basis = %s   p = %d   L = %d   constraint = %s   edf = %d\n",
              x$basis, x$p, x$L, x$constraint, x$edf))
  cat(sprintf("  GMLM objective = %.4g\n\n", x$objective))
  cat("L-moment match (first few):\n")
  print(round(utils::head(x$lmoments, 6), digits))
  cat("\nWeights:\n"); print(round(x$weights, digits))
  invisible(x)
}

#' @export
coef.qfmix <- function(object, ...) object$weights

#' Mixture quantile function at probabilities
#' @param object A `"qfmix"` object.
#' @param u Probabilities in `[0, 1]`.
#' @param ... Unused.
#' @return The fitted mixture quantiles `Q_mu(u)`.
#' @export
predict.qfmix <- function(object, u = stats::ppoints(100), ...) object$Qhat(u)

#' @export
quantile.qfmix <- function(x, probs = stats::ppoints(100), ...) x$Qhat(probs)

#' @export
fitted.qfmix <- function(object, ...) object$Qhat(object$ug)

#' Mixture density by quantile inversion
#'
#' Inverts the (monotone) mixture quantile function and returns the implied
#' density `q(x) = 1 / Q_mu'(Q_mu^{-1}(x))` (Empirical-Bayes f-modelling,
#' Alvarez & Orestes 2024 sec. 6.1).
#' @param x A `"qfmix"` object.
#' @param at Numeric points at which to evaluate the density.
#' @param ... Unused.
#' @return A list with `x` and `density`.
#' @export
density.qfmix <- function(x, at = NULL, ...) {
  rng <- range(x$Qhat(stats::ppoints(200)))
  if (is.null(at)) at <- seq(rng[1], rng[2], length.out = 200)
  inv <- function(xx) tryCatch(
    stats::uniroot(function(u) x$Qhat(u) - xx, c(1e-6, 1 - 1e-6))$root,
    error = function(e) NA_real_)
  u <- vapply(at, inv, numeric(1))
  qd <- as.numeric(x$basis$deriv(u) %*% x$weights)
  list(x = at, density = ifelse(is.finite(u) & qd > 0, 1 / qd, NA_real_))
}

#' Plot a qfmix fit
#'
#' @param x A `"qfmix"` object.
#' @param band Optional [qfmix_boot()] result (`target = "quantile"`) for a
#'   confidence ribbon.
#' @param u Probability grid.
#' @param ... Passed to [graphics::plot()].
#' @return Invisibly `x`.
#' @export
plot.qfmix <- function(x, band = NULL, u = stats::ppoints(200), ...) {
  Q <- x$Qhat(u)
  yl <- range(Q, if (!is.null(band)) c(band$lower, band$upper))
  graphics::plot(u, Q, type = "l", lwd = 2, col = "#1b6ca8", ylim = yl,
                 xlab = "u", ylab = expression(Q[mu](u)),
                 main = "Mixture quantile function", ...)
  if (!is.null(band)) {
    graphics::polygon(c(band$u, rev(band$u)), c(band$lower, rev(band$upper)),
                      col = grDevices::adjustcolor("#1b6ca8", 0.2), border = NA)
    graphics::lines(u, Q, lwd = 2, col = "#1b6ca8")
  }
  invisible(x)
}
