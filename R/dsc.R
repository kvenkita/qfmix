## Distributional synthetic controls (Alvarez & Orestes 2024 sec. 6.2). --------

#' Distributional synthetic control with numerical-bootstrap bands
#'
#' Builds a counterfactual quantile function for a treated unit as a weighted
#' mixture of control units' quantile functions, with weights fit on the
#' pre-treatment period by sieve GMLM (ridge / simplex). Post-treatment
#' counterfactuals and distributional treatment effects come with **pointwise
#' variance-component** confidence bands from the numerical bootstrap; the effect
#' bands also include the treated unit's own quantile sampling error.
#'
#' @section Inference scope (read this):
#' The bands carry (i) the weight-estimation variance (numerical bootstrap), (ii)
#' the treated-unit quantile sampling error, and -- with `bias_aware = TRUE` --
#' (iii) a conservative sieve-approximation bias bound estimated from the
#' pre-treatment fit, which restores tail coverage where a finite control mixture
#' cannot represent the treated distribution. Use `band = "uniform"` for
#' simultaneous (sup-t) coverage over the quantile grid. Still **not** modelled:
#' the control-sampling (stochastic-basis) variance and the exact Euclidean-ball
#' anti-concentration constant for the ridge constraint (the uniform band is the
#' practical substitute). The `sqrt(n)` scaling uses the treated unit's pre-period
#' sample size, valid under a donor-pool dilution condition (Ferman 2021) that is
#' assumed, not checked.
#'
#' @param data Long data frame.
#' @param id_col,time_col,y_col Column names for unit id, time, and outcome.
#' @param treated The treated unit id.
#' @param t0 Last pre-treatment period (the fitting period).
#' @param controls Control unit ids (default: all non-treated units).
#' @param constraint Weight set: `"ridge"` (default, `M`) or `"simplex"`.
#' @param M Ridge radius. Default `1`.
#' @param L Number of L-moments. Default `length(controls) + 2`.
#' @param weight L-moment weighting (`"identity"` / `"optimal"`).
#' @param boot Compute bootstrap bands. Default `TRUE`.
#' @param S,level Bootstrap draws and confidence level.
#' @param band `"pointwise"` (default) or `"uniform"` (simultaneous sup-t band
#'   over the quantile grid).
#' @param bias_aware If `TRUE` (default), widen the bands by the pre-treatment
#'   sieve-approximation residual -- a conservative bias bound that fixes the
#'   tail under-coverage of variance-only bands where the control mixture cannot
#'   represent the treated distribution.
#' @param n_grid Integration grid for the fit.
#' @return An object of class `"qfmix_dsc"`.
#' @references Gunsilius, F. F. (2023). Distributional synthetic controls.
#'   \emph{Econometrica} 91, 1105--1117.
#' @export
dsc <- function(data, id_col, time_col, y_col, treated, t0, controls = NULL,
                constraint = c("ridge", "simplex"), M = 1, L = NULL,
                weight = "identity", boot = TRUE, S = 500L, level = 0.95,
                band = c("pointwise", "uniform"), bias_aware = TRUE,
                n_grid = 500L) {
  constraint <- match.arg(constraint)
  band <- match.arg(band)
  for (cc in c(id_col, time_col, y_col))
    if (!cc %in% names(data)) stop("column not found in `data`: ", cc, call. = FALSE)
  ids <- unique(data[[id_col]])
  if (!treated %in% ids) stop("treated unit '", treated, "' not found.", call. = FALSE)
  if (is.null(controls)) controls <- setdiff(ids, treated)
  controls <- setdiff(controls, treated)
  if (length(controls) < 1L) stop("no control units available.", call. = FALSE)
  times <- sort(unique(data[[time_col]]))
  if (!any(times > t0))
    stop("no post-treatment periods (no time > t0 = ", t0, ").", call. = FALSE)
  gety <- function(id, t) data[[y_col]][data[[id_col]] == id & data[[time_col]] == t]

  ctrl_pre <- lapply(controls, gety, t = t0)
  y_tr_pre <- gety(treated, t0)
  B0 <- qfmix_basis("empirical", controls = ctrl_pre)
  if (is.null(L)) L <- length(controls) + 2L
  fit <- qfmix(y_tr_pre, basis = B0, constraint = constraint, M = M, L = L,
               weight = weight, n_grid = n_grid)
  lambda <- fit$weights
  n_tr <- length(y_tr_pre)
  bt <- if (boot) qfmix_boot(fit, S = S, level = level, target = "weights") else NULL
  delta <- if (boot) bt$delta else NULL

  ug <- stats::ppoints(100)
  a2 <- (1 - level) / 2
  ## pre-treatment sieve-approximation residual = an honest, conservative bias
  ## bound: where the control mixture cannot represent the treated distribution
  ## (typically the tails), the bands widen by this amount (Armstrong & Kolesar
  ## 2018 style). Estimated once, in-sample, at t0.
  Qcf0 <- as.numeric(B0$eval(ug) %*% lambda)
  Qobs0 <- as.numeric(stats::quantile(y_tr_pre, ug, names = FALSE, type = 7))
  bias_u <- if (bias_aware) abs(Qobs0 - Qcf0) else rep(0, length(ug))

  ## quantiles of a draw matrix (rows = u), pointwise or simultaneous sup-t
  band_q <- function(D, centre) {
    if (band == "uniform") {
      se <- apply(D, 1L, stats::sd)
      crit <- stats::quantile(apply(abs((D - centre) / pmax(se, 1e-12)), 2L, max),
                              level, names = FALSE)
      list(lo = centre - crit * se, hi = centre + crit * se)
    } else {
      list(lo = apply(D, 1L, stats::quantile, probs = a2),
           hi = apply(D, 1L, stats::quantile, probs = 1 - a2))
    }
  }
  band_from <- function(Jt, y_obs) {
    if (!boot) return(NULL)
    cf <- Jt %*% (lambda - t(delta) / sqrt(n_tr))        # counterfactual draws
    Qcf <- as.numeric(Jt %*% lambda)
    ## the observed treated-post quantile is itself estimated; add its sampling
    ## error by resampling the treated post sample
    obs <- vapply(seq_len(ncol(cf)), function(s)
      as.numeric(stats::quantile(sample(y_obs, replace = TRUE), ug,
                                 names = FALSE, type = 7)), numeric(length(ug)))
    Qobs <- as.numeric(stats::quantile(y_obs, ug, names = FALSE, type = 7))
    cfb <- band_q(cf, Qcf); effb <- band_q(obs - cf, Qobs - Qcf)
    list(cf_lower = cfb$lo - bias_u, cf_upper = cfb$hi + bias_u,
         eff_lower = effb$lo - bias_u, eff_upper = effb$hi + bias_u)
  }
  post <- times[times > t0]
  periods <- lapply(post, function(t) {
    Bt <- qfmix_basis("empirical", controls = lapply(controls, gety, t = t))
    Jt <- Bt$eval(ug)
    Qcf <- as.numeric(Jt %*% lambda)
    y_obs <- gety(treated, t)
    Qobs <- as.numeric(stats::quantile(y_obs, ug, names = FALSE, type = 7))
    list(time = t, u = ug, Qobs = Qobs, Qcf = Qcf, effect = Qobs - Qcf,
         band = band_from(Jt, y_obs))
  })
  names(periods) <- as.character(post)

  structure(list(call = match.call(), treated = treated, t0 = t0,
                 controls = controls, weights = lambda, fit = fit, boot = bt,
                 periods = periods, level = level, band = band,
                 bias_aware = bias_aware,
                 pretreat_rmse = sqrt(mean((Qcf0 - Qobs0)^2))),  # Qcf0/Qobs0 from above
            class = "qfmix_dsc")
}

#' @export
print.qfmix_dsc <- function(x, digits = 4, ...) {
  cat("Distributional synthetic control (qfmix_dsc)\n")
  cat(sprintf("  treated = %s   t0 = %s   #controls = %d   constraint = %s\n",
              x$treated, x$t0, length(x$controls), x$fit$constraint))
  cat(sprintf("  pre-treatment quantile RMSE = %.4g\n", x$pretreat_rmse))
  cat(sprintf("  bands: %s%s\n", x$band,
              if (isTRUE(x$bias_aware)) ", bias-aware" else ""))
  cat(sprintf("  post periods: %s\n", paste(names(x$periods), collapse = ", ")))
  invisible(x)
}

#' @export
summary.qfmix_dsc <- function(object, probs = c(0.1, 0.25, 0.5, 0.75, 0.9), ...) {
  tab <- lapply(object$periods, function(pr) {
    idx <- vapply(probs, function(q) which.min(abs(pr$u - q)), integer(1))
    data.frame(percentile = probs * 100, effect = round(pr$effect[idx], 3))
  })
  cat("Distributional treatment effects (observed - counterfactual quantile):\n")
  for (nm in names(tab)) { cat(sprintf("\nperiod %s:\n", nm)); print(tab[[nm]], row.names = FALSE) }
  invisible(tab)
}

#' Plot a distributional synthetic-control result
#' @param x A `"qfmix_dsc"` object.
#' @param period Which post-period to plot (default first).
#' @param which `"counterfactual"` (observed vs. counterfactual quantile) or
#'   `"effect"` (the distributional treatment effect with band).
#' @param ... Passed to [graphics::plot()].
#' @return Invisibly `x`.
#' @export
plot.qfmix_dsc <- function(x, period = NULL, which = c("counterfactual", "effect"),
                           ...) {
  which <- match.arg(which)
  if (length(x$periods) == 0L) stop("no post-treatment periods to plot.", call. = FALSE)
  pr <- if (is.null(period)) x$periods[[1]] else x$periods[[as.character(period)]]
  if (is.null(pr)) stop("period '", period, "' not found; available: ",
                        paste(names(x$periods), collapse = ", "), call. = FALSE)
  if (which == "counterfactual") {
    yl <- range(pr$Qobs, pr$Qcf, if (!is.null(pr$band)) c(pr$band$cf_lower, pr$band$cf_upper))
    graphics::plot(pr$u, pr$Qobs, type = "l", lwd = 2, col = "black", ylim = yl,
                   xlab = "u", ylab = "quantile",
                   main = sprintf("Period %s: observed vs counterfactual", pr$time), ...)
    if (!is.null(pr$band))
      graphics::polygon(c(pr$u, rev(pr$u)), c(pr$band$cf_lower, rev(pr$band$cf_upper)),
                        col = grDevices::adjustcolor("#1b6ca8", 0.2), border = NA)
    graphics::lines(pr$u, pr$Qcf, lwd = 2, col = "#1b6ca8")
    graphics::legend("topleft", c("observed", "counterfactual"),
                     col = c("black", "#1b6ca8"), lwd = 2, bty = "n")
  } else {
    yl <- range(pr$effect, if (!is.null(pr$band)) c(pr$band$eff_lower, pr$band$eff_upper))
    graphics::plot(pr$u, pr$effect, type = "l", lwd = 2, col = "#e07b39", ylim = yl,
                   xlab = "u", ylab = "effect",
                   main = sprintf("Period %s: distributional effect", pr$time), ...)
    if (!is.null(pr$band))
      graphics::polygon(c(pr$u, rev(pr$u)), c(pr$band$eff_lower, rev(pr$band$eff_upper)),
                        col = grDevices::adjustcolor("#e07b39", 0.2), border = NA)
    graphics::abline(h = 0, lty = 3)
  }
  invisible(x)
}
