test_that("shifted Legendre polynomials are orthonormal on [0,1]", {
  u <- seq(0, 1, length.out = 2000); w <- rep(1 / 1999, 2000); w[c(1, 2000)] <- w[1] / 2
  P <- shifted_legendre(u, 5)
  G <- crossprod(P, w * P)
  expect_equal(G, diag(5), tolerance = 1e-3)
})

test_that("first sample L-moment equals the mean", {
  set.seed(1)
  x <- rexp(2000)
  fit <- qfmix(x, basis = "legendre", p = 4)
  expect_equal(fit$Lmoments_sample[1], mean(x), tolerance = 0.05)
})

test_that("mixture recovery: fitted quantile matches the known truth", {
  set.seed(2)
  lam <- c(1, 0.5, 0.25)
  x <- sim_qmix(n = 8000, basis = "pareto", p = 3, lambda = lam)
  fit <- qfmix(x, basis = "pareto", p = 3, L = 5, constraint = "nonneg")
  ## the basis columns are correlated, so individual weights are weakly
  ## identified; the meaningful target is the fitted quantile function.
  u <- ppoints(200)
  Qtrue <- as.numeric(qfmix_basis("pareto", 3)$eval(u) %*% lam)
  expect_lt(mean(abs(predict(fit, u) - Qtrue)), 0.15)
})

test_that("constraints are respected", {
  set.seed(3)
  x <- sim_qmix(n = 1000, basis = "pareto", p = 3)
  s <- qfmix(x, basis = "pareto", p = 3, constraint = "simplex")
  expect_equal(sum(s$weights), 1, tolerance = 1e-6)
  expect_true(all(s$weights >= -1e-8))
  nn <- qfmix(x, basis = "pareto", p = 3, constraint = "nonneg")
  expect_true(all(nn$weights >= -1e-8))
  r <- qfmix(x, basis = "legendre", p = 4, constraint = "ridge", M = 1)
  expect_lte(sqrt(sum(r$weights^2)), 1 + 1e-6)
})

test_that("fitted mixture quantile is (nearly) monotone with the constraint", {
  set.seed(4)
  x <- sim_qmix(n = 1500, basis = "legendre", p = 5)
  fit <- qfmix(x, basis = "legendre", p = 5, monotone = TRUE)
  q <- predict(fit, seq(0.02, 0.98, length.out = 100))
  expect_true(all(diff(q) >= -1e-6))
})

test_that("numerical bootstrap returns valid bands", {
  set.seed(5)
  x <- sim_qmix(n = 2000, basis = "pareto", p = 3)
  fit <- qfmix(x, basis = "pareto", p = 3, constraint = "unconstrained")
  bt <- qfmix_boot(fit, S = 200, target = "quantile", u = ppoints(40))
  expect_equal(length(bt$lower), 40L)
  expect_true(all(bt$lower <= bt$estimate + 1e-8))
  expect_true(all(bt$upper >= bt$estimate - 1e-8))
  bw <- qfmix_boot(fit, S = 200, target = "weights")
  expect_true(all(bw$lower <= bw$estimate & bw$estimate <= bw$upper))
})

test_that("uniform (sup-t) bands are wider than pointwise", {
  set.seed(8)
  x <- sim_qmix(n = 2000, basis = "pareto", p = 3)
  fit <- qfmix(x, basis = "pareto", p = 3, constraint = "unconstrained")
  bp <- qfmix_boot(fit, S = 300, target = "quantile", band = "pointwise", u = ppoints(40))
  bu <- qfmix_boot(fit, S = 300, target = "quantile", band = "uniform", u = ppoints(40))
  expect_identical(bu$band, "uniform")
  ## simultaneous coverage needs a larger critical value => wider on average
  expect_gt(mean(bu$upper - bu$lower), mean(bp$upper - bp$lower))
})

test_that("bias-aware DSC bands are wider than variance-only", {
  set.seed(9)
  mk <- function(id, t, mu) data.frame(u = id, yr = t, y = rnorm(150, mu, 1.5))
  rows <- list()
  for (j in 1:4) for (t in 2017:2019)
    rows[[length(rows) + 1]] <- mk(paste0("c", j), t, c(0, 2, 4, 6)[j])
  for (t in 2017:2019) rows[[length(rows) + 1]] <- mk("tr", t, 1)
  d <- do.call(rbind, rows)
  f0 <- dsc(d, "u", "yr", "y", treated = "tr", t0 = 2018, S = 80, n_grid = 200,
            bias_aware = FALSE)
  f1 <- dsc(d, "u", "yr", "y", treated = "tr", t0 = 2018, S = 80, n_grid = 200,
            bias_aware = TRUE)
  w0 <- f0$periods[["2019"]]$band; w1 <- f1$periods[["2019"]]$band
  expect_true(mean(w1$cf_upper - w1$cf_lower) >= mean(w0$cf_upper - w0$cf_lower))
  expect_true(isTRUE(f1$bias_aware))
})

test_that("density inversion returns a positive density", {
  set.seed(6)
  x <- sim_qmix(n = 2000, basis = "legendre", p = 4)
  fit <- qfmix(x, basis = "legendre", p = 4, monotone = TRUE)
  d <- density(fit)
  expect_true(any(is.finite(d$density)))
  expect_true(all(d$density[is.finite(d$density)] >= -1e-8))
})

test_that("Gauss-Legendre quadrature is exact on polynomials", {
  g <- qfmix:::quad_grid(48)
  expect_equal(sum(g$w * g$u^5), 1 / 6, tolerance = 1e-10)   # int_0^1 u^5 du
  expect_true(all(g$u > 0 & g$u < 1))                        # open rule, no endpoints
})

test_that("input validation fires", {
  expect_error(qfmix(numeric(0)), "empty")
  expect_error(qfmix(rep(NA_real_, 5)), "finite")
  d <- data.frame(id = rep(c("a", "b"), each = 6), yr = rep(1:6, 2), y = rnorm(12))
  expect_error(dsc(d, "id", "yr", "y", treated = "zzz", t0 = 3), "not found")
  expect_error(dsc(d, "id", "yr", "y", treated = "a", t0 = 9), "post-treatment")
})

test_that("dsc() builds a counterfactual with bands", {
  set.seed(7)
  ## synthetic panel: treated tracks control 1; weights should concentrate there
  ctrl_means <- c(0, 2, 4, 6)
  mk <- function(id, t, mu) data.frame(id = id, year = t,
                                       y = rnorm(150, mu + 0.1 * t, 1))
  rows <- list()
  for (j in seq_along(ctrl_means)) for (t in 2016:2019)
    rows[[length(rows) + 1]] <- mk(paste0("c", j), t, ctrl_means[j])
  for (t in 2016:2019)
    rows[[length(rows) + 1]] <- mk("treated", t, ctrl_means[1])   # = control 1
  d <- do.call(rbind, rows)
  fit <- dsc(d, "id", "year", "y", treated = "treated", t0 = 2018,
             constraint = "ridge", M = 1, S = 100, n_grid = 300)
  expect_s3_class(fit, "qfmix_dsc")
  expect_true(fit$pretreat_rmse < 1)               # good pre-treatment fit
  expect_true("2019" %in% names(fit$periods))
  expect_false(is.null(fit$periods[["2019"]]$band))
  expect_output(print(fit))
})
