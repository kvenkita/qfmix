# A Primer on Quantile-Function Mixtures and Distributional Synthetic Controls

This primer is for applied researchers who care about effects on a
**whole distribution**, not just its average: a policy that lifts the
bottom of the wage distribution while leaving the top untouched, a shock
that fattens the lower tail, a programme that compresses inequality. It
assumes no background in L-moments or synthetic controls. By the end you
will be able to approximate a distribution, attach confidence bands, and
run a **distributional synthetic control** with honest inference – then
read and report all of it.

``` r
library(qfmix)
library(ggplot2)

theme_set(theme_minimal(base_size = 12))
blue <- "#1b6ca8"; orange <- "#e07b39"
```

## 1. The question

Mean-based methods answer “did the average move?” Many policy questions
are distributional: a minimum wage should raise *low* wages and barely
touch high ones; a transfer programme should compress the *spread*. To
see those effects you need the counterfactual **quantile function** –
what the whole distribution *would have been* without the intervention –
and a way to say which differences are real. That is what `qfmix`
provides.

## 2. Two ideas in one page

**Mixing quantile functions.** A quantile function maps a probability to
the value below which a fraction of the outcome falls (the median is ).
`qfmix` approximates a target quantile function as a weighted
combination of *basis* quantile functions, where the are known
(polynomials, Pareto/extreme-value shapes, or – for synthetic controls –
the empirical quantile functions of control units) (Alvarez and Orestes
2024).

**Matching L-moments.** The weights are chosen so the mixture’s
**L-moments** match the sample’s. L-moments are averages of order
statistics – the first is the mean, the second a measure of spread, the
third of skewness (Hosking 1990) – and they are simply projections of
the quantile function onto an orthonormal polynomial basis. Matching
them turns out to be a **convex quadratic program**, so estimation is
fast and has a unique solution. The weights can be left free, kept
non-negative, put on a budget (`ridge`), or forced onto the probability
simplex.

Inference uses a **numerical bootstrap** – not resampling, but a
simulation from the known large-sample law of the quantile process
(Csörgő and Révész 1978; Hong and Li 2020).

## 3. Warm-up: approximating one distribution

Wages are right-skewed. We draw a log-normal sample and approximate its
quantile function with a shifted-Legendre basis.

``` r
wages <- rlnorm(800, meanlog = 3, sdlog = 0.5)         # a skewed wage sample
fit1 <- qfmix(wages, basis = "legendre", p = 5)
fit1
#> Sieve quantile-function mixture (qfmix)
#>   basis = legendre   p = 5   L = 7   constraint = unconstrained
#>   trim = [0, 1]   GMLM objective = -335.9
#> 
#> Weights (lambda):
#>      b1      b2      b3      b4      b5 
#> 22.8267 11.0892  3.7174  3.2157  1.9138
```

[`predict()`](https://rdrr.io/r/stats/predict.html) returns the fitted
quantiles; we overlay them on the empirical ones.

``` r
u <- ppoints(100)
df <- data.frame(u = u,
                 empirical = quantile(wages, u, names = FALSE),
                 fitted = predict(fit1, u))
ggplot(df, aes(u)) +
  geom_line(aes(y = empirical, colour = "empirical"), linewidth = 1.3) +
  geom_line(aes(y = fitted, colour = "fitted"), linewidth = 1, linetype = 2) +
  scale_colour_manual(values = c(empirical = "grey45", fitted = blue), name = NULL) +
  labs(x = "u (probability)", y = "wage",
       title = "A five-term mixture captures a skewed distribution") +
  theme(legend.position = "top")
```

![Fitted versus empirical quantile function of a skewed
sample.](qfmix-primer_files/figure-html/warmupplot-1.png)

[`summary()`](https://rdrr.io/r/base/summary.html) reports how well each
L-moment is matched – the model’s basic goodness-of-fit.

``` r
summary(fit1)
#> Sieve quantile-function mixture (qfmix) -- summary
#>   basis = legendre   p = 5   L = 7   constraint = unconstrained   edf = 5
#>   GMLM objective = -335.9
#> 
#> L-moment match (first few):
#>     sample  fitted residual
#> L1 22.8267 22.8267   0.0000
#> L2 11.0892 11.0892   0.0000
#> L3  3.7174  3.7174   0.0000
#> L4  3.2157  3.2157   0.0000
#> L5  1.9138  1.9138   0.0000
#> L6  1.7398  0.0000   1.7398
#> 
#> Weights:
#> [1] 22.8267 11.0892  3.7174  3.2157  1.9138
```

## 4. Choosing a basis and a constraint

Two practical choices.

**Basis** – the shape vocabulary:

| Basis | Use it when |
|----|----|
| `legendre` | general-purpose, well-conditioned (the default) |
| `polynomial` | simple, but ill-conditioned at high `p` – prefer `legendre` |
| `pareto`, `gev` | heavy tails / tail extrapolation |
| `empirical` | the building blocks are other units’ distributions (synthetic control) |

**Constraint** – what the weights may do:

| Constraint      | Meaning                                                  |
|-----------------|----------------------------------------------------------|
| `unconstrained` | weights free (signed)                                    |
| `nonneg`        | weights                                                  |
| `ridge`         | bounded budget (the synthetic-control default)           |
| `simplex`       | weights summing to 1 (classic synthetic-control weights) |

The individual weights of a correlated basis are weakly identified, but
the *fitted quantile function* is stable – so judge a fit by the curve
and the L-moment match, not by single coefficients.

## 5. Uncertainty: the numerical bootstrap

[`qfmix_boot()`](https://kvenkita.github.io/qfmix/reference/qfmix_boot.md)
simulates the sampling law of the fit and returns a band for the
quantile function. Ask for a **uniform** (simultaneous) band when you
want a statement that holds across the whole curve at once
(Chernozhukov, Chetverikov, and Kato 2014).

``` r
bt <- qfmix_boot(fit1, S = 400, target = "quantile", band = "uniform", u = u)
ggplot(data.frame(u = u, est = bt$estimate, lo = bt$lower, hi = bt$upper),
       aes(u, est)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = blue, alpha = 0.2) +
  geom_line(colour = blue, linewidth = 1.1) +
  labs(x = "u", y = "wage",
       title = "Fitted wage quantiles with a 95% simultaneous band")
```

![Fitted quantile with a uniform numerical-bootstrap
band.](qfmix-primer_files/figure-html/boot-1.png)

## 6. The main event: a distributional synthetic control

Now the policy question. One region (the **treated** unit) adopts a wage
floor; we want its effect across the wage distribution. We build a
counterfactual from **control** regions that did not, using their wage
distributions as the basis.

We first simulate a panel: six control regions and one treated region
observed over five years. Before the policy the treated region looks
like a blend of controls; from 2019 a floor lifts its lower tail.

``` r
mk <- function(id, year, mu, sd = 0.45) data.frame(
  region = id, year = year, logwage = rnorm(250, mu, sd))
controls <- do.call(rbind, Map(function(j, mu)
  do.call(rbind, lapply(2016:2020, mk, id = j, mu = mu)),
  paste0("region", 1:6), c(2.6, 2.8, 3.0, 3.1, 3.3, 3.5)))
treated <- do.call(rbind, lapply(2016:2020, function(t) {
  d <- mk("treated", t, mu = 3.0)
  if (t >= 2019) d$logwage <- pmax(d$logwage, quantile(d$logwage, 0.25))  # wage floor
  d
}))
panel <- rbind(controls, treated)
```

One call fits the weights on the pre-policy year (`t0 = 2018`) and
builds post-policy counterfactuals with confidence bands.

``` r
fit_dsc <- dsc(panel, "region", "year", "logwage",
               treated = "treated", t0 = 2018,
               constraint = "ridge", M = 1, S = 300,
               band = "uniform", bias_aware = TRUE)
fit_dsc
#> Distributional synthetic control (qfmix_dsc)
#>   treated = treated   t0 = 2018   #controls = 6   constraint = ridge
#>   pre-treatment quantile RMSE = 0.02262
#>   bands: uniform, bias-aware
#>   post periods: 2019, 2020
```

The **pre-treatment quantile RMSE** is the key credibility check: it
says how well the control mixture reproduced the treated distribution
*before* any policy. A small value means the controls span the treated
unit.

## 7. Reading and visualising the effect

[`summary()`](https://rdrr.io/r/base/summary.html) reports the
distributional treatment effect (observed minus counterfactual quantile)
by percentile and period.

``` r
summary(fit_dsc)
#> Distributional treatment effects (observed - counterfactual quantile):
#> 
#> period 2019:
#>  percentile effect
#>          10  0.350
#>          25  0.087
#>          50  0.120
#>          75  0.167
#>          90  0.111
#> 
#> period 2020:
#>  percentile effect
#>          10  0.356
#>          25  0.093
#>          50  0.156
#>          75  0.093
#>          90  0.000
```

The effect should be **positive at low percentiles and near zero at the
top** – exactly a wage floor. The plot makes it vivid: observed versus
counterfactual quantile, then the effect with its band.

``` r
pr <- fit_dsc$periods[["2019"]]
ggplot(data.frame(u = pr$u, observed = pr$Qobs, counterfactual = pr$Qcf), aes(u)) +
  geom_line(aes(y = observed, colour = "observed"), linewidth = 1.2) +
  geom_line(aes(y = counterfactual, colour = "counterfactual"), linewidth = 1.2) +
  scale_colour_manual(values = c(observed = "black", counterfactual = blue), name = NULL) +
  labs(x = "u", y = "log wage", title = "Observed vs counterfactual wages (2019)") +
  theme(legend.position = "top")
```

![Observed vs counterfactual wage quantiles in
2019.](qfmix-primer_files/figure-html/dsccf-1.png)

``` r
ggplot(data.frame(u = pr$u, eff = pr$effect,
                  lo = pr$band$eff_lower, hi = pr$band$eff_upper), aes(u, eff)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = orange, alpha = 0.2) +
  geom_line(colour = orange, linewidth = 1.2) +
  geom_hline(yintercept = 0, linetype = 3) +
  labs(x = "u (probability)", y = "observed - counterfactual log wage",
       title = "The wage floor lifts the bottom, not the top",
       subtitle = "Distributional treatment effect, 2019, with 95% band")
```

![Distributional treatment effect across the wage distribution with
band.](qfmix-primer_files/figure-html/dsceffect-1.png)

Where the band sits above zero, the policy raised wages; where it
straddles zero, there is no detectable effect. A wage floor shows a
clear positive effect at the bottom that fades to nothing at the top.

## 8. Getting coverage right

Two options make the bands trustworthy, and both are on by default in
the call above.

- **`bias_aware = TRUE`** widens the bands by the pre-treatment
  approximation error. Where the control mixture cannot quite reproduce
  the treated distribution (typically the tails), variance-only bands
  are too narrow; this is a conservative bias bound in the spirit of
  Armstrong and Kolesár (2018).
- **`band = "uniform"`** gives a simultaneous band valid across the
  whole quantile curve at once, rather than at each point separately
  (Chernozhukov, Chetverikov, and Kato 2014).

In simulations the two together lift counterfactual coverage from
roughly 0.69 (variance-only, pointwise) to about the nominal 0.95. Two
refinements remain open and are documented in
[`?dsc`](https://kvenkita.github.io/qfmix/reference/dsc.md): the
control-sampling variance and the exact ridge-ball anti-concentration
constant. The `sqrt(n)` scaling assumes a donor-pool dilution condition
(Ferman 2021).

## 9. Diagnostics: can you trust it?

- **Pre-treatment fit.** `fit_dsc$pretreat_rmse` should be small; a
  large value means the controls do not span the treated distribution
  and the counterfactual is an extrapolation.
- **L-moment match.** For a plain `qfmix` fit,
  [`summary()`](https://rdrr.io/r/base/summary.html) shows the residual
  between sample and fitted L-moments – the goodness-of-fit.
- **Conditioning.** Prefer `legendre` over `polynomial`; the package
  warns when a monomial basis is ill-conditioned.
- **Monotonicity.** A valid quantile function is nondecreasing;
  `monotone = TRUE` enforces it on a grid for signed-weight fits.

``` r
c(pretreat_rmse = round(fit_dsc$pretreat_rmse, 3),
  n_controls = length(fit_dsc$controls))
#> pretreat_rmse    n_controls 
#>         0.023         6.000
```

## 10. Practical guidance and pitfalls

- **Judge fits by the curve, not single weights** – correlated bases
  make individual unstable while the quantile function is well
  determined.
- **For synthetic controls, check the pre-treatment RMSE first.** If the
  controls cannot reproduce the treated distribution before the policy,
  no method can trust the counterfactual after it.
- **Report bias-aware, uniform bands** for any inferential claim; the
  pointwise variance-only band under-covers in the tails.
- **Use `ridge` (the default) or `simplex`** for synthetic controls;
  signed weights extrapolate aggressively and can leave the
  valid-quantile region.
- **Tail questions need tail-aware bases** (`gev`, `pareto`) and
  sensible `trim`ming.

## 11. How qfmix relates to other tools

- **`DiSCos`** implements Gunsilius’s distributional synthetic control
  with placebo/permutation inference; `qfmix` adds the L-moment sieve
  estimator, signed/ridge weights, and strong-approximation confidence
  bands (Gunsilius 2023).
- **`Synth` / `gsynth`** are mean-only synthetic controls (Abadie,
  Diamond, and Hainmueller 2010); `qfmix` targets the whole
  distribution.
- **`Lmoments`** fits a *fixed* quantile mixture by L-moments (Karvanen
  2006); `qfmix` adds a growing (sieve) basis, convex constraints, and
  inference.
- For ordinary (single-distribution) quantile *regression* with
  covariates, see `quantreg` and the `mixqr` family (Koenker 2005).

## 12. Reporting and reproducibility

``` r
qs <- c(0.1, 0.5, 0.9)
eff_q <- pr$effect[vapply(qs, function(q) which.min(abs(pr$u - q)), integer(1))]
list(weights = round(fit_dsc$weights, 3),
     pretreat_rmse = round(fit_dsc$pretreat_rmse, 3),
     effect_at_10_50_90 = round(setNames(eff_q, paste0("p", qs * 100)), 3),
     bands = paste0(fit_dsc$band, if (fit_dsc$bias_aware) ", bias-aware"))
#> $weights
#> [1]  0.074  0.520  0.417 -0.607  0.226  0.326
#> 
#> $pretreat_rmse
#> [1] 0.023
#> 
#> $effect_at_10_50_90
#>   p10   p50   p90 
#> 0.350 0.120 0.111 
#> 
#> $bands
#> [1] "uniform, bias-aware"
```

Report: the control weights and the constraint used; the pre-treatment
fit quality; the distributional effect by percentile with bands; and the
band type (uniform, bias-aware) so readers know what the intervals
cover.

## References

Abadie, Alberto, Alexis Diamond, and Jens Hainmueller. 2010. “Synthetic
Control Methods for Comparative Case Studies.” *Journal of the American
Statistical Association* 105 (490): 493–505.

Alvarez, Luis A. F., and Vitor M. Orestes. 2024. “Quantile Mixture
Models: Estimation and Inference.”

Armstrong, Timothy B., and Michal Kolesár. 2018. “Optimal Inference in a
Class of Regression Models.” *Econometrica* 86 (2): 655–83.

Chernozhukov, Victor, Denis Chetverikov, and Kengo Kato. 2014.
“Anti-Concentration and Honest, Adaptive Confidence Bands.” *The Annals
of Statistics* 42 (5): 1787–1818.

Csörgő, Miklós, and Pál Révész. 1978. “Strong Approximations of the
Quantile Process.” *The Annals of Statistics* 6 (4): 882–94.

Ferman, Bruno. 2021. “On the Properties of the Synthetic Control
Estimator with Many Periods and Many Controls.” *Journal of the American
Statistical Association* 116 (536): 1764–72.

Gunsilius, Florian F. 2023. “Distributional Synthetic Controls.”
*Econometrica* 91 (3): 1105–17.

Hong, Han, and Jessie Li. 2020. “The Numerical Bootstrap.” *The Annals
of Statistics* 48 (1): 397–412.

Hosking, J. R. M. 1990. “L-Moments: Analysis and Estimation of
Distributions Using Linear Combinations of Order Statistics.” *Journal
of the Royal Statistical Society, Series B* 52 (1): 105–24.

Karvanen, Juha. 2006. “Estimation of Quantile Mixtures via L-Moments and
Trimmed L-Moments.” *Computational Statistics & Data Analysis* 51 (2):
947–59.

Koenker, Roger. 2005. *Quantile Regression*. Cambridge University Press.
