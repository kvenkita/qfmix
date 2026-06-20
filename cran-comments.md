## Submission summary

First CRAN submission of **qfmix**, which approximates a target quantile function
by a sieve mixture of quantile basis functions estimated by a generalized method
of L-moments (a convex quadratic program), with numerical-bootstrap inference and
a distributional-synthetic-control wrapper. Method after Alvarez and Orestes
(2024).

## Test environments

* Local: Windows 11, R 4.4.x
* (Recommended: win-builder, R-hub, macOS before submission.)

## R CMD check results

0 ERRORs | 0 WARNINGs | NOTEs as below.

* **New submission.**
* **Possibly invalid URLs** (`github.com/kvenkita/qfmix`,
  `kvenkita.github.io/qfmix`): public at release. *(Action: create the repo /
  site, or remove the URLs.)*
* `docs/`, `_pkgdown.yml`, and the reference-manual PDF are excluded via
  `.Rbuildignore`.

## Dependencies

Imports `quadprog` (CRAN). No non-CRAN dependencies. (The `DiSCos` package is used
only for a comparison in the accompanying paper, not by qfmix itself.)

## Downstream dependencies

None.
