# L-moment covariance V_n = Var(integral P_L B_0), kernel Sigma0.

Uses the Brownian-bridge prefix-sum identity for `K %*% a`
(`K(u,v) = min(u,v) - uv`), so the cost is `O(n_grid * L)` rather than
the dense `O(n_grid^2)` kernel. Relies on `ug` being ascending
(quad_grid guarantees it).

## Usage

``` r
lmoment_cov(B, lambda, P, ug, wq, n)
```
