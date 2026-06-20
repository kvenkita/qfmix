# Solve the GMLM quadratic program `min 1/2 lambda' H lambda + g' lambda`.

Solve the GMLM quadratic program `min 1/2 lambda' H lambda + g' lambda`.

## Usage

``` r
solve_qp(H, g, constraint, M = 1, Dmono = NULL)
```

## Arguments

- H, g:

  QP data (`H` PSD).

- constraint:

  Weight set.

- M:

  Radius/budget for `"ridge"`.

- Dmono:

  Optional monotonicity inequality matrix (`Dmono lambda >= 0`).

## Value

The weight vector `lambda`.
