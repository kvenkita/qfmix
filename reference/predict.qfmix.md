# Mixture quantile function at probabilities

Mixture quantile function at probabilities

## Usage

``` r
# S3 method for class 'qfmix'
predict(object, u = stats::ppoints(100), ...)
```

## Arguments

- object:

  A `"qfmix"` object.

- u:

  Probabilities in `[0, 1]`.

- ...:

  Unused.

## Value

The fitted mixture quantiles `Q_mu(u)`.
