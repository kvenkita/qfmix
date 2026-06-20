# Plot a distributional synthetic-control result

Plot a distributional synthetic-control result

## Usage

``` r
# S3 method for class 'qfmix_dsc'
plot(x, period = NULL, which = c("counterfactual", "effect"), ...)
```

## Arguments

- x:

  A `"qfmix_dsc"` object.

- period:

  Which post-period to plot (default first).

- which:

  `"counterfactual"` (observed vs. counterfactual quantile) or
  `"effect"` (the distributional treatment effect with band).

- ...:

  Passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

Invisibly `x`.
