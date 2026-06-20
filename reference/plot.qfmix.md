# Plot a qfmix fit

Plot a qfmix fit

## Usage

``` r
# S3 method for class 'qfmix'
plot(x, band = NULL, u = stats::ppoints(200), ...)
```

## Arguments

- x:

  A `"qfmix"` object.

- band:

  Optional
  [`qfmix_boot()`](https://kvenkita.github.io/qfmix/reference/qfmix_boot.md)
  result (`target = "quantile"`) for a confidence ribbon.

- u:

  Probability grid.

- ...:

  Passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

Invisibly `x`.
