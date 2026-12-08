# Trial futility stop when all arms are futile

Stops the trial for futility if *all* target parameters reached futility
at the look of interest or before.

## Usage

``` r
fut.trial.all(fut.target)
```

## Arguments

- fut.target:

  the 'MAMSS' ingredient '`fut.target`' corresponding to a
  [logical](https://rdrr.io/r/base/logical.html) vector with one value
  per target parameter (i.e., of length `length(which)`, or
  `nrow(which)` when `which` is a contrast matrix) indicating if
  futility was declared for each target parameter at that stage or at a
  previous stage.

## Value

fut.trial.all returns a logical constant.

## Examples

``` r
fut.trial.all(fut.target = c(TRUE, TRUE))
#> [1] TRUE
```
