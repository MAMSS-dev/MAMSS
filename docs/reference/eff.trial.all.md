# Trial efficacy stop when all arms are effective

Stops the trial for efficacy if *all* target parameters reached efficacy
at the look of interest or before.

## Usage

``` r
eff.trial.all(eff.target)
```

## Arguments

- eff.target:

  the 'MAMSS' ingredient '`eff.target`' corresponding to a
  [logical](https://rdrr.io/r/base/logical.html) vector with one value
  per target parameter (i.e., of length `length(which)`, or
  `nrow(which)` when `which` is a contrast matrix) indicating if
  efficacy was reached for each target parameter at that stage or at a
  previous stage.

## Value

eff.trial.all returns a logical constant.

## Examples

``` r
eff.trial.all(eff.target = c(TRUE, FALSE))
#> [1] FALSE
```
