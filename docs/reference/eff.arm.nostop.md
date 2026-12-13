# No arm-specific efficacy stop

Never stops an arm for efficacy (useful, for example, for futility-only
designs).

## Usage

``` r
eff.arm.nostop(stats)
```

## Arguments

- stats:

  the 'MAMSS' ingredient '`stats`', the vector of test statistics of the
  active target parameters at the current look.

## Value

eff.arm.nostop returns a logical vector of FALSE values, one per active
target parameter.

## Details

Note that an alternative is to use
[eff.arm.simple](https://mamss-dev.github.io/MAMSS/reference/eff.arm.simple.md)
with NA limits at the looks without stopping.

## Examples

``` r
eff.arm.nostop(stats = c(2.9, 1.2))
#> [1] FALSE FALSE
```
