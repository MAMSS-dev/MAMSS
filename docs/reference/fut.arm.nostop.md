# No arm-specific futility stop

Never stops an arm for futility.

## Usage

``` r
fut.arm.nostop(stats)
```

## Arguments

- stats:

  the 'MAMSS' ingredient '`stats`', the vector of test statistics of the
  active target parameters at the current look.

## Value

fut.arm.nostop returns a logical vector of FALSE values, one per active
target parameter.

## Details

Note that an alternative is to use
[fut.arm.simple](https://mamss-dev.github.io/MAMSS/reference/fut.arm.simple.md)
with NA limits at the looks without stopping.

## Examples

``` r
fut.arm.nostop(stats = c(-0.3, 1.2))
#> [1] FALSE FALSE
```
