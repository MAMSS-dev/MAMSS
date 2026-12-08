# Simple arm efficacy stop

Stops an arm for efficacy at a given look when its test statistic is
greater (or smaller, depending on argument `alternative`) than the
efficacy limit of that look.

## Usage

``` r
eff.arm.simple(stats, look, lim, alternative, active = NULL)
```

## Arguments

- stats:

  the 'MAMSS' ingredient '`stats`', the vector of test statistics of the
  active target parameters at the current look.

- look:

  the 'MAMSS' ingredient '`look`', the current look (a scalar from 1 to
  J, J denoting the number of looks).

- lim:

  the efficacy cut-off values, either a vector of length J (one value
  per look, shared by all target parameters) or a J x n.target matrix
  (one value per look and target parameter), typically defined by using
  [mams](https://tjaki.github.io/MAMS/reference/MAMS.html). Limits are
  on the raw scale of the test statistic. A NA limit means no stop at
  that look.

- alternative:

  the 'MAMSS' ingredient '`alternative`', a string or a vector of
  strings (one per active target parameter) indicating the direction of
  the alternative hypothesis, either 'greater' or 'less'.

- active:

  the 'MAMSS' ingredient '`active`', a logical vector with one value per
  target parameter indicating the target parameters still active (used
  to select the columns of `lim` when `lim` is a matrix). Default `NULL`
  corresponds to all arms being active.

## Value

eff.arm.simple returns a logical vector indicating, for each active
target parameter, if efficacy is declared.

## See also

[fut.arm.simple](https://mamss-dev.github.io/MAMSS/reference/fut.arm.simple.md)

## Examples

``` r
eff.arm.simple(stats = c(2.9, 1.2), look = 1, lim = c(2.7, 2.2), alternative = "greater")
#> [1]  TRUE FALSE
eff.arm.simple(stats = c(-2.9, 1.2), look = 1, lim = -c(2.7, 2.2), alternative = "less")
#> [1]  TRUE FALSE
# arm-specific limits (J = 2 looks x K = 2 arms)
eff.arm.simple(stats = c(2.9, 2.9), look = 1, lim = cbind(c(2.7, 2.2), c(3, 2.2)),
               alternative = "greater")
#> [1]  TRUE FALSE
```
