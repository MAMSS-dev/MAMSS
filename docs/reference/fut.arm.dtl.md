# 'Drop the loser' arm futility stop

At looks with a NA futility limit, keeps the `n.keep[look]` best active
arms and stops the others ('losers') for futility. At looks with a
non-NA limit (typically the last one), stops an arm for futility when
its test statistic is smaller (or greater, depending on argument
`alternative`) than the limit.

## Usage

``` r
fut.arm.dtl(stats, look, lim, n.keep, alternative, active = NULL)
```

## Arguments

- stats:

  the 'MAMSS' ingredient '`stats`', the vector of test statistics of the
  active target parameters at the current look.

- look:

  the 'MAMSS' ingredient '`look`', the current look (a scalar from 1 to
  J, J denoting the number of looks).

- lim:

  the futility cut-off values, either a vector of length J or a J x
  n.target matrix (see
  [fut.arm.simple](https://mamss-dev.github.io/MAMSS/reference/fut.arm.simple.md)),
  defined, for example, by using
  [mams](https://tjaki.github.io/MAMS/reference/MAMS.html) with
  `method = "dtl"`. In the 'drop the loser' setting, only the last look
  should have a non-NA limit value.

- n.keep:

  a vector of integers of length J indicating the number of arms to keep
  at each look (to be indicated in `fut.arm.control`). Its last value is
  ignored as futility at look J is defined based on the Jth futility
  limit.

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

fut.arm.dtl returns a logical vector indicating, for each active target
parameter, if futility is declared.

## See also

[fut.arm.simple](https://mamss-dev.github.io/MAMSS/reference/fut.arm.simple.md)

## Examples

``` r
fut.arm.dtl(stats = c(0.5, 1.8, 1.1), look = 1, lim = c(NA, 2.1), n.keep = c(1, 1),
            alternative = "greater")
#> [1]  TRUE FALSE  TRUE
```
