# Holm step-down arm efficacy stop

Stops arms for efficacy at a given look using the Holm step-down
procedure across the active intervention arms. The test statistics are
converted to one-sided p-values assuming a standard normal distribution
under the null (`pnorm(-stats)` for `alternative = "greater"`,
`pnorm(stats)` for `"less"`). With m active arms and ordered p-values
p(1) \<= ... \<= p(m), efficacy is declared for arms (1), ..., (i) as
long as p(i) \<= alpha/(m - i + 1), alpha being the nominal level of the
current look; the procedure stops at the first non-significant p-value.

## Usage

``` r
eff.arm.holm(stats, look, alpha, alternative)
```

## Arguments

- stats:

  the 'MAMSS' ingredient '`stats`', the vector of test statistics of the
  active target parameters at the current look.

- look:

  the 'MAMSS' ingredient '`look`', the current look (a scalar from 1 to
  J, J denoting the number of looks).

- alpha:

  a vector of length J of nominal one-sided significance levels, one per
  look (for example, `pnorm(-mams.fit$u)` or increments of an
  alpha-spending function). A NA level means no stop at that look.

- alternative:

  the 'MAMSS' ingredient '`alternative`', a string or a vector of
  strings (one per active target parameter) indicating the direction of
  the alternative hypothesis, either 'greater' or 'less'.

## Value

eff.arm.holm returns a logical vector indicating, for each active target
parameter, if efficacy is declared.

## Details

The number of hypotheses m is the number of arms still active at the
current look: arms stopped earlier, for efficacy or futility, are no
longer counted. Dropping arms for futility therefore relaxes the Holm
thresholds of the remaining arms.

## See also

[eff.arm.simple](https://mamss-dev.github.io/MAMSS/reference/eff.arm.simple.md)

## Examples

``` r
# 3 active arms, one-sided level 0.025 at look 1
eff.arm.holm(stats = c(2.5, 2.3, 0.4), look = 1, alpha = c(0.025, 0.025),
             alternative = "greater")
#> [1]  TRUE  TRUE FALSE
# same decisions as stats::p.adjust
p.adjust(pnorm(-c(2.5, 2.3, 0.4)), method = "holm") <= 0.025
#> [1]  TRUE  TRUE FALSE
```
