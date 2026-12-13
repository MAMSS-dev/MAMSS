# Welch test statistics (unequal variances)

Computes, for each intervention arm, the Welch test statistic comparing
its mean to the mean of the reference (control) arm, the variance of
each arm being estimated separately. Superiority, non-inferiority and
equivalence versions are available via argument `type` (see
[stats.ttest](https://mamss-dev.github.io/MAMSS/reference/stats.ttest.md)
for details).

## Usage

``` r
stats.welch(data, outcome, group, type = "superiority", margin = 0, look = 1)
```

## Arguments

- data:

  the 'MAMSS' ingredient '`data`', a data frame containing the variables
  described in arguments '`model`' and '`var`' of
  [mamss](https://mamss-dev.github.io/MAMSS/reference/mamss.md).

- outcome:

  the 'MAMSS' ingredient '`outcome`', a string indicating the outcome
  variable name.

- group:

  the 'MAMSS' ingredient '`group`', a string indicating the grouping
  variable name.

- type:

  a string indicating the type of test: 'superiority' (default; or
  'sup'), 'ni' (non-inferiority; or 'noninf') or 'equivalence' (or
  'equiv').

- margin:

  a positive scalar, or a vector of length J (number of looks),
  indicating the non-inferiority or equivalence margin (ignored when
  `type = "superiority"`). When a vector is provided, `margin[look]` is
  used at look `look`.

- look:

  the 'MAMSS' ingredient '`look`', the current look (used only when
  `margin` is a vector).

## Value

stats.welch returns a vector of test statistics, one per intervention
arm (in the order of the levels of the grouping variable).

## See also

[stats.ztest](https://mamss-dev.github.io/MAMSS/reference/stats.ztest.md)
and
[stats.ttest](https://mamss-dev.github.io/MAMSS/reference/stats.ttest.md).

## Examples

``` r
set.seed(1)
dat = data.frame(y = rnorm(60, rep(c(0, .5, 0), each = 20), rep(c(1, 1.5, 1.5), each = 20)),
                 g = factor(rep(c("Control", "T1", "T2"), each = 20)))
stats.welch(dat, outcome = "y", group = "g")
#>         T1         T2 
#> 0.84077348 0.05200531 
```
