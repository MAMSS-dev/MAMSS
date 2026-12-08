# Z test statistics (sigma known)

Computes, for each intervention arm, the Z test statistic comparing its
mean to the mean of the reference (control) arm, assuming a known common
standard deviation `sigma`. Superiority, non-inferiority and equivalence
versions are available via argument `type` (see
[stats.ttest](https://mamss-dev.github.io/MAMSS/reference/stats.ttest.md)
for details).

## Usage

``` r
stats.ztest(
  data,
  sigma,
  outcome,
  group,
  type = "superiority",
  margin = 0,
  look = 1
)
```

## Arguments

- data:

  the 'MAMSS' ingredient '`data`', a data frame containing the variables
  described in arguments '`model`' and '`var`' of
  [mamss](https://mamss-dev.github.io/MAMSS/reference/mamss.md).

- sigma:

  a scalar corresponding to the known standard deviation (to be
  indicated in `stats.control`).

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

stats.ztest returns a vector of test statistics, one per intervention
arm (in the order of the levels of the grouping variable).

## See also

[stats.ttest](https://mamss-dev.github.io/MAMSS/reference/stats.ttest.md)
and
[stats.welch](https://mamss-dev.github.io/MAMSS/reference/stats.welch.md)
for unknown variance(s).

## Examples

``` r
set.seed(1)
dat = data.frame(y = rnorm(60, rep(c(0, .5, 0), each = 20)),
                 g = factor(rep(c("Control", "T1", "T2"), each = 20)))
stats.ztest(dat, sigma = 1, outcome = "y", group = "g")
#>         T1         T2 
#>  0.9581847 -0.1635755 
stats.ztest(dat, sigma = 1, outcome = "y", group = "g", type = "ni", margin = .3)
#>        T1        T2 
#> 1.9068680 0.7851078 
```
