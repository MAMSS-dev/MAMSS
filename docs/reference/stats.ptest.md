# Z test statistics for the difference in two proportions

Computes, for each intervention arm, the Z test statistic comparing its
proportion of successes to the one of the reference (control) arm, using
the pooled proportion under the null hypothesis. Only superiority tests
are currently available (non-inferiority and equivalence tests of
proportions require a restricted estimate of the variance at the
margin).

## Usage

``` r
stats.ptest(data, outcome, group)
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

## Value

stats.ptest returns a vector of test statistics, one per intervention
arm (in the order of the levels of the grouping variable).

## Examples

``` r
set.seed(1)
dat = data.frame(y = rbinom(60, 1, rep(c(.3, .5, .3), each = 20)),
                 g = factor(rep(c("Control", "T1", "T2"), each = 20)))
stats.ptest(dat, outcome = "y", group = "g")
#>         T1         T2 
#>  0.3354102 -0.6708204 
```
