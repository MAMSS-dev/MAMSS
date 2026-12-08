# T test statistics (common sigma unknown)

Computes, for each intervention arm, the Student T test statistic
comparing its mean to the mean of the reference (control) arm, the
common standard deviation being estimated by pooling the two arms'
variances.

## Usage

``` r
stats.ttest(data, outcome, group, type = "superiority", margin = 0, look = 1)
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

stats.ttest returns a vector of test statistics, one per intervention
arm (in the order of the levels of the grouping variable).

## Details

With \\\hat\theta\\ the estimated mean difference (intervention minus
control), \\se\\ its standard error and \\m\\ the margin, the statistic
equals \\\hat\theta/se\\ when `type = "superiority"`,
\\(\hat\theta+m)/se\\ when `type = "ni"` (testing \\H_0: \theta \le
-m\\), and \\\min\\(\hat\theta+m)/se, (m-\hat\theta)/se\\\\ when
`type = "equivalence"` (two one-sided tests of \\H_0: \|\theta\| \ge
m\\). All versions are oriented so that large values support the
alternative, i.e., they are used with `alternative = "greater"` in
[mamss](https://mamss-dev.github.io/MAMSS/reference/mamss.md).

## See also

[stats.ztest](https://mamss-dev.github.io/MAMSS/reference/stats.ztest.md)
for known variance and
[stats.welch](https://mamss-dev.github.io/MAMSS/reference/stats.welch.md)
for unequal variances.

## Examples

``` r
set.seed(1)
dat = data.frame(y = rnorm(60, rep(c(0, .5, 0), each = 20)),
                 g = factor(rep(c("Control", "T1", "T2"), each = 20)))
stats.ttest(dat, outcome = "y", group = "g")
#>         T1         T2 
#>  1.0735299 -0.1895335 
stats.ttest(dat, outcome = "y", group = "g", type = "equivalence", margin = c(.4, .3), look = 2)
#>          T1          T2 
#> -0.01064516  0.90969787 
```
