# Z or t test statistics of linear contrasts

Computes Z or t test statistics for linear combinations of model
parameters defined by the rows of a contrast matrix \\\mathbf{C}\\.

## Usage

``` r
stats.contrast(
  data,
  outcome,
  group,
  contrast,
  formula = NULL,
  sigma = NULL,
  null = 0,
  abs = FALSE
)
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

- contrast:

  the 'MAMSS' ingredient '`contrast`', the contrast matrix **C**, one
  row per target, with columns named as the parameters of `formula`.

- formula:

  an optional model formula, whose coefficients must match the column
  names of `contrast`. Default to `outcome ~ group`. Use the mu formula
  of [mamss](https://mamss-dev.github.io/MAMSS/reference/mamss.md) when
  it includes covariates (e.g. ANCOVA).

- sigma:

  an optional known standard deviation (Z test). Default `NULL` (t test,
  sigma estimated).

- null:

  a numeric vector (of length 1 or `nrow(contrast)`) of null values of
  the targets. Default 0.

- abs:

  a logical indicating if the absolute values of the test statistics
  should be returned (two-sided tests, like all pairwise comparisons
  with
  [eff.arm.simple](https://mamss-dev.github.io/MAMSS/reference/eff.arm.simple.md)).
  Default `FALSE`.

## Value

stats.contrast returns a vector of test statistics, one per row of
`contrast`.

## Details

For each target row \\\mathbf{c}^\top\\ of the contrast matrix
\\\mathbf{C}\\ (see argument `which` of
[mamss](https://mamss-dev.github.io/MAMSS/reference/mamss.md)), the test
statistic is computed as: \$\$T = \frac{\mathbf{c}^\top
\hat{\boldsymbol{\beta}} - \theta_0}{\sqrt{\mathbf{c}^\top \mathbf{V}
\mathbf{c}}}\$\$ where:

- \\\hat{\boldsymbol{\beta}}\\ is the ordinary least squares estimate
  from fitting `formula` to `data`.

- \\\theta_0\\ is the null hypothesis value specified by `null`.

- \\\mathbf{V}\\ is the covariance matrix of
  \\\hat{\boldsymbol{\beta}}\\. When `sigma = NULL` (default),
  \\\mathbf{V} = \hat{\sigma}^2 (\mathbf{X}^\top \mathbf{X})^{-1}\\ is
  estimated from the residual variance (yielding \\t\\-statistics). When
  `sigma` is supplied, \\\mathbf{V} = \sigma^2 (\mathbf{X}^\top
  \mathbf{X})^{-1}\\ is used (yielding \\Z\\-statistics).

## Examples

``` r
set.seed(1)
dat = data.frame(y = rnorm(60, rep(c(0, .5, 0), each = 20)),
                 g = factor(rep(c("Control", "T1", "T2"), each = 20)))
C = rbind("T1-C" = c(0, 1, 0), "T2-C" = c(0, 0, 1), "T2-T1" = c(0, -1, 1))
colnames(C) = c("(Intercept)", "gT1", "gT2")
stats.contrast(dat, outcome = "y", group = "g", contrast = C)
#>       T1-C       T2-C      T2-T1 
#>  1.1066718 -0.1889243 -1.2955960 
stats.contrast(dat, outcome = "y", group = "g", contrast = C, sigma = 1, abs = TRUE)
#>      T1-C      T2-C     T2-T1 
#> 0.9581847 0.1635755 1.1217602 
```
