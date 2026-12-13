# Summary function for 'MAMSS' outputs

Summary method function for objects of class 'mamss'. It returns an
object of class 'summary.mamss', printed by
[print.summary.mamss](https://mamss-dev.github.io/MAMSS/reference/print.summary.mamss.md),
whose tables can be saved and reused.

## Usage

``` r
# S3 method for class 'mamss'
summary(object, extended = NULL, ...)
```

## Arguments

- object:

  An object of class 'mamss' (i.e., output of the function
  [mamss](https://mamss-dev.github.io/MAMSS/reference/mamss.md)).

- extended:

  An integer (0 or 1) or a logical (`FALSE` or `TRUE`) indicating if a
  standard (`extended = 0` or `FALSE`) or extended output
  (`extended = 1` or `TRUE`, adding the efficacy and futility
  probabilities per look, the distribution of the sample size per group
  and the stopping scenarios) should be returned. Default to `NULL`, in
  which case the extended output is returned if the argument `extended`
  of [mamss](https://mamss-dev.github.io/MAMSS/reference/mamss.md) used
  when generating `object` was larger than 0.

- ...:

  Additional arguments affecting the summary produced.

## Value

An object of class 'summary.mamss', i.e. a list with the elements
`call`, `n.sim` (number of Monte Carlo trials), `variables`, `model`,
`beta`, `target` (contrast matrix and target values, only when `which`
of [mamss](https://mamss-dev.github.io/MAMSS/reference/mamss.md) is a
contrast matrix), `group` (sample size per look and arm), `limits`
(stopping limits per look, if available), `extended` (0 or 1), `dropout`
(logical, whether a dropout function was used), `cumulative` (lists
`efficacy` and `futility` of cumulative probabilities per look under H0
and/or H1, `efficacy` including the row '... is best' of the first
target parameter, except when `which` is a contrast matrix), and, for
each evaluated hypothesis (`H0` and/or `H1`), a list with the elements
`target` (with 95% Monte Carlo confidence intervals of the efficacy
probabilities), `best` (under H1, except when `which` is a contrast
matrix: probability that the first target is declared effective with the
best statistic, with its 95% Monte Carlo confidence interval) and, if
`extended > 0`, `efficacy`, `futility`, `sample.sizes` (distribution of
the number of recruited and observed participants per group, side by
side) and `scenario`.

## Details

The efficacy probabilities of the target parameters are reported with
95% Monte Carlo confidence intervals (binomial quantiles over the
`n.sim` trials). The cumulative probabilities of efficacy and futility
stops are reported for each look, for each target parameter and for at
least one and all target parameters, and, for efficacy, for the first
target parameter being declared effective with the best test statistic
(see below). Under H1, except when `which` is a contrast matrix, the
probability that the first target parameter is declared effective with
the best test statistic (largest, or smallest when
`alternative = "less"`) among the target parameters analysed at the same
look is also reported. When the controls of `eff.arm` and `fut.arm`
contain a numeric element `lim`, the stopping limits are reported per
look.

## See also

[`mamss()`](https://mamss-dev.github.io/MAMSS/reference/mamss.md), the
function generating S3 objects of class 'mamss', and
[print.summary.mamss](https://mamss-dev.github.io/MAMSS/reference/print.summary.mamss.md).

## Examples

``` r
sim = mamss(model = outcome ~ intervention,
            var = list(outcome = rNO, intervention = alloc.fixed),
            coef.mu = c(0, 0.5, 0), coef.sigma = 0, which = 2:3, R = 100,
            n.kj = rbind(Control = c(42, 84), T1 = c(42, 84), T2 = c(42, 84)),
            stats = stats.ztest, stats.control = list(sigma = 1),
            eff.arm = eff.arm.simple, eff.arm.control = list(lim = c(2.731, 1.931)),
            eff.trial = eff.trial.any,
            fut.arm = fut.arm.simple, fut.arm.control = list(lim = c(0, 1.931)),
            computation = "sequential")
#>     Initialisation
#>     Evaluation of H1
#>     Evaluation of H0
#>     Results
summary(sim)
#> 
#> 
#> ── MAMS Simulation ─────────────────────────────────────────────────────────────
#>   (100 Monte Carlo samples)
#> 
#> 
#> ── Variables: 
#>   * outcome : rNO 
#>   * intervention : alloc.fixed 
#> 
#> 
#> ── Model:  
#>   * mu    :  outcome ~ intervention  (with identity link)
#> 
#> 
#> ── Mean parameter values: 
#>                id target Beta (H0) Beta (H1)
#>  1    (Intercept)  FALSE         0       0.0
#>  2 interventionT1   TRUE         0       0.5
#>  3 interventionT2   TRUE         0       0.0
#> 
#> 
#> ── Sample size per look and arm: 
#>         id reference active n=126 n=252
#>  1 Control      TRUE   TRUE    42    42
#>  2      T1     FALSE   TRUE    42    42
#>  3      T2     FALSE   TRUE    42    42
#> 
#> 
#> ── Stopping limits per look: 
#>          n=126 n=252
#> Efficacy 2.731 1.931
#> Futility 0.000 1.931
#> 
#> 
#> 
#> ── H0: Under the null hypothesis ──
#> 
#> 
#> ── Target parameters: 
#>                id alternative group efficacy CI95.lower CI95.upper futility
#>  1 interventionT1     greater    T1     0.02          0       0.05     0.98
#>  2 interventionT2     greater    T2     0.01          0       0.03     0.99
#>      At least one                       0.03          0       0.07     1.00
#>               All                       0.00          0       0.00     0.97
#>   0/0
#>  0.00
#>  0.01
#>  0.01
#>  0.00
#>   (CI95: 95% Monte Carlo confidence interval of the efficacy probability)
#> 
#> 
#> 
#> ── H1: Under the alternative hypothesis ──
#> 
#> 
#> ── Target parameters: 
#>                id alternative group efficacy CI95.lower CI95.upper futility
#>  1 interventionT1     greater    T1     0.91       0.85       0.96     0.09
#>  2 interventionT2     greater    T2     0.00       0.00       0.00     1.00
#>      At least one                       0.91       0.85       0.96     1.00
#>               All                       0.00       0.00       0.00     0.09
#>   0/0
#>  0.00
#>  0.24
#>  0.24
#>  0.00
#>   (CI95: 95% Monte Carlo confidence interval of the efficacy probability)
#> 
#>   Probability that interventionT1 is declared effective with the best test statistic: 0.91 [0.85, 0.96] 
#> 
#> 
#> 
#> ── Cumulative probabilities of efficacy stops per look ──
#> 
#> 
#>                        H0: n=126 H0: n=252 | H1: n=126 H1: n=252
#> interventionT1              0.01      0.02 |      0.31      0.91
#> interventionT2              0.00      0.01 |      0.00      0.00
#> At least one                0.01      0.03 |      0.31      0.91
#> interventionT1 is best      0.01      0.02 |      0.31      0.91
#> All                         0.00      0.00 |      0.00      0.00
#> 
#> 
#> ── Cumulative probabilities of futility stops per look ──
#> 
#> 
#>                H0: n=126 H0: n=252 | H1: n=126 H1: n=252
#> interventionT1      0.47      0.98 |      0.01      0.09
#> interventionT2      0.50      0.98 |      0.50      0.76
#> At least one        0.64      0.99 |      0.50      0.76
#> All                 0.33      0.97 |      0.01      0.09
#> ────────────────────────────────────────────────────────────────────────────────
#> 
res = summary(sim, extended = TRUE)
res$H1$efficacy
#>                              id alternative group early last overall
#> interventionT1 1 interventionT1     greater    T1  0.31  0.6    0.91
#> interventionT2 2 interventionT2     greater    T2  0.00  0.0    0.00
#> 1                  At least one                    0.31  0.6    0.91
#> 2                           All                    0.00  0.0    0.00
```
