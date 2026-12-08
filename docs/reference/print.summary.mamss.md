# Print function for 'summary.mamss' objects

Print method function for objects of class 'summary.mamss' (i.e., output
of the function
[summary.mamss](https://mamss-dev.github.io/MAMSS/reference/summary.mamss.md)).

## Usage

``` r
# S3 method for class 'summary.mamss'
print(x, ...)
```

## Arguments

- x:

  An object of class 'summary.mamss'.

- ...:

  Additional arguments affecting the print produced.

## Value

Prints the summary and returns `x` invisibly.

## See also

[`summary.mamss()`](https://mamss-dev.github.io/MAMSS/reference/summary.mamss.md).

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
print(summary(sim, extended = TRUE))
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
#> ── Efficacy: 
#>                id alternative group early last overall
#>  1 interventionT1     greater    T1  0.01 0.01    0.02
#>  2 interventionT2     greater    T2  0.00 0.01    0.01
#>      At least one                    0.01 0.02    0.03
#>               All                    0.00 0.00    0.00
#> 
#> 
#> ── Futility: 
#>                id alternative group early last overall
#>  1 interventionT1     greater    T1  0.47 0.51    0.98
#>  2 interventionT2     greater    T2  0.51 0.48    0.99
#>      At least one                    0.65 0.66    1.00
#>               All                    0.33 0.33    0.97
#> 
#> 
#> ── Sample size per group: 
#>         id    ESS St.Dev q(0.1) q(0.5) q(0.9)
#>  1 Control  69.72  20.00     42     84     84
#>  2      T1  63.84  21.09     42     84     84
#>  3      T2  62.58  21.10     42     42     84
#>      Total 196.14  53.41    126    210    252
#> 
#> 
#> ── Scenarios: 
#>    id interventionT1 interventionT2 overall early
#>  1 22              2              2    0.97  0.34
#>  2 10              1              0    0.01  1.00
#>  3 12              1              2    0.01  0.00
#>  4 21              2              1    0.01  0.00
#>  where 0 = no stop (including degenerated 0/0 cases),
#>        1 = efficacy stop,
#>        2 = futility stop
#> 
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
#> ── Efficacy: 
#>                id alternative group early last overall
#>  1 interventionT1     greater    T1  0.31  0.6    0.91
#>  2 interventionT2     greater    T2  0.00  0.0    0.00
#>      At least one                    0.31  0.6    0.91
#>               All                    0.00  0.0    0.00
#> 
#> 
#> ── Futility: 
#>                id alternative group early last overall
#>  1 interventionT1     greater    T1  0.01 0.08    0.09
#>  2 interventionT2     greater    T2  0.74 0.26    1.00
#>      At least one                    0.74 0.31    1.00
#>               All                    0.01 0.03    0.09
#> 
#> 
#> ── Sample size per group: 
#>         id    ESS St.Dev q(0.1) q(0.5) q(0.9)
#>  1 Control  70.56  19.69     42     84     84
#>  2      T1  70.56  19.69     42     84     84
#>  3      T2  52.92  18.52     42     42     84
#>      Total 194.04  49.87    126    210    252
#> 
#> 
#> ── Scenarios: 
#>    id interventionT1 interventionT2 overall early
#>  1 12              1              2    0.67  0.10
#>  2 10              1              0    0.24  1.00
#>  3 22              2              2    0.09  0.11
#>  where 0 = no stop (including degenerated 0/0 cases),
#>        1 = efficacy stop,
#>        2 = futility stop
#> 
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
```
