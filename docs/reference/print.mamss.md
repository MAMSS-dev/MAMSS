# Print function for MAMSS outputs

Print method function for objects of class 'mamss' (i.e., output of the
function [mamss](https://mamss-dev.github.io/MAMSS/reference/mamss.md)).

## Usage

``` r
# S3 method for class 'mamss'
print(x, ...)
```

## Arguments

- x:

  An object of class 'mamss'.

- ...:

  Additional arguments affecting the print produced.

## Value

Prints information for objects of class 'mamss'.

## See also

[`mamss()`](https://mamss-dev.github.io/MAMSS/reference/mamss.md), the
function generating S3 objects of class 'mamss'.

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
print(sim)
#> 
#>  MAMS Monte Carlo simulation.
#>  (100 Monte Carlo samples)
#> 
#>  Variables:
#>   * outcome : rNO 
#>   * intervention : alloc.fixed 
#> 
#>  Model:
#>   * mu    :  outcome ~ intervention  (with identity link)
#> 
#>  Call:
#>  mamss(model = outcome ~ intervention, var = list(outcome = rNO, 
#>     intervention = alloc.fixed), coef.mu = c(0, 0.5, 0), coef.sigma = 0, 
#>     which = 2:3, R = 100, n.kj = rbind(Control = c(42, 84), T1 = c(42, 
#>         84), T2 = c(42, 84)), stats = stats.ztest, stats.control = list(sigma = 1), 
#>     eff.arm = eff.arm.simple, eff.arm.control = list(lim = c(2.731, 
#>         1.931)), eff.trial = eff.trial.any, fut.arm = fut.arm.simple, 
#>     fut.arm.control = list(lim = c(0, 1.931)), computation = "sequential")
```
