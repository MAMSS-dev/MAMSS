# Sample size determination: Two-Arm One-Stage difference in means \[S\]

## Context

We consider the simplest trial: one experimental arm (T) compared with a
control arm (C) in a single analysis, with a normally distributed
outcome:

- $Y_{Ti} \sim N\left( \mu_{T},\sigma_{T}^{2} \right)$,
  $i = 1,\ldots,n_{T}$, and
  $Y_{Ci} \sim N\left( \mu_{C},\sigma_{C}^{2} \right)$,
  $i = 1,\ldots,n_{C}$,
- $H_{0}:\mu_{T} = \mu_{C}$ against $H_{1}:\mu_{T} = \mu_{C} + \delta$,
  $\delta > 0$,
- a two-sided test at level $\alpha$, and a target power $\omega$.

The aim is to find the smallest $n = n_{T} = n_{C}$ such that
$P\left( |Z| > z_{\alpha/2} \right) \geq \omega$ under $H_{1}$.

This tutorial obtains $n$ in three ways: from the analytic formula, by
simulation with `mamss` when $\sigma_{C}$ and $\sigma_{T}$ are known,
and by simulation with `mamss` when they are estimated (Welch test). The
two simulations differ only by the `stats` function.

## Analytic solution

When $\sigma_{C}$ and $\sigma_{T}$ are known, the test statistic is
$$Z = \frac{{\widehat{\mu}}_{T} - {\widehat{\mu}}_{C}}{\sqrt{\sigma_{T}^{2}/n_{T} + \sigma_{C}^{2}/n_{C}}}.$$
Under $H_{0}$, $Z \sim N(0,1)$. Under $H_{1}$,
$Z \sim N\left( \delta^{\star},1 \right)$ with
$\delta^{\star} = \delta/\sqrt{\sigma_{T}^{2}/n_{T} + \sigma_{C}^{2}/n_{C}}$,
so that
$$\omega = P\left( Z < - z_{\alpha/2} \right) + P\left( Z > z_{\alpha/2} \right) \approx 1 - \Phi\left( z_{\alpha/2} - \delta^{\star} \right).$$
Setting $z_{\alpha/2} - \delta^{\star} = - z_{\omega}$ and solving for
$n$ leads to
$$n = \frac{\left( \sigma_{T}^{2} + \sigma_{C}^{2} \right)\left( z_{\alpha/2} + z_{\omega} \right)^{2}}{\delta^{2}}.$$

We consider $\sigma_{C} = 1$, $\sigma_{T} = 2$, $\delta = 1$,
$\alpha = 0.05$ and $\omega = 0.9$:

``` r
sigma.k = c(C = 1, T = 2)
delta   = 1
alpha   = 0.05
power   = 0.9
sum(sigma.k^2)*(qnorm(1-alpha/2)+qnorm(power))^2/delta^2
# [1] 52.53712
```

So $n = 53$ participants per arm. Note that the formula ignores
$P\left( Z < - z_{\alpha/2} \right)$, which is negligible. The exact
power can easily be obtained by:

``` r
power.exact.fun = function(n){
    d = delta/sqrt(sum(sigma.k^2)/n)
    pnorm(-qnorm(1-alpha/2)+d)+pnorm(-qnorm(1-alpha/2)-d)
}
power.exact.fun(52:53)
# [1] 0.8971 0.9025
```

## Monte Carlo solution with `mamss`

Densities of the outcome per group under H1 (T: solid line; C: dotted
line):

![](ssc-gaussian_files/figure-html/unnamed-chunk-3-1.png)

The Monte Carlo solution

1.  generates $R$ trials for each candidate sample size $n$, under
    $H_{1}$ (and $H_{0}$),
2.  applies the test to each trial,
3.  estimates the power by the proportion of rejections, and selects the
    smallest $n$ with an estimated power above $\omega$.

In `mamss`, the trial is described by

- the model: a normal outcome with a group effect on the mean
  (`coef.mu`) and on the log standard deviation (`coef.sigma`),
- one analysis with `n` participants per arm (`n.kj`),
- a test statistic (`stats`) and an efficacy rule rejecting $H_{0}$ when
  the statistic exceeds $z_{\alpha/2}$ (`eff.arm.simple`), no futility
  rule (`fut.arm = NULL`),
- `H0 = TRUE`, so that the type I error rate is estimated as well (the
  group effect on the mean is set to 0).

As the test is two-sided, the statistics below return $|Z|$.

### Known standard deviations

With known $\sigma_{C}$ and $\sigma_{T}$, the statistic is $|Z|$ above,
which requires `sigma` in `stats.control`:

``` r
library(MAMSS)
stats.z.fun = function(data, outcome, group, sigma){
    ybar = tapply(data[,outcome], data[,group], mean)
    n.k  = tapply(data[,outcome], data[,group], length)
    abs(ybar[2]-ybar[1])/sqrt(sigma[1]^2/n.k[1]+sigma[2]^2/n.k[2])
}
run.fun = function(n, R, stats, stats.control = NULL){
    mamss(model           = list(y ~ group, sigma.formula = ~ group),
          var             = list(y = rNO, group = alloc.fixed),
          coef.mu         = c(0, delta),
          coef.sigma      = c(log(sigma.k[1]), log(sigma.k[2]/sigma.k[1])),
          which           = 2,
          R               = R,
          n.kj            = cbind(c(C = n, T = n)),
          stats           = stats,
          stats.control   = stats.control,
          eff.arm         = eff.arm.simple,
          eff.arm.control = list(lim = qnorm(1-alpha/2)),
          fut.arm         = NULL,
          H0              = TRUE,
          computation     = "parallel",
          mc.cores        = 8)
}
```

The power and type I error rate are then estimated for a set of sample
size values, with $R = 10,000$ trials each:

``` r
x.n     = 46:60
R       = 50001:60000
power.n = alpha.n = rep(NA, length(x.n))
for(nw in seq_along(x.n)){# nw=1
    simw        = run.fun(x.n[nw], R, stats.z.fun, list(sigma = sigma.k))
    power.n[nw] = simw$H1$target$par$efficacy
    alpha.n[nw] = simw$H0$target$par$efficacy
    }# end nw
round(cbind(n = x.n, power.exact = power.exact.fun(x.n), power.stud = power.n, alpha.stud = alpha.n), 4)
#        n power.exact power.stud alpha.stud
#  [1,] 46      0.8584     0.8624     0.0444
#  [2,] 47      0.8656     0.8686     0.0444
#  [3,] 48      0.8725     0.8768     0.0448
#  [4,] 49      0.8791     0.8820     0.0437
#  [5,] 50      0.8854     0.8871     0.0462
#  [6,] 51      0.8914     0.8932     0.0473
#  [7,] 52      0.8971     0.8985     0.0475
#  [8,] 53      0.9025     0.9043     0.0493
#  [9,] 54      0.9076     0.9103     0.0494
# [10,] 55      0.9126     0.9142     0.0501
# [11,] 56      0.9172     0.9201     0.0491
# [12,] 57      0.9217     0.9238     0.0473
# [13,] 58      0.9259     0.9295     0.0483
# [14,] 59      0.9299     0.9309     0.0498
# [15,] 60      0.9337     0.9353     0.0497
```

The smallest $n$ with an estimated power above 0.9 is 53, as with the
analytic formula.

### Estimated standard deviations

In practice, $\sigma_{C}$ and $\sigma_{T}$ are estimated and a Welch
test would typically be used. To define the sample size needed to power
the study when opting for a Welch test, only the `stats` function
changes:

``` r
stats.welch.fun = function(data, outcome, group){
    y = split(data[,outcome], data[,group])
    qnorm(1-t.test(y[[2]], y[[1]], var.equal = FALSE)$p.value/2)
}
power.welch.n = alpha.welch.n = rep(NA, length(x.n))
for(nw in seq_along(x.n)){# nw=1
    simw              = run.fun(x.n[nw], R, stats.welch.fun)
    power.welch.n[nw] = simw$H1$target$par$efficacy
    alpha.welch.n[nw] = simw$H0$target$par$efficacy
    }# end nw
round(cbind(n = x.n, power.stud = power.n, power.welch = power.welch.n, alpha.welch = alpha.welch.n), 4)
#        n power.stud power.welch alpha.welch
#  [1,] 46     0.8624      0.8522      0.0440
#  [2,] 47     0.8686      0.8583      0.0455
#  [3,] 48     0.8768      0.8674      0.0448
#  [4,] 49     0.8820      0.8740      0.0453
#  [5,] 50     0.8871      0.8796      0.0471
#  [6,] 51     0.8932      0.8870      0.0488
#  [7,] 52     0.8985      0.8931      0.0482
#  [8,] 53     0.9043      0.8972      0.0495
#  [9,] 54     0.9103      0.9045      0.0495
# [10,] 55     0.9142      0.9122      0.0500
# [11,] 56     0.9201      0.9123      0.0483
# [12,] 57     0.9238      0.9165      0.0476
# [13,] 58     0.9295      0.9233      0.0490
# [14,] 59     0.9309      0.9262      0.0483
# [15,] 60     0.9353      0.9289      0.0487
```

With estimated standard deviations, $n = 54$ participants per arm are
needed, i.e. 2 more in total than with known standard deviations, a
small price to pay.
