# Two-Arm Multi-Stage: Count endpoint \[S\]

## 1 Context

We consider a group sequential trial with:

- **outcome**: overdispersed counts (e.g. a number of exacerbations)
  observed over a fixed exposure time,
- **design**: one experimental arm (T) compared with a control arm (C),
  $J = 3$ analyses (looks), efficacy limits and **non-binding futility
  limits**,
- **efficacy and futility rules**: with $Z$ the Wald statistic of
  $\log\left( \lambda_{T}/\lambda_{C} \right)$ at look $j$, T is
  declared effective when $Z < - e_{j}$ and the trial stops for futility
  when $Z > - f_{j}$, the limits $e_{j}$ and $f_{j}$ being given by
  rpact for $- Z$ (a smaller rate favouring T),
- **reference**: the package **rpact** (Wassmer and Pahlke 2026) designs
  such trials for negative binomial counts, the boundaries and stopping
  probabilities relying on the normal approximation of the Wald
  statistic of the log rate ratio.

This tutorial evaluates the operating characteristics of an rpact design
with `mamss`.

## 2 Design

For a setting considering, as in the rpact vignette *Count data
planning*, section *Designs with interim stages*,

- **groups**: a control arm (C) and an experimental arm (T) with rates
  $\lambda_{C} = 0.3$ and $\lambda_{T} = 0.2$ (a smaller rate favouring
  T), observed over an exposure time of 12 for all participants,
- **overdispersion**: a known overdispersion $\phi = 1.5$ (variance
  $\mu + \phi\mu^{2}$ for a mean count $\mu$),
- **looks**: at 40%, 70% and 100% of the information, which, with a
  fixed exposure time, is proportional to the number of participants,
- **limits**: O’Brien-Fleming type $\alpha$-spending and
  $\beta$-spending, the futility limits being non-binding,
- **type I error rate**: a one-sided $\alpha$ of 0.025,
- **power**: a probability of 0.8 of declaring T effective when
  $\lambda_{C} = 0.3$ and $\lambda_{T} = 0.2$ (as in rpact),

the sample sizes per arm and the limits can be obtained with **rpact**
as follows (`nb.H0` giving the stopping probabilities of the same design
under $H_{0}$, $\lambda_{T} = \lambda_{C} = 0.3$):

``` r
library(rpact)
design = getDesignGroupSequential(informationRates = c(0.4, 0.7, 1), beta = 0.2, typeOfDesign = "asOF",
                                  typeBetaSpending = "bsOF", bindingFutility = FALSE)
nb.H1  = getSampleSizeCounts(design = design, lambda1 = 0.2, lambda2 = 0.3, fixedExposureTime = 12, overdispersion = 1.5)
nb.H0  = getPowerCounts(design = design, lambda2 = 0.3, theta = 1, directionUpper = FALSE, fixedExposureTime = 12,
                        overdispersion = 1.5, maxNumberOfSubjects = nb.H1$maxNumberOfSubjects)
n.j = round(design$informationRates*nb.H1$maxNumberOfSubjects/2)
n.j
# [1]  79 138 197
design$criticalValues
# [1] 3.356869 2.444542 2.000539
design$futilityBounds
# [1] 0.1520924 1.2667283
# probabilities of stopping for efficacy and futility at each look, under H1 and H0
round(cbind(eff.H1 = nb.H1$rejectPerStage[,1], fut.H1 = c(nb.H1$futilityPerStage[,1], NA),
            eff.H0 = nb.H0$rejectPerStage[,1], fut.H0 = c(nb.H0$futilityPerStage[,1], NA)), 4)
#      eff.H1 fut.H1 eff.H0 fut.H0
# [1,] 0.0688 0.0427 0.0004 0.5604
# [2,] 0.4446 0.0829 0.0070 0.3421
# [3,] 0.2867     NA 0.0144     NA
round(c(power = sum(nb.H1$rejectPerStage), alpha = sum(nb.H0$rejectPerStage)), 4)
#  power  alpha 
# 0.8000 0.0218 
```

*Output obtained with rpact 5.0.0; the design values used below are
hard-coded, so that the results do not depend on later versions of
rpact.*

rpact gives 79, 138 and 197 participants per arm at the three looks (394
in total, sample sizes being rounded), with efficacy limits
$e = (3.357,2.445,2.001)$ and futility limits $f = (0.152,1.267)$.

## 3 Simulation

### 3.1 Cases

To assess the operating characteristics of the design defined above, we
consider one data-generating case, with mean counts over the exposure
time of 3.6 in both arms under $H_{0}$
($\lambda_{C} = \lambda_{T} = 0.3$), and of 3.6 in C and 2.4 in T under
$H_{1}$ ($\lambda_{C} = 0.3$, $\lambda_{T} = 0.2$):

1.  **design assumptions**: negative binomial counts with overdispersion
    1.5, tested with the Wald statistic of a negative binomial
    regression
    ([`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html), the
    overdispersion being estimated).

As the futility limits are non-binding, the type I error rate is
evaluated both with futility stops (actual) and without (the value
controlled by the design). The following Figure displays the probability
mass functions of the counts per group under $H_{1}$ (T: solid line; C:
dotted line):

![](gsd-count_files/figure-html/unnamed-chunk-2-1.png)

### 3.2 Code

The following code defines:

- `par_case`: the distribution parameters of the case,
- `stats.nb.fun`: the Wald statistic of the log rate ratio from
  [`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html), with an
  offset log(12) for the exposure time, the overdispersion being
  estimated,
- `run.fun`: a function running `mamss` for a given case and hypothesis,
  with or without futility stops.

``` r
library(MAMSS)

# settings
n.j    = c(79, 138, 197)                     # sample size per arm at each look
expo   = 12                                  # exposure time
lim.e  = -c(3.356869, 2.444542, 2.000539)    # efficacy limits for Z
lim.f  = -c(0.1520924, 1.2667283, 2.000539)  # futility limits for Z (last look: efficacy limit)

# distribution parameters per case (log mean count in C, then log rate ratio T/C), one row of coef.mu per hypothesis
par_case = list(assumptions = list(var = rNBI, coef.mu = rbind(H1 = c(log(0.3*12), log(0.2/0.3)), H0 = c(log(0.3*12), 0)),
                                   coef.sigma = log(1.5)))
stats.nb.fun = function(data, outcome, group, t){
    fit = suppressWarnings(MASS::glm.nb(data[,outcome] ~ data[,group] + offset(rep(log(t), nrow(data)))))
    cf  = coef(summary(fit))
    cf[2,"Estimate"]/cf[2,"Std. Error"]
}
run.fun = function(par, hyp, futility){
    mamss(model           = y ~ group,
          var             = list(y = par$var, group = alloc.fixed),
          coef.mu         = par$coef.mu[hyp,],
          coef.sigma      = par$coef.sigma,
          which           = 2,
          alternative     = "less",
          R               = 10000,
          n.kj            = rbind(C = n.j, T = n.j),
          stats           = stats.nb.fun,
          stats.control   = list(t = expo),
          eff.arm         = eff.arm.simple,
          eff.arm.control = list(lim = lim.e),
          fut.arm         = if(futility){fut.arm.simple}else{fut.arm.nostop},
          fut.arm.control = if(futility){list(lim = lim.f)}else{NULL},
          H0              = FALSE)
}
```

Thus, for case 1 (`par_case$assumptions`), we have:

- `var = rNBI`: negative binomial outcome (**gamlss.dist**), with mean
  $\mu$ and variance $\mu + \sigma\mu^{2}$,
- `coef.mu`: log mean count of C over the exposure time (log link:
  log(0.3\*12) = log(3.6)) and log rate ratio T/C, with one row per
  hypothesis: log(0.2/0.3) under H1 and 0 under H0,
- `coef.sigma = log(1.5)`: overdispersion $\sigma = \phi = 1.5$ (log
  link).

The operating characteristics of the design (79, 138 and 197
participants per arm at the three looks) are obtained with 10,000 trials
under H1 and under H0, with and without futility stops, as follows
(`eff` and `fut`: probabilities of stopping for efficacy and for
futility at each look; `reject`: power or type I error rate):

``` r
id.case = data.frame(case = "assumptions", hyp = c("H1", "H0", "H0"), futility = c(TRUE, TRUE, FALSE))
res = NULL
for(cw in 1:nrow(id.case)){# cw=1
    simw  = run.fun(par_case[[id.case$case[cw]]], id.case$hyp[cw], id.case$futility[cw])
    lookw = simw$H1$decision$look[1,]
    typew = simw$H1$decision$type[1,]
    res   = rbind(res, c(eff    = sapply(1:3, function(jw){mean(lookw==jw & typew==1)}),
                         fut    = sapply(1:3, function(jw){mean(lookw==jw & typew==2)}),
                         reject = mean(typew==1)))
    }# end cw
cbind(id.case, round(res, 4))
#          case hyp futility  eff1   eff2   eff3   fut1   fut2   fut3 reject
# 1 assumptions  H1     TRUE 0.076 0.4398 0.2890 0.0432 0.0806 0.0714 0.8048
# 2 assumptions  H0     TRUE 0.001 0.0068 0.0166 0.5581 0.3409 0.0766 0.0244
# 3 assumptions  H0    FALSE 0.001 0.0068 0.0206 0.0000 0.0000 0.0000 0.0284
```

### 3.3 Results

#### 3.3.1 Main operating characteristics

In the tables, blue gives the targets of the reference design (row
`Target`) and, when available, the operating characteristics reported by
the reference method (algorithm or publication); dark green gives the
`mamss` results obtained under the same conditions as the reference
method (distribution, effect sizes and statistic) that are close to the
reference values (within 1.96 Monte Carlo standard errors for
probabilities, 1% for expected sample sizes); brown gives FWERs
significantly above, and powers significantly below, their target
(two-sided test at the 5% level, with Monte Carlo standard error
$\sqrt{p(1 - p)/R}$ at the target value $p$ and $R$ trials).

Probability of stopping for efficacy and for futility at each look, and
power under $H_{1}$ (nominal value 0.8), with 10,000 trials:

| Method | Efficacy look 1 | Efficacy look 2 | Efficacy look 3 | Futility look 1 | Futility look 2 | Futility look 3 |  Power |
|:-------|----------------:|----------------:|----------------:|----------------:|----------------:|----------------:|-------:|
| Target |               – |               – |               – |               – |               – |               – |   0.80 |
| rpact  |          0.0688 |          0.4446 |          0.2867 |          0.0427 |          0.0829 |               – | 0.8000 |
| mamss  |          0.0760 |          0.4398 |          0.2890 |          0.0432 |          0.0806 |          0.0714 | 0.8048 |

Same under $H_{0}$, with the type I error rate (nominal value
$\alpha = 0.025$), with and without the non-binding futility stops:

| Method                 | Efficacy look 1 | Efficacy look 2 | Efficacy look 3 | Futility look 1 | Futility look 2 | Futility look 3 | Type I error |
|:-----------------------|----------------:|----------------:|----------------:|----------------:|----------------:|----------------:|-------------:|
| Target                 |               – |               – |               – |               – |               – |               – |        0.025 |
| rpact                  |          0.0004 |          0.0070 |          0.0144 |          0.5604 |          0.3421 |               – |       0.0218 |
| mamss                  |          0.0010 |          0.0068 |          0.0166 |          0.5581 |          0.3409 |          0.0766 |       0.0244 |
| mamss without futility |          0.0010 |          0.0068 |          0.0206 |               – |               – |               – |       0.0284 |

We can note that

- **Power** ($H_{1}$): the power (0.805) and the stopping probabilities
  at looks 2 and 3, and for futility, agree with rpact.
- **First look** (79 participants per arm): the probability of stopping
  for efficacy is slighly larger than reported by rpact, under $H_{1}$
  (0.076 against 0.069) and under $H_{0}$ (0.0010 against 0.0004),
  possibly due to the normal approximation being less accurate at the
  first look.
- **Type I error rate**: without futility stops, it is 0.028, above
  $\alpha = 0.025$; with the non-binding futility stops, it is 0.024.
- **Last look**: `mamss` counts as futility the trials ending without a
  declaration of efficacy, which rpact does not report.

#### 3.3.2 Estimates at stopping

``` r
parw    = par_case$assumptions
sim.est = mamss(model           = y ~ group,
                var             = list(y = parw$var, group = alloc.fixed),
                coef.mu         = parw$coef.mu["H1",],
                coef.sigma      = parw$coef.sigma,
                which           = 2,
                alternative     = "less",
                R               = 10000,
                n.kj            = rbind(C = n.j, T = n.j),
                stats           = stats.nb.fun,
                stats.control   = list(t = expo),
                eff.arm         = eff.arm.simple,
                eff.arm.control = list(lim = lim.e),
                fut.arm         = fut.arm.simple,
                fut.arm.control = list(lim = lim.f),
                H0              = FALSE,
                extended        = 2)    # 2: gamlss estimates of the targets at stopping
plot(sim.est, which = 6, ask = FALSE)
```

![](figures/gsd-count-estimates.png)

Trials stopping for efficacy at look 1 overestimate the effect of T
(mean log rate ratio of -0.82, for a true value of -0.41). Over all
trials, the mean estimate (-0.42) is close to the true value.

## References

Wassmer, Gernot, and Friedrich Pahlke. 2026. *rpact: Confirmatory
Adaptive Clinical Trial Design and Analysis*.
<https://doi.org/10.32614/CRAN.package.rpact>.
