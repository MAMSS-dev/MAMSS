# Two-Arm Single-Stage: Non-inferiority, Counts - rpact \[NI\]

## 1 Context

We consider a trial with the aim of showing that an experimental arm (T)
is not worse than a control arm (C):

- **outcome**: overdispersed negative binomial counts (e.g. a number of
  exacerbations) observed over an exposure time of 1, with rates
  $\lambda_{T}$ and $\lambda_{C}$ in T and C (a larger rate being
  worse),
- **design**: T compared with C in a single analysis, with a
  non-inferiority margin $\delta_{0} > 1$ on the rate ratio,
- **hypotheses**:
  $$H_{0}:\lambda_{T}/\lambda_{C} \geq \delta_{0}\quad\text{against}\quad H_{1}:\lambda_{T}/\lambda_{C} < \delta_{0},$$
- **non-inferiority rule**: with $Z$ the Wald statistic of
  $\log\left( \lambda_{T}/\lambda_{C} \right) - \log\left( \delta_{0} \right)$,
  non-inferiority is declared when $Z < - z_{1 - \alpha}$.

The package **rpact** (Wassmer and Pahlke 2026) computes the sample size
of such designs for negative binomial counts with a known
overdispersion, based on the normal approximation of $Z$. This tutorial
evaluates with `mamss` two of the settings of the rpact vignette *Count
data planning*, section *The non-inferiority case*, which reproduces
Tables 2 and 3 of Friede and Schmidli (2010).

## 2 Design

For a setting considering

- **groups**: a control arm (C) and an experimental arm (T) with equal
  rates $\lambda_{C} = \lambda_{T}$, respectively equal to 1 in setting
  A and to 2 in setting B, observed over an exposure time of 1,
- **overdispersion**: a known overdispersion $\phi$ (variance
  $\lambda + \phi\lambda^{2}$) of 0.4 in setting A and 0.6 in setting B,
- **non-inferiority margin**: $\delta_{0} = 1.15$ in setting A and
  $\delta_{0} = 1.2$ in setting B,
- **type I error rate**: a one-sided $\alpha$ of 0.025 (probability of
  declaring non-inferiority when
  $\lambda_{T}/\lambda_{C} = \delta_{0}$),
- **power**: a probability of 0.8 of declaring non-inferiority when the
  rates are equal ($\lambda_{T}/\lambda_{C} = 1$), based on the normal
  approximation of $Z$ (as in rpact),

the sample size per arm $n$ can be obtained with the function
`getSampleSizeCounts` of **rpact** as follows:

``` r
library(rpact)
id.ni = data.frame(id = c("A", "B"), lambda = c(1, 2), phi = c(0.4, 0.6), delta0 = c(1.15, 1.2))
id.ni$n = sapply(1:nrow(id.ni), function(iw){
    getSampleSizeCounts(alpha = 0.025, beta = 0.2, lambda = id.ni$lambda[iw], theta = 1, thetaH0 = id.ni$delta0[iw],
                        overdispersion = id.ni$phi[iw], fixedExposureTime = 1)$nFixed2})
id.ni
#   id lambda phi delta0    n
# 1  A      1 0.4   1.15 1126
# 2  B      2 0.6   1.20  520
```

*Output obtained with rpact 5.0.0; the design values used below are
hard-coded, so that the results do not depend on later versions of
rpact.*

rpact gives $n = 1126$ participants per arm in setting A (2252 in total)
and $n = 520$ in setting B (1040 in total).

## 3 Simulation

### 3.1 Cases

To assess the operating characteristics of the designs defined above, we
consider two data-generating cases, with negative binomial counts with
the overdispersion of the design (0.4 in A, 0.6 in B), rates
$\left( \lambda_{C},\lambda_{T} \right)$ equal to (1, 1) in A and (2, 2)
in B under $H_{1}$, and to (1, 1.15) in A and (2, 2.4) in B under
$H_{0}$ (T at the margin), in all cases:

1.  **design assumptions**: Wald statistic with the overdispersion
    known, as assumed by rpact (`stats.nb.fun`),
2.  **estimated overdispersion**: Wald statistic of a negative binomial
    regression
    ([`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html)), the
    overdispersion being estimated (`stats.glmnb.fun`).

The following Figure displays the probability mass functions of the
counts per group (C, and T under $H_{1}$: solid line; T at the margin:
dashed line), for setting A (left) and B (right):

![](ni-negbin_files/figure-html/unnamed-chunk-2-1.png)

### 3.2 Code

The following code defines:

- `par_setting`: the distribution parameters of each setting,
- `stats.nb.fun`: the Wald statistic with the overdispersion known, as
  assumed by rpact, with
  $\text{Var}\{\log\left( \widehat{\lambda} \right)\} = \left( 1 + \phi\widehat{\lambda} \right)/\left( n\widehat{\lambda} \right)$
  in each arm,
- `stats.glmnb.fun`: the Wald statistic of a negative binomial
  regression
  ([`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html)), the
  overdispersion being estimated,
- `run.fun`: a function running `mamss` with `alternative = "less"` for
  a given setting, hypothesis and case, and returning the probability of
  declaring non-inferiority.

``` r
library(MAMSS)

# settings
n_setting      = c(A = 1126, B = 520)    # sample size per arm
delta0_setting = c(A = 1.15, B = 1.2)    # non-inferiority margin on the rate ratio
lim            = -qnorm(0.975)           # non-inferiority limit (-1.959964)

# distribution parameters per setting (log rate in C, then log rate ratio T/C), one row of coef.mu per hypothesis
par_setting = list(A = list(var = rNBI, coef.mu = rbind(H1 = c(0, 0), H0 = c(0, log(1.15))),
                            coef.sigma = log(0.4)),
                   B = list(var = rNBI, coef.mu = rbind(H1 = c(log(2), 0), H0 = c(log(2), log(1.2))),
                            coef.sigma = log(0.6)))
stats.nb.fun = function(data, outcome, group, t, dispersion, thetaH0 = 1){
    m.k  = tapply(data[,outcome], data[,group], mean)
    n.k  = tapply(data[,outcome], data[,group], length)
    vlog = (1+dispersion*m.k)/(n.k*m.k)
    (log(m.k[2]/m.k[1])-log(thetaH0))/sqrt(vlog[2]+vlog[1])
}
stats.glmnb.fun = function(data, outcome, group, t, thetaH0 = 1){
    fit = suppressWarnings(MASS::glm.nb(data[,outcome] ~ data[,group] + offset(rep(log(t), nrow(data)))))
    cf  = coef(summary(fit))
    (cf[2,"Estimate"]-log(thetaH0))/cf[2,"Std. Error"]
}
run.fun = function(par, n, delta0, hyp, case){
    sim = mamss(model           = list(y ~ group),
                var             = list(y = par$var, group = alloc.fixed),
                coef.mu         = par$coef.mu[hyp,],
                coef.sigma      = par$coef.sigma,
                which           = 2,
                alternative     = "less",
                R               = 10000,
                n.kj            = cbind(c(C = n, T = n)),
                stats           = list(known = stats.nb.fun, estimated = stats.glmnb.fun)[[case]],
                stats.control   = if(case=="known"){list(t = 1, dispersion = exp(par$coef.sigma), thetaH0 = delta0)}else{list(t = 1, thetaH0 = delta0)},
                eff.arm         = eff.arm.simple,
                eff.arm.control = list(lim = lim),
                fut.arm         = NULL,
                H0              = FALSE)
    sim$H1$target$par$efficacy
}
```

Thus, for setting A (`par_setting$A`) for example, we have:

- `var = rNBI`: negative binomial outcome (**gamlss.dist**), with mean
  $\mu$ and variance $\mu + \sigma\mu^{2}$,
- `coef.mu`: log rate of C (log link: log(1) = 0) and log rate ratio
  T/C, with one row per hypothesis: 0 under H1 and log(1.15) under H0,
- `coef.sigma = log(0.4)`: overdispersion $\sigma = \phi = 0.4$ (log
  link).

The operating characteristics of the designs (1126 and 520 participants
per arm) are obtained with 10,000 trials per setting, case and
hypothesis as follows:

``` r
id.case = data.frame(setting = rep(c("A", "B"), each = 2), case = rep(c("known", "estimated"), 2))
res = NULL
for(cw in 1:nrow(id.case)){# cw=1
    sw  = id.case$setting[cw]
    res = rbind(res, c(power = run.fun(par_setting[[sw]], n_setting[[sw]], delta0_setting[[sw]], "H1", id.case$case[cw]),
                       alpha = run.fun(par_setting[[sw]], n_setting[[sw]], delta0_setting[[sw]], "H0", id.case$case[cw])))
    }# end cw
cbind(id.case, round(res, 4))
#   setting      case  power  alpha
# 1       A     known 0.8033 0.0217
# 2       A estimated 0.8023 0.0215
# 3       B     known 0.8056 0.0270
# 4       B estimated 0.8050 0.0270
```

### 3.3 Results

In the tables, blue gives the targets of the reference design (row
`Target`) and, when available, the operating characteristics reported by
the reference method (algorithm or publication); dark green gives the
`mamss` results obtained under the same conditions as the reference
method (distribution, effect sizes and statistic) that are close to the
reference values (within 1.96 Monte Carlo standard errors for
probabilities, 1% for expected sample sizes); brown gives FWERs
significantly above, and powers significantly below, their target
(two-sided test at the 5% level, with Monte Carlo standard error
$\sqrt{p(1 - p)/R}$ at the target value $p$ and $R$ trials). rpact’s own
operating characteristics equal the targets.

Power (equal rates) and type I error rate (T at the margin) of the
non-inferiority design, with 1126 (A) and 520 (B) participants per arm
and 10,000 trials per setting and case:

| Setting | Case         |  Power | Type I error |
|:--------|:-------------|-------:|-------------:|
| A       | Target       |   0.80 |        0.025 |
| A       | 1/ known     | 0.8033 |       0.0217 |
| A       | 2/ estimated | 0.8023 |       0.0215 |
| B       | Target       |   0.80 |        0.025 |
| B       | 1/ known     | 0.8056 |       0.0270 |
| B       | 2/ estimated | 0.8050 |       0.0270 |

We can note that

- **Design assumptions** (case 1): the powers (0.8033 and 0.8056) agree
  with rpact. The normal approximation used by rpact is slightly
  conservative in setting A (type I error rate of 0.0217, significantly
  below 0.025), while the type I error rate of setting B (0.0270) does
  not differ significantly from 0.025.
- **Estimated overdispersion** (case 2): estimating the overdispersion
  with `glm.nb` changes nothing (differences of at most 0.001).

## References

Friede, Tim, and Heinz Schmidli. 2010. “Blinded Sample Size Reestimation
with Negative Binomial Counts in Superiority and Non-Inferiority
Trials.” *Methods of Information in Medicine* 49 (6): 618–24.
<https://doi.org/10.3414/ME09-02-0060>.

Wassmer, Gernot, and Friedrich Pahlke. 2026. *rpact: Confirmatory
Adaptive Clinical Trial Design and Analysis*.
<https://doi.org/10.32614/CRAN.package.rpact>.
