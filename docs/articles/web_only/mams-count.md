# Multi-Arm Multi-Stage: Count endpoints \[S\]

## 1 Context

Multi-arm multi-stage (MAMS) design with simultaneous stopping rules:

- **outcome**: count,
- **design**: $K$ experimental arms compared with a shared control arm,
  in up to $J$ stages,
- **efficacy rule**: the trial stops as soon as one arm has
  $Z_{kj} > e_{j}$,
- **futility rule**: an arm is dropped when $Z_{kj} \leq f_{j}$, and the
  trial stops when all arms are dropped,

where $Z_{kj}$ is the test statistic of arm $k$ at look $j$, and $e_{j}$
and $f_{j}$ are the efficacy and futility limits of look $j$.

For a count outcome, the **multiarm** package (function `des_gs_pois`)
designs group-sequential MAMS trials based on the rate-difference Wald
statistic
$$Z_{kj} = \frac{{\widehat{\lambda}}_{kj} - {\widehat{\lambda}}_{0j}}{\sqrt{{\widehat{\lambda}}_{0j}/n_{0j} + {\widehat{\lambda}}_{kj}/n_{kj}}},$$
where ${\widehat{\lambda}}_{kj}$ is the mean count of arm $k$ (0 for
control) with $n_{kj}$ participants at look $j$. Its operating
characteristics are computed from the multivariate normal approximation
of the statistics.

We compare this statistic with the Wald statistic of the log rate ratio
of a Poisson regression.

## 2 Design

For a setting considering the default parameters of `des_gs_pois`, with
three experimental arms and three stages,

- **groups**: a shared control group and three treatment arms (T1, T2
  and T3), with a rate of $\lambda_{0} = 5$ in the control group and of
  $\lambda_{0} + \delta_{1} = 6$ in an effective arm,
- **stages**: three stages with equal sample sizes per arm and stage,
  and the default (Pocock) efficacy and futility boundaries of
  `des_gs_pois`,
- **FWER**: a one-sided FWER of 0.025,
- **power**: a probability of 0.9 of declaring T1 effective when T1 is
  effective and T2, T3 are at the control rate (`power = "marginal"`),

the sample size per arm and stage $n$ and the limits $e_{j}$ and $f_{j}$
can be obtained with the function `des_gs_pois` of the **multiarm**
package as follows:

``` r
library(multiarm)
set.seed(1)                     # des_gs_pois uses mvtnorm (Monte Carlo integration)
des = des_gs_pois(K = 3, J = 3, alpha = 0.025, beta = 0.1, lambda0 = 5, delta1 = 1, delta0 = 0,
                  ratio = 1, power = "marginal", integer = TRUE)
des$n_factor
# [1] 56
des$e
# [1] 2.661732 2.661732 2.661732
des$f
# [1] -2.661732 -2.661732  2.661732
des$maxN
# [1] 672
```

*Output obtained with multiarm 0.13.5; the design values used below are
hard-coded, so that the results do not depend on later versions of
multiarm.*

The design has $n = 56$ participants per arm and stage (at most 672
participants), efficacy limits $e = (2.662,2.662,2.662)$ and futility
limits $f = ( - 2.662, - 2.662,2.662)$, so that every arm ends with a
decision.

## 3 Simulation

### 3.1 Cases

To assess the operating characteristics of the design defined above, we
consider three data-generating cases, the rates
$\left( \lambda_{0},\lambda_{1},\lambda_{2},\lambda_{3} \right)$ of
control, T1, T2 and T3 being

1.  **global null**: $(5,5,5,5)$,
2.  **T1 effective**: $(5,6,5,5)$,
3.  **all effective**: $(5,6,6,6)$,

each analysed with the rate-difference Wald statistic (as in
**multiarm**) and with the Wald statistic of the log rate ratio of a
Poisson regression. The operating characteristics of the design in these
cases under the normal approximation are given by `opchar_gs_pois`:

``` r
mx.lambda.sg = rbind(null = rep(5, 4), t1 = c(5, 6, 5, 5), all = c(5, rep(6, 3)))
set.seed(1)
opc = opchar_gs_pois(des, lambda = mx.lambda.sg)
round(as.data.frame(opc$opchar)[, c("Pdis", "P1", "P2", "P3", "ESS")], 4)
#     Pdis     P1     P2     P3      ESS
# 1 0.0250 0.0090 0.0090 0.0090 663.5771
# 2 0.9064 0.9054 0.0049 0.0049 432.9077
# 3 0.9885 0.6011 0.6011 0.6011 332.5497
```

and, by simulation (20,000 trials), by `sim_gs_pois`:

``` r
set.seed(1)
sim = sim_gs_pois(des, lambda = mx.lambda.sg, replicates = 20000, summary = FALSE)
round(as.data.frame(sim$sim)[, c("Pdis", "P1", "P2", "P3", "ESS")], 4)
#     Pdis     P1     P2     P3      ESS
# 1 0.0253 0.0092 0.0090 0.0084 663.6252
# 2 0.9065 0.9056 0.0046 0.0046 432.6392
# 3 0.9882 0.6160 0.6078 0.6088 335.3392
```

The following Figure displays the probability mass functions of the
outcome per group (effective arms, rate 6: solid line; control and
ineffective arms, rate 5: dotted line):

![](mams-count_files/figure-html/unnamed-chunk-4-1.png)

### 3.2 Code

The following code defines:

- `par_case`: the distribution parameters of each case,
- `stats.rd.fun`: the rate-difference Wald statistic (**multiarm**),
- `stats.glm.fun`: the Wald statistic of the log rate ratio from a
  Poisson regression (as the Poisson regression is saturated, its Wald
  statistic has a closed form, computed without calling `glm`),
- `run.fun`: a function running `mamss` for a given case and statistic,
  with the simultaneous rules (`eff.arm.simple` with `eff.trial.any`,
  `fut.arm.simple` with `fut.trial.all`) and the limits of the design.

``` r
library(MAMSS)

# settings
n     = 56                                    # sample size per arm and stage
m.kj  = matrix(n, 4, 3, dimnames = list(c("C", "T1", "T2", "T3"), NULL)) # sample sizes (arm by stage)
lim.e = c(2.661732, 2.661732, 2.661732)       # efficacy limits
lim.f = c(-2.661732, -2.661732, 2.661732)     # futility limits

# distribution parameters per case (log rate of C, then log rate ratios of T1, T2 and T3 compared to C)
par_case = list(null = list(var = rPO, coef.mu = c(log(5), 0, 0, 0)),
                t1   = list(var = rPO, coef.mu = c(log(5), log(1.2), 0, 0)),
                all  = list(var = rPO, coef.mu = c(log(5), log(1.2), log(1.2), log(1.2))))
# rate-difference Wald (multiarm)
stats.rd.fun = function(data, outcome, group){
    l = tapply(data[,outcome], data[,group], mean)
    n = tapply(data[,outcome], data[,group], length)
    (l[-1]-l[1])/sqrt(l[1]/n[1]+l[-1]/n[-1])
}
# Poisson regression Wald, log rate ratio / se
stats.glm.fun = function(data, outcome, group){
    l = tapply(data[,outcome], data[,group], mean)
    n = tapply(data[,outcome], data[,group], length)
    (log(l[-1])-log(l[1]))/sqrt(1/(n[1]*l[1])+1/(n[-1]*l[-1]))
}
run.fun = function(par, test){
    mamss(model           = list(y ~ group),
          var             = list(y = par$var, group = alloc.fixed),
          coef.mu         = par$coef.mu,
          which           = 2:4,
          R               = 10000,
          m.kj            = m.kj,
          stats           = list(rd = stats.rd.fun, glm = stats.glm.fun)[[test]],
          eff.arm         = eff.arm.simple,
          eff.arm.control = list(lim = lim.e),
          eff.trial       = eff.trial.any,
          fut.arm         = fut.arm.simple,
          fut.arm.control = list(lim = lim.f),
          fut.trial       = fut.trial.all,
          alternative     = "greater",
          H0              = FALSE)
}
```

Thus, for case 1 (`par_case$null`) for example, we have:

- `var = rPO`: Poisson outcome (log link),
- `coef.mu = c(log(5), 0, 0, 0)`: log rate of 5 in C, and log rate
  ratios with C of 0 in T1 to T3; in case 2 (`par_case$t1`), T1 has a
  log rate ratio of log(6/5) = log(1.2), i.e. a rate of 6.

The operating characteristics of the design (56 participants per arm and
stage) are obtained with 10,000 trials per case and statistic as
follows:

``` r
id.case = data.frame(case = rep(c("null", "t1", "all"), each = 2),
                     test = rep(c("rd", "glm"), 3))
res = NULL
for(cw in 1:nrow(id.case)){# cw=1
    simw = run.fun(par_case[[id.case$case[cw]]], id.case$test[cw])
    res  = rbind(res, c(Pdis = simw$H1$target$global$efficacy[1],
                        setNames(simw$H1$target$par$efficacy, c("P1", "P2", "P3")),
                        ESS  = mean(rowSums(simw$H1$sample$recruited))))
    }# end cw
cbind(id.case, round(res, 4))
#   case test   Pdis     P1     P2     P3      ESS
# 1 null   rd 0.0235 0.0108 0.0075 0.0067 664.0928
# 2 null  glm 0.0234 0.0107 0.0075 0.0067 664.1768
# 3   t1   rd 0.9043 0.9032 0.0040 0.0040 432.3816
# 4   t1  glm 0.9041 0.9030 0.0040 0.0040 432.9528
# 5  all   rd 0.9867 0.6202 0.6090 0.6105 337.9936
# 6  all  glm 0.9867 0.6198 0.6085 0.6097 338.6208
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

FWER (probability of declaring at least one arm effective under the
global null), probability of declaring each arm effective, and expected
sample size, from `opchar_gs_pois` (normal approximation), from
`sim_gs_pois` (simulation by **multiarm**, 20,000 trials) and from
`mamss` with 10,000 trials:

| Scenario      | Method                |   FWER |  P(T1) |  P(T2) |  P(T3) |  E(N) |
|:--------------|:----------------------|-------:|-------:|-------:|-------:|------:|
| global null   | Target                |  0.025 |      – |      – |      – |     – |
| global null   | multiarm (normal)     | 0.0250 | 0.0090 | 0.0090 | 0.0090 | 663.6 |
| global null   | multiarm (simulation) | 0.0253 | 0.0092 | 0.0090 | 0.0084 | 663.6 |
| global null   | rate difference       | 0.0235 | 0.0108 | 0.0075 | 0.0067 | 664.1 |
| global null   | Poisson               | 0.0234 | 0.0107 | 0.0075 | 0.0067 | 664.2 |
| T1 effective  | Target                |      – |   0.90 |      – |      – |     – |
| T1 effective  | multiarm (normal)     |      – |  0.905 |  0.005 |  0.005 | 432.9 |
| T1 effective  | multiarm (simulation) |      – |  0.906 |  0.005 |  0.005 | 432.6 |
| T1 effective  | rate difference       |      – |  0.903 |  0.004 |  0.004 | 432.4 |
| T1 effective  | Poisson               |      – |  0.903 |  0.004 |  0.004 | 433.0 |
| all effective | multiarm (normal)     |      – |  0.601 |  0.601 |  0.601 | 332.5 |
| all effective | multiarm (simulation) |      – |  0.616 |  0.608 |  0.609 | 335.3 |
| all effective | rate difference       |      – |  0.620 |  0.609 |  0.611 | 338.0 |
| all effective | Poisson               |      – |  0.620 |  0.609 |  0.610 | 338.6 |

We can note that

- **Rate difference**: the simulation recovers the operating
  characteristics of `des_gs_pois`, with a FWER of 0.0235 and a power of
  0.903 of declaring T1 effective. When all arms are effective, the
  probability of declaring each arm effective (about 0.61) is larger
  than the normal approximation of `opchar_gs_pois` (0.601), in
  agreement with the simulation of **multiarm** (`sim_gs_pois`).
- **Poisson regression**: with 56 participants per arm and stage and a
  rate of 5, the Wald statistics of the rate difference and of the log
  rate ratio lead to practically identical operating characteristics.

#### 3.3.2 Estimates at stopping

``` r
parw    = par_case$t1
sim.est = mamss(model           = list(y ~ group),
                var             = list(y = parw$var, group = alloc.fixed),
                coef.mu         = parw$coef.mu,
                which           = 2:4,
                R               = 10000,
                m.kj            = m.kj,
                stats           = stats.rd.fun,
                eff.arm         = eff.arm.simple,
                eff.arm.control = list(lim = lim.e),
                eff.trial       = eff.trial.any,
                fut.arm         = fut.arm.simple,
                fut.arm.control = list(lim = lim.f),
                fut.trial       = fut.trial.all,
                H0              = FALSE,
                extended        = 2)    # 2: gamlss estimates of the targets at stopping
plot(sim.est, which = 6, ask = FALSE)
```

![](figures/mams-count-estimates.png)

Trials stopping early for efficacy overestimate the effect of T1 (mean
log rate ratio of 0.27 at look 1, for a true value of 0.18); over all
trials, the mean estimate is 0.20 for T1 and 0.01 for T2 and T3 (true
value 0).
