# Multi-Arm Multi-Stage: Binary endpoints \[S\]

## 1 Context

Multi-arm multi-stage (MAMS) design with simultaneous stopping rules:

- **outcome**: binary response,
- **design**: $K$ experimental arms compared with a shared control arm,
  in up to $J$ stages,
- **efficacy rule**: the trial stops as soon as one arm has
  $Z_{kj} > e_{j}$,
- **futility rule**: an arm is dropped when $Z_{kj} \leq f_{j}$, and the
  trial stops when all arms are dropped,

where $Z_{kj}$ is the test statistic of arm $k$ at look $j$, and $e_{j}$
and $f_{j}$ are the efficacy and futility limits of look $j$.

For a binary outcome, the **multiarm** package (function `des_gs_bern`)
designs group-sequential MAMS trials based on the risk-difference Wald
statistic
$$Z_{kj} = \frac{{\widehat{\pi}}_{kj} - {\widehat{\pi}}_{0j}}{\sqrt{{\widehat{\pi}}_{0j}\left( 1 - {\widehat{\pi}}_{0j} \right)/n_{0j} + {\widehat{\pi}}_{kj}\left( 1 - {\widehat{\pi}}_{kj} \right)/n_{kj}}},$$
where ${\widehat{\pi}}_{kj}$ is the response rate of arm $k$ (0 for
control) with $n_{kj}$ participants at look $j$. Its operating
characteristics are computed from the multivariate normal approximation
of the statistics.

We compare the risk-difference Wald statistic with the Wald statistic of
the log odds ratio of a logistic regression.

## 2 Design

For a setting considering, as in the myelodysplastic syndrome example of
Grayling and Wason (2020) (a one-stage design with two experimental
arms, extended here to three experimental arms and three stages),

- **groups**: a shared control group and three treatment arms (T1, T2
  and T3), with a response rate of $\pi_{0} = 0.3$ in the control group
  and of $\pi_{0} + \delta_{1} = 0.45$ in an effective arm,
- **stages**: three stages with equal sample sizes per arm and stage,
  and the default (Pocock) efficacy and futility boundaries of
  `des_gs_bern`,
- **FWER**: a one-sided FWER of 0.15,
- **power**: a probability of 0.8 of declaring T1 effective when T1 is
  effective and T2, T3 are at the control rate (`power = "marginal"`),

the sample size per arm and stage $n$ and the limits $e_{j}$ and $f_{j}$
can be obtained with the function `des_gs_bern` of the **multiarm**
package as follows:

``` r
library(multiarm)
set.seed(1)                     # des_gs_bern uses mvtnorm (Monte Carlo integration)
des = des_gs_bern(K = 3, J = 3, alpha = 0.15, beta = 0.2, pi0 = 0.3, delta1 = 0.15, delta0 = 0,
                  ratio = 1, power = "marginal", integer = TRUE)
des$n_factor
# [1] 47
des$e
# [1] 1.875941 1.875941 1.875941
des$f
# [1] -1.875941 -1.875941  1.875941
des$maxN
# [1] 564
```

*Output obtained with multiarm 0.13.5; the design values used below are
hard-coded, so that the results do not depend on later versions of
multiarm.*

The design has $n = 47$ participants per arm and stage (at most 564
participants), efficacy limits $e = (1.876,1.876,1.876)$ and futility
limits $f = ( - 1.876, - 1.876,1.876)$, so that every arm ends with a
decision.

## 3 Simulation

### 3.1 Cases

To assess the operating characteristics of the design defined above, we
consider three data-generating cases, the response rates
$\left( \pi_{0},\pi_{1},\pi_{2},\pi_{3} \right)$ of control, T1, T2 and
T3 being

1.  **global null**: $(0.3,0.3,0.3,0.3)$,
2.  **T1 effective**: $(0.3,0.45,0.3,0.3)$,
3.  **all effective**: $(0.3,0.45,0.45,0.45)$,

each analysed with the risk-difference Wald statistic (as in
**multiarm**) and with the Wald statistic of the log odds ratio of a
logistic regression. The operating characteristics of the design in
these cases under the normal approximation are given by
`opchar_gs_bern`:

``` r
mx.pi.sg = rbind(null = rep(0.3, 4), t1 = c(0.3, 0.45, 0.3, 0.3), all = c(0.3, rep(0.45, 3)))
set.seed(1)
opc = opchar_gs_bern(des, pi = mx.pi.sg)
round(as.data.frame(opc$opchar)[, c("Pdis", "P1", "P2", "P3", "ESS")], 4)
#     Pdis     P1     P2     P3      ESS
# 1 0.1500 0.0587 0.0586 0.0587 515.8395
# 2 0.8180 0.8031 0.0400 0.0400 365.1868
# 3 0.9619 0.5627 0.5627 0.5627 283.2396
```

The following Figure displays the response rate per group in the three
cases:

![](mams-binary_files/figure-html/unnamed-chunk-3-1.png)

### 3.2 Code

The following code defines:

- `par_case`: the distribution parameters of each case,
- `stats.rd.fun`: the risk-difference Wald statistic (**multiarm**),
- `stats.glm.fun`: the Wald statistic of the log odds ratio from a
  logistic regression,
- `run.fun`: a function running `mamss` for a given case and statistic,
  with the simultaneous rules (`eff.arm.simple` with `eff.trial.any`,
  `fut.arm.simple` with `fut.trial.all`) and the limits of the design.

``` r
library(MAMSS)

# settings
n     = 47                                    # sample size per arm and stage
m.kj  = matrix(n, 4, 3, dimnames = list(c("C", "T1", "T2", "T3"), NULL)) # sample sizes (arm by stage)
lim.e = c(1.875941, 1.875941, 1.875941)       # efficacy limits
lim.f = c(-1.875941, -1.875941, 1.875941)     # futility limits

# distribution parameters per case (log odds of C, then log odds ratios of T1, T2 and T3 compared to C)
par_case = list(null = list(var = rBI, coef.mu = c(log(3/7), 0, 0, 0)),
                t1   = list(var = rBI, coef.mu = c(log(3/7), log(21/11), 0, 0)),
                all  = list(var = rBI, coef.mu = c(log(3/7), log(21/11), log(21/11), log(21/11))))
# risk-difference Wald (multiarm), unpooled variance
stats.rd.fun = function(data, outcome, group){
    p = tapply(data[,outcome], data[,group], mean)
    n = tapply(data[,outcome], data[,group], length)
    (p[-1]-p[1])/sqrt(p[1]*(1-p[1])/n[1]+p[-1]*(1-p[-1])/n[-1])
}
# logistic regression Wald, log odds ratio / se
stats.glm.fun = function(data, outcome, group){
    fit = glm(data[,outcome] ~ data[,group], family = binomial)
    summary(fit)$coefficients[-1, "z value"]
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

- `var = rBI`: binary outcome (binomial with one trial, logit link),
- `coef.mu = c(log(3/7), 0, 0, 0)`: log odds of 0.3 in C (log(0.3/0.7) =
  log(3/7)), and log odds ratios with C of 0 in T1 to T3; in case 2
  (`par_case$t1`), T1 has a log odds ratio of log((0.45/0.55)/(0.3/0.7))
  = log(21/11), i.e. a response rate of 0.45.

The operating characteristics of the design (47 participants per arm and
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
# 1 null   rd 0.1580 0.0693 0.0585 0.0618 511.8864
# 2 null  glm 0.1472 0.0636 0.0537 0.0557 517.4747
# 3   t1   rd 0.8171 0.8038 0.0395 0.0417 359.1505
# 4   t1  glm 0.8097 0.7966 0.0349 0.0361 366.7598
# 5  all   rd 0.9582 0.5758 0.5558 0.5655 280.0025
# 6  all  glm 0.9559 0.5784 0.5570 0.5691 291.2637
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
$\sqrt{p(1 - p)/R}$ at the target value $p$ and $R$ trials).

FWER (probability of declaring at least one arm effective under the
global null), probability of declaring each arm effective, and expected
sample size, from `opchar_gs_bern` (normal approximation) and from
`mamss` with 10,000 trials:

| Scenario      | Method          |  FWER | P(T1) | P(T2) | P(T3) |  E(N) |
|:--------------|:----------------|------:|------:|------:|------:|------:|
| global null   | Target          |  0.15 |     – |     – |     – |     – |
| global null   | multiarm        | 0.150 | 0.059 | 0.059 | 0.059 | 515.8 |
| global null   | risk difference | 0.158 | 0.069 | 0.059 | 0.062 | 511.9 |
| global null   | logistic        | 0.147 | 0.064 | 0.054 | 0.056 | 517.5 |
| T1 effective  | Target          |     – |  0.80 |     – |     – |     – |
| T1 effective  | multiarm        |     – | 0.803 | 0.040 | 0.040 | 365.2 |
| T1 effective  | risk difference |     – | 0.804 | 0.040 | 0.042 | 359.2 |
| T1 effective  | logistic        |     – | 0.797 | 0.035 | 0.036 | 366.8 |
| all effective | multiarm        |     – | 0.563 | 0.563 | 0.563 | 283.2 |
| all effective | risk difference |     – | 0.576 | 0.556 | 0.566 | 280.0 |
| all effective | logistic        |     – | 0.578 | 0.557 | 0.569 | 291.3 |

We can note that

- **Risk difference**: the simulation recovers `opchar_gs_bern`; the
  FWER (0.158) is slightly above 0.15, as the unpooled Wald test is
  slightly liberal with 47 participants per arm and stage.
- **Logistic regression**: slightly smaller FWER (0.147) and power
  (0.797), and a larger expected sample size.

## References

Grayling, Michael J., and James M. S. Wason. 2020. “A Web Application
for the Design of Multi-Arm Clinical Trials.” *BMC Cancer* 20: 80.
<https://doi.org/10.1186/s12885-020-6525-0>.
