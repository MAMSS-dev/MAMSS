# Multi-Arm Multi-Stage: Simultaneous MAMS \[S\]

## 1 Context

The setting of the multi-arm multi-stage (MAMS) design with simultaneous
stopping rules (Magirr, Jaki, and Whitehead 2012) is as follows:

- **outcome**: normal (or sample size large enough for means to be
  normally distributed), with a known standard deviation $\sigma_{0}$
  common to all groups,
- **design**: $K$ experimental arms compared to a shared control arm
  over $J$ stages,
- **futility rule**: arm $k$ is dropped at look $j$ when
  $Z_{kj} < l_{j}$, and the trial stops when all arms are dropped,
- **efficacy rule**: the trial stops as soon as one arm has
  $Z_{kj} > u_{j}$, the boundaries being chosen so that the familywise
  error rate (FWER, the probability of declaring at least one
  ineffective arm effective) equals $\alpha$ under the global null
  hypothesis,

where $Z_{kj}$ is the test statistic of arm $k$ at look $j$, and $l_{j}$
and $u_{j}$ are the futility and efficacy limits of look $j$. The design
assumes normal (or approximately normal) test statistics, a known
standard deviation $\sigma_{0}$ common to all arms and the planned
allocation.

## 2 Design

For a setting considering

- **groups**: a shared control group and four treatment arms (T1 to T4),
  with standardised effects of $\delta = 0.5$ in T1 and
  $\delta_{0} = 0.1$ in T2 to T4 (least favourable configuration),
- **stages**: 3 stages with equal numbers of participants per arm and
  stage, and the triangular boundaries of Whitehead (1997),
- **standard deviation**: 1,
- **FWER**: a one-sided FWER of 0.05,
- **power**: a probability of 0.9 of detecting T1 as the best arm (T1
  declared effective with the largest test statistic, `T1 is best`)
  under the least favourable configuration (as in `mams`),

the boundaries $u$ and $l$ and the sample size per arm and stage can be
obtained via the function `mams` of the **MAMS** package (Jaki,
Pallmann, and Magirr 2019) (default `method = "simultaneous"`) as
follows:

``` r
library(MAMS)
set.seed(1)
fit.sim = mams(K = 4, J = 3, alpha = 0.05, power = 0.9, r = 1:3, r0 = 1:3,
               delta = 0.5, delta0 = 0.1, sd = 1, p = NULL, p0 = NULL,
               ushape = "triangular", lshape = "triangular")
fit.sim$u
# [1] 2.706187 2.391954 2.343626
fit.sim$l
# [1] 0.000000 1.435172 2.343626
fit.sim$n
# [1] 39
fit.sim$N
# [1] 585
# simulated operating characteristics (excerpt of the print of fit.sim)
fit.sim
# Simulated error rates based on 50000 simulations:
# Prop. rejecting at least 1 hypothesis:               0.920
# Prop. rejecting first hypothesis (Z_1>Z_2,...,Z_K)   0.904
# Prop. rejecting hypothesis 1:                        0.912
# Expected sample size:                              308.216
```

*Output obtained with MAMS 3.0.3; the design values used below are
hard-coded, so that the results do not depend on later versions of
MAMS.*

The design has $u = (2.706,2.392,2.344)$, $l = (0,1.435,2.344)$ and 39
participants per arm and stage (at most 585 in total).

## 3 Simulation

### 3.1 Cases

To assess the operating characteristics of the design defined above, we
consider five data-generating cases, with means (1, 1.5, 1.1, 1.1, 1.1)
in the control arm and T1 to T4 under H1, and 1 in all arms under H0, in
all cases:

1.  **design assumptions**: normal outcome with known $\sigma_{0} = 1$,
    tested with the z-test (`stats.ztest` with `sigma = 1`),
2.  **estimated $\sigma_{0}$**: normal outcome with standard deviation
    $\sigma_{0}$, estimated by the pooled t-test (`stats.ttest`, pooling
    the variance of each experimental arm and of the control arm) or by
    the Welch test (`stats.welch`),
3.  **heteroscedasticity**: normal outcome with standard deviations
    $\sigma_{C} = \sigma_{0}$ in the control arm and
    $\sigma_{T} = 2\sigma_{C} = 2\sigma_{0}$ in each experimental arm,
4.  **t-family**: `TF` outcome with $\nu = 5$ degrees of freedom and
    $\sigma_{TF} = \sigma_{0}\sqrt{(\nu - 2)/\nu} = \sqrt{3/5}$, so that
    its standard deviation equals $\sigma_{0}$,
5.  **gamma**: `GA` outcome with a common
    $\sigma_{GA} = \sigma_{0}/\mu_{C} = 1$ (the coefficient of
    variation), so that the control arm has a standard deviation of
    $\sigma_{0}$ and arm $k$ a standard deviation of
    $\sigma_{GA}\mu_{k} = \mu_{k}$ (heteroscedastic).

The following Figure displays the densities per group under H1 (T1:
solid; T2 to T4: dashed; control: dotted; means: thin vertical lines;
symmetric cases left, gamma right):

![](mams-simultaneous_files/figure-html/unnamed-chunk-2-1.png)

### 3.2 Code

The following code defines:

- `par_case`: the distribution parameters of each case,
- `run.fun`: a function running `mamss` for a given case and test, with
  `eff.arm.simple` and `eff.trial.any` for the efficacy rule, and
  `fut.arm.simple` and `fut.trial.all` for the futility rule.

``` r
library(MAMSS)

# settings
n      = 39                                    # sample size per arm and stage
sigma0 = 1                                     # assumed sigma
u      = c(2.706, 2.392, 2.344)                # efficacy limits
l      = c(0.000, 1.435, 2.344)                # futility limits
n.kj   = matrix(n*(1:3), 5, 3, byrow = TRUE,   # cumulative sample sizes (one row per arm)
                dimnames = list(c("Ctrl", paste0("T", 1:4)), NULL))

# distribution parameters per case under H1 (Ctrl, then T1 to T4 compared to Ctrl)
par_case = list(known     = list(var = rNO, coef.mu = c(1, 0.5, 0.1, 0.1, 0.1),
                                 coef.sigma = c(0, 0, 0, 0, 0)),
                estimated = list(var = rNO, coef.mu = c(1, 0.5, 0.1, 0.1, 0.1),
                                 coef.sigma = c(0, 0, 0, 0, 0)),
                hetero    = list(var = rNO, coef.mu = c(1, 0.5, 0.1, 0.1, 0.1),
                                 coef.sigma = c(0, log(2), log(2), log(2), log(2))),
                TF        = list(var = rTF, coef.mu = c(1, 0.5, 0.1, 0.1, 0.1),
                                 coef.sigma = c(log(sqrt(3/5)), 0, 0, 0, 0), coef.nu = log(5)),
                GA        = list(var = rGA, coef.mu = c(0, log(1.5), log(1.1), log(1.1), log(1.1)),
                                 coef.sigma = c(0, 0, 0, 0, 0)))
run.fun = function(par, test, H0 = TRUE){
    mamss(model           = list(y ~ group, sigma.formula = ~ group),
          var             = list(y = par$var, group = alloc.fixed),
          coef.mu         = par$coef.mu,
          coef.sigma      = par$coef.sigma,
          coef.nu         = par$coef.nu,
          which           = 2:5,
          R               = 10000,
          n.kj            = n.kj,
          stats           = list(z = stats.ztest, t = stats.ttest, welch = stats.welch)[[test]],
          stats.control   = if(test=="z"){list(sigma = sigma0)}else{NULL},
          eff.arm         = eff.arm.simple,
          eff.arm.control = list(lim = u),
          eff.trial       = eff.trial.any,
          fut.arm         = fut.arm.simple,
          fut.arm.control = list(lim = l),
          fut.trial       = fut.trial.all,
          H0              = H0)
}
```

Thus, for case 1 (`par_case$known`) for example, we have:

- `var = rNO`: normal outcome,
- `coef.mu = c(1, 0.5, 0.1, 0.1, 0.1)`: mean of 1 in Ctrl, and
  differences with Ctrl of 0.5 in T1 and 0.1 in T2 to T4,
- `coef.sigma = c(0, 0, 0, 0, 0)`: standard deviation of 1 in Ctrl (log
  link: log(1) = 0), and no difference in T1 to T4.

The operating characteristics of the design (39 participants per arm and
stage) are obtained with 10,000 trials per case and test as follows (for
the gamma case, H0 and H1 are run separately):

``` r
id.case = data.frame(case = c("known", rep(c("estimated", "hetero", "TF", "GA"), each = 2)),
                     test = c("z", rep(c("t", "welch"), 4)))
res = NULL
for(cw in 1:nrow(id.case)){# cw=1
    parw  = par_case[[id.case$case[cw]]]
    testw = id.case$test[cw]
    if(id.case$case[cw]=="GA"){
        par0 = parw
        par0$coef.mu[2:5] = 0
        h0   = run.fun(par0, testw, H0 = FALSE)$H1
        simw = run.fun(parw, testw, H0 = FALSE)
    }else{
        simw = run.fun(parw, testw)
        h0   = simw$H0
    }
    h1  = simw$H1
    res = rbind(res, c(fwer   = h0$target$global$efficacy[1],
                       reject = h1$target$par$efficacy[1],
                       best   = unname(summary(simw)$H1$best[1]),
                       EN0    = mean(rowSums(h0$sample$recruited)),
                       EN1    = mean(rowSums(h1$sample$recruited))))
    }# end cw
cbind(id.case, round(res[, 1:3], 3), round(res[, 4:5], 1))
#        case  test  fwer reject  best   EN0   EN1
# 1     known     z 0.046  0.907 0.901 316.9 308.8
# 2 estimated     t 0.050  0.906 0.900 316.1 306.3
# 3 estimated welch 0.050  0.906 0.900 316.1 306.3
# 4    hetero     t 0.061  0.511 0.500 321.4 354.2
# 5    hetero welch 0.061  0.511 0.500 321.4 354.2
# 6        TF     t 0.053  0.915 0.908 317.0 302.7
# 7        TF welch 0.053  0.915 0.908 317.0 302.7
# 8        GA     t 0.051  0.748 0.736 316.9 344.9
# 9        GA welch 0.051  0.748 0.736 316.9 344.9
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

FWER under H0, probability of declaring the first arm effective
(`Reject T1`), probability of declaring it effective with the largest
statistic among the arms analysed at the same look (`T1 is best`) under
H1, and expected sample size under H0 and H1, with 10,000 trials per
case:

| Case                    | Test  |  FWER | Reject T1 | T1 is best | E(N) H0 | E(N) H1 |
|:------------------------|:------|------:|----------:|-----------:|--------:|--------:|
| Target                  | –     |  0.05 |         – |       0.90 |       – |       – |
| MAMS::mams (simulation) | –     |     – |     0.912 |      0.904 |       – |   308.2 |
| 1/ known                | z     | 0.046 |     0.907 |      0.901 |   316.9 |   308.8 |
| 2/ estimated            | t     | 0.050 |     0.906 |      0.900 |   316.1 |   306.3 |
| 2/ estimated            | Welch | 0.050 |     0.906 |      0.900 |   316.1 |   306.3 |
| 3/ heteroscedastic      | t     | 0.061 |     0.511 |      0.500 |   321.4 |   354.2 |
| 3/ heteroscedastic      | Welch | 0.061 |     0.511 |      0.500 |   321.4 |   354.2 |
| 4/ TF                   | t     | 0.053 |     0.915 |      0.908 |   317.0 |   302.7 |
| 4/ TF                   | Welch | 0.053 |     0.915 |      0.908 |   317.0 |   302.7 |
| 5/ gamma                | t     | 0.051 |     0.748 |      0.736 |   316.9 |   344.9 |
| 5/ gamma                | Welch | 0.051 |     0.748 |      0.736 |   316.9 |   344.9 |

We can note that

- **Design assumptions** (case 1): the simulation recovers the operating
  characteristics of
  [`MAMS::mams`](https://tjaki.github.io/MAMS/reference/MAMS.html)
  (probabilities of 0.907 and 0.901 for rejecting the first hypothesis
  and for T1 being best, and expected sample size of 308.8 under H1,
  against 0.912, 0.904 and 308.2). The FWER (0.046) is within Monte
  Carlo error of 0.05.
- **Estimated $\sigma_{0}$** (case 2) and **t-family** (case 4): no
  practical difference with 39 participants per arm and stage (FWER of
  0.053 and power of 0.908 for the t-family). With equal sample sizes
  per arm, the pooled t statistic of each comparison equals the Welch
  statistic.
- **Heteroscedasticity** (case 3): the power (T1 is best) drops to 0.50
  and E(N) under H1 rises from 309 to 354; the FWER exceeds 0.05
  (0.061), the correlation (0.2) being below the 0.5 assumed.
- **Gamma** (case 5): the FWER (0.051) is close to 0.05, but the power
  (T1 is best) drops to 0.74 and E(N) under H1 rises from 309 to 345, as
  the standard deviation of T1 under H1 ($\sigma_{GA}\mu_{T1} = 1.5$) is
  larger than assumed.

#### 3.3.2 Estimates at stopping

``` r
parw    = par_case$known
sim.est = mamss(model           = list(y ~ group, sigma.formula = ~ group),
                var             = list(y = parw$var, group = alloc.fixed),
                coef.mu         = parw$coef.mu,
                coef.sigma      = parw$coef.sigma,
                which           = 2:5,
                R               = 10000,
                n.kj            = n.kj,
                stats           = stats.ztest,
                stats.control   = list(sigma = sigma0),
                eff.arm         = eff.arm.simple,
                eff.arm.control = list(lim = u),
                eff.trial       = eff.trial.any,
                fut.arm         = fut.arm.simple,
                fut.arm.control = list(lim = l),
                fut.trial       = fut.trial.all,
                H0              = FALSE,
                extended        = 2)    # 2: gamlss estimates of the targets at stopping
plot(sim.est, which = 6, ask = FALSE)
```

![](figures/mams-simultaneous-estimates.png)

Trials stopping early for efficacy overestimate the effect of T1 (mean
estimate of 0.76 at look 1, for a true value of 0.5); over all trials,
the mean estimate is 0.54 for T1 and 0.08 for T2 to T4 (true value 0.1),
as most of these arms stop for futility with a low estimate.

## References

Jaki, Thomas, Philip Pallmann, and Dominic Magirr. 2019. “The R Package
MAMS for Designing Multi-Arm Multi-Stage Clinical Trials.” *Journal of
Statistical Software* 88 (4): 1–25.
<https://doi.org/10.18637/jss.v088.i04>.

Magirr, Dominic, Thomas Jaki, and John Whitehead. 2012. “A Generalized
Dunnett Test for Multi-Arm Multi-Stage Clinical Studies with Treatment
Selection.” *Biometrika* 99 (2): 494–501.
<https://doi.org/10.1093/biomet/ass002>.

Whitehead, John. 1997. *The Design and Analysis of Sequential Clinical
Trials*. Revised second. Chichester: Wiley.
