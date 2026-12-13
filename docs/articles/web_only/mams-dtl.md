# Multi-Arm Multi-Stage: Drop-The-Losers \[S\]

## 1 Context

The setting of the drop-the-losers (DTL) design (Wason et al. 2017) is
as follows:

- **outcome**: normal (or sample size large enough for means to be
  normally distributed), with a known standard deviation $\sigma_{0}$
  common to all groups,
- **design**: $K$ experimental arms compared to a shared control arm
  over $J$ stages, the number of arms decreasing from stage to stage
  until a single experimental arm remains at the final analysis,
- **selection rule**: at each interim analysis $j$, the `n.keep[j]` arms
  with the largest test statistics are kept and the others (the
  ‘losers’) are dropped,
- **efficacy rule**: the remaining arm is declared effective when its
  test statistic $Z$ exceeds the critical value $u_{J}$, chosen so that
  the familywise error rate (FWER, the probability of declaring at least
  one ineffective arm effective) equals $\alpha$ under the global null
  hypothesis, accounting for the selection of the arms at the interim
  analyses.

The design assumes normal (or approximately normal) test statistics, a
known standard deviation $\sigma_{0}$ common to all arms and the planned
allocation.

## 2 Design

For a setting considering

- **groups**: a shared control group and six treatment arms (T1 to T6),
  3 arms being kept at the first interim analysis and 1 at the second
  (6:3:1), with standardised effects of $\delta = 0.5$ in T1 and
  $\delta_{0} = 0.1$ in T2 to T6 (least favourable configuration),
- **stages**: 3 stages with equal numbers of participants per arm and
  stage,
- **standard deviation**: 1,
- **FWER**: a one-sided FWER of 0.05,
- **power**: a probability of 0.9 of selecting T1 and declaring it
  effective under the least favourable configuration (as in `mams`),

the final critical value $u_{3}$ and the sample size per arm and stage
can be obtained via the function `mams` of the **MAMS** package (Jaki,
Pallmann, and Magirr 2019) with `method = "dtl"` as follows:

``` r
library(MAMS)
set.seed(1)
fit.dtl = mams(method = "dtl", K = c(6, 3, 1), J = 3, alpha = 0.05, power = 0.9,
               r = 1:3, r0 = 1:3, delta = 0.5, delta0 = 0.1, sd = 1, p = NULL, p0 = NULL)
fit.dtl$u
# [1]      NA      NA 2.19712
fit.dtl$n
# [1] 37
fit.dtl$N
# [1] 481
# simulated operating characteristics (excerpt of the print of fit.dtl)
fit.dtl
# Simulated error rates based on 50000 simulations:
# Prop. rejecting at least 1 hypothesis:               0.920
# Prop. rejecting first hypothesis (Z_1>Z_2,...,Z_K)   0.906
# Prop. rejecting hypothesis 1:                        0.906
# Expected sample size:                              481.000
```

*Output obtained with MAMS 3.0.3; the design values used below are
hard-coded, so that the results do not depend on later versions of
MAMS.*

The design has $u_{3} = 2.197$ and 37 participants per arm and stage
(481 in total).

## 3 Simulation

### 3.1 Cases

To assess the operating characteristics of the design defined above, we
consider five data-generating cases, with means (1, 1.5, 1.1, 1.1, 1.1,
1.1, 1.1) in the control arm and T1 to T6 under H1, and 1 in all arms
under H0, in all cases:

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
    $\sigma_{TF} = \sigma_{0}\sqrt{(\nu - 2)/\nu}$, so that its standard
    deviation equals $\sigma_{0}$,
5.  **gamma**: `GA` outcome with a common
    $\sigma_{GA} = \sigma_{0}/\mu_{C}$ (the coefficient of variation),
    so that the control arm has a standard deviation of $\sigma_{0}$ and
    arm $k$ a standard deviation of $\sigma_{GA}\mu_{k}$
    (heteroscedastic).

The following Figure displays the densities per group under H1 (T1:
solid; T2 to T6: dashed; control: dotted; means: thin vertical lines;
symmetric cases left, gamma right):

![](mams-dtl_files/figure-html/unnamed-chunk-2-1.png)

### 3.2 Code

The following code defines:

- `par_case`: the distribution parameters of each case,
- `run.fun`: a function running `mamss` for a given case and test, with
  `fut.arm.dtl` keeping the `n.keep[j]` arms with the largest statistics
  at look $j$ (when its limit is `NA`) and `eff.arm.simple` testing the
  remaining arm against $u_{3}$ at the final analysis.

``` r
library(MAMSS)

# settings
n      = 37                                    # sample size per arm and stage
sigma0 = 1                                     # assumed sigma
u      = c(NA, NA, 2.197)                      # efficacy limits (NA: selection only)
n.keep = c(3, 1, 1)                            # number of arms kept after each look
n.kj   = matrix(n*(1:3), 7, 3, byrow = TRUE,   # cumulative sample sizes (one row per arm)
                dimnames = list(c("Ctrl", paste0("T", 1:6)), NULL))

# distribution parameters per case under H1 (Ctrl, then T1 to T6 compared to Ctrl)
par_case = list(known     = list(var = rNO, coef.mu = c(1, 0.5, rep(0.1, 5)),
                                 coef.sigma = rep(0, 7)),
                estimated = list(var = rNO, coef.mu = c(1, 0.5, rep(0.1, 5)),
                                 coef.sigma = rep(0, 7)),
                hetero    = list(var = rNO, coef.mu = c(1, 0.5, rep(0.1, 5)),
                                 coef.sigma = c(0, rep(log(2), 6))),
                TF        = list(var = rTF, coef.mu = c(1, 0.5, rep(0.1, 5)),
                                 coef.sigma = c(log(sqrt(3/5)), rep(0, 6)), coef.nu = log(5)),
                GA        = list(var = rGA, coef.mu = c(0, log(1.5), rep(log(1.1), 5)),
                                 coef.sigma = rep(0, 7)))
run.fun = function(par, test, H0 = TRUE){
    mamss(model           = list(y ~ group, sigma.formula = ~ group),
          var             = list(y = par$var, group = alloc.fixed),
          coef.mu         = par$coef.mu,
          coef.sigma      = par$coef.sigma,
          coef.nu         = par$coef.nu,
          which           = 2:7,
          R               = 10000,
          n.kj            = n.kj,
          stats           = list(z = stats.ztest, t = stats.ttest, welch = stats.welch)[[test]],
          stats.control   = if(test=="z"){list(sigma = sigma0)}else{NULL},
          eff.arm         = eff.arm.simple,
          eff.arm.control = list(lim = u),
          eff.trial       = eff.trial.any,
          fut.arm         = fut.arm.dtl,
          fut.arm.control = list(lim = u, n.keep = n.keep),
          fut.trial       = fut.trial.all,
          H0              = H0)
}
```

Thus, for case 1 (`par_case$known`) for example, we have:

- `var = rNO`: normal outcome,
- `coef.mu = c(1, 0.5, rep(0.1, 5))`: mean of 1 in Ctrl, and differences
  with Ctrl of 0.5 in T1 and 0.1 in T2 to T6,
- `coef.sigma = rep(0, 7)`: standard deviation of 1 in Ctrl (log link:
  log(1) = 0), and no difference in T1 to T6.

The operating characteristics of the design (37 participants per arm and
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
        par0$coef.mu[2:7] = 0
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
#        case  test  fwer reject  best EN0 EN1
# 1     known     z 0.048  0.905 0.905 481 481
# 2 estimated     t 0.049  0.903 0.903 481 481
# 3 estimated welch 0.049  0.903 0.903 481 481
# 4    hetero     t 0.062  0.458 0.458 481 481
# 5    hetero welch 0.062  0.458 0.458 481 481
# 6        TF     t 0.051  0.905 0.905 481 481
# 7        TF welch 0.051  0.905 0.905 481 481
# 8        GA     t 0.048  0.718 0.718 481 481
# 9        GA welch 0.048  0.718 0.718 481 481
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
| Target                  | –     |  0.05 |      0.90 |       0.90 |       – |       – |
| MAMS::mams (simulation) | –     |     – |     0.906 |          – |   481.0 |   481.0 |
| 1/ known                | z     | 0.048 |     0.905 |      0.905 |   481.0 |   481.0 |
| 2/ estimated            | t     | 0.049 |     0.903 |      0.903 |   481.0 |   481.0 |
| 2/ estimated            | Welch | 0.049 |     0.903 |      0.903 |   481.0 |   481.0 |
| 3/ heteroscedastic      | t     | 0.062 |     0.458 |      0.458 |   481.0 |   481.0 |
| 3/ heteroscedastic      | Welch | 0.062 |     0.458 |      0.458 |   481.0 |   481.0 |
| 4/ TF                   | t     | 0.051 |     0.905 |      0.905 |   481.0 |   481.0 |
| 4/ TF                   | Welch | 0.051 |     0.905 |      0.905 |   481.0 |   481.0 |
| 5/ gamma                | t     | 0.048 |     0.718 |      0.718 |   481.0 |   481.0 |
| 5/ gamma                | Welch | 0.048 |     0.718 |      0.718 |   481.0 |   481.0 |

We can note that

- **Design assumptions** (case 1): the simulation recovers the operating
  characteristics of
  [`MAMS::mams`](https://tjaki.github.io/MAMS/reference/MAMS.html) (FWER
  of 0.048 and power of 0.905, against 0.05 and 0.906). The sample size
  is fixed (481), as one arm always reaches the final analysis.
- **Estimated $\sigma_{0}$** (case 2) and **t-family** (case 4): no
  practical difference with 37 participants per arm and stage. With
  equal sample sizes per arm, the pooled t statistic of each comparison
  equals the Welch statistic.
- **Heteroscedasticity** (case 3): the power drops to 0.46 and the FWER
  exceeds 0.05 (0.062), as the correlation between statistics (0.2) is
  smaller than the 0.5 assumed by the design.
- **Gamma** (case 5): the FWER is preserved (0.048), as all arms have a
  mean of 1, hence a standard deviation of 1, under H0. The power drops
  to 0.718, as the standard deviation of T1 under H1
  ($\sigma_{GA}\mu_{T1} = 1.5$) is larger than assumed.

#### 3.3.2 Estimates at stopping

``` r
parw    = par_case$known
sim.est = mamss(model           = list(y ~ group, sigma.formula = ~ group),
                var             = list(y = parw$var, group = alloc.fixed),
                coef.mu         = parw$coef.mu,
                coef.sigma      = parw$coef.sigma,
                which           = 2:7,
                R               = 10000,
                n.kj            = n.kj,
                stats           = stats.ztest,
                stats.control   = list(sigma = sigma0),
                eff.arm         = eff.arm.simple,
                eff.arm.control = list(lim = u),
                eff.trial       = eff.trial.any,
                fut.arm         = fut.arm.dtl,
                fut.arm.control = list(lim = u, n.keep = n.keep),
                fut.trial       = fut.trial.all,
                H0              = FALSE,
                extended        = 2)    # 2: gamlss estimates of the targets at stopping
plot(sim.est, which = 6, ask = FALSE)
```

![](figures/mams-dtl-estimates.png)

The arms dropped by the selection at looks 1 and 2 have low estimates,
and the arms kept to the final analysis have high ones (mean estimates
of about 0.38 for T2 to T6 when declared effective at look 3, for a true
value of 0.1): the selection biases the estimates of the arms it keeps.

## References

Jaki, Thomas, Philip Pallmann, and Dominic Magirr. 2019. “The R Package
MAMS for Designing Multi-Arm Multi-Stage Clinical Trials.” *Journal of
Statistical Software* 88 (4): 1–25.
<https://doi.org/10.18637/jss.v088.i04>.

Wason, James, Nigel Stallard, Jack Bowden, and Christopher Jennison.
2017. “A Multi-Stage Drop-the-Losers Design for Multi-Arm Clinical
Trials.” *Statistical Methods in Medical Research* 26 (1): 508–24.
<https://doi.org/10.1177/0962280214550759>.
