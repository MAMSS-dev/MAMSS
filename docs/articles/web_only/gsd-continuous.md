# Two-Arm Multi-Stage: Continuous endpoints \[S+E\]

## 1 Context

This tutorial evaluates with `mamss` group sequential designs obtained
with the packages OptGS and lrstat, with:

- **outcome**: continuous, normal (or log-normal, analysed on the log
  scale),
- **design**: one experimental arm (T) compared with a control arm (C)
  at $J$ analyses (looks), each look adding the same number of
  participants per arm (the group size), $Z_{j}$ denoting the test
  statistic at look $j$.

We consider two packages, which differ by their aim and their stopping
rules:

- **OptGS** (Wason 2015): superiority of T ($Z_{j}$ positive when
  favouring T), the trial stopping for futility when $Z_{j} \leq f_{j}$
  and for efficacy when $Z_{j} > e_{j}$, with $f_{J} = e_{J}$ so that
  the last look ends with a decision. OptGS finds near-optimal designs,
  i.e. the group size and the limits minimising a weighted sum of
  expected sample sizes under a one-sided type I error rate $\alpha$ and
  a power $\omega$, for a known variance; for an unknown variance, it
  converts the limits by quantile substitution (Whitehead,
  Valdés-Márquez, and Lissmats 2009), keeping the group size of the
  known variance design,
- **lrstat** (Lu 2026): equivalence of T and C, with $\theta$ the
  difference between T and C and the equivalence margins $( - m,m)$,
  i.e. $H_{0}:\theta \leq - m$ or $\theta \geq m$ against
  $H_{1}: - m < \theta < m$, tested by two one-sided tests (TOST) at
  level $\alpha$ each. The trial stops for equivalence when the TOST
  statistic
  $Z_{j} = \min\{\left( {\widehat{\theta}}_{j} + m \right)/\text{se}_{j},\left( m - {\widehat{\theta}}_{j} \right)/\text{se}_{j}\}$
  exceeds the efficacy limit $e_{j}$, with no futility stop. lrstat
  obtains the limits with $\alpha$-spending functions, its operating
  characteristics relying on a normal approximation of the statistic
  with a known variance.

The operating characteristics reported by both packages rely on normal
statistics with a known variance.

## 2 OptGS R package

### 2.1 Design

For a first setting considering, as in Example 1 of Wason (2015),

- **groups**: C and T with means 0 and 1 (clinically relevant difference
  $\delta_{1} = 1$),
- **standard deviation**: a known standard deviation of 3 in both arms,
- **type I error rate**: a one-sided $\alpha$ of 0.05,
- **power**: $\omega = 0.9$, the probability of rejecting $H_{0}$ when
  $\mu_{T} - \mu_{C} = 1$ (known variance),
- **looks**: $J = 4$, with a $\delta$-minimax design (minimising the
  maximum expected sample size, `weights = c(0, 0, 1, 0)`),

the group size and the limits can be obtained with `optgs` as follows:

``` r
library(OptGS)
set.seed(1)
des.known = optgs(J = 4, alpha = 0.05, power = 0.9, delta0 = 0, delta1 = 1, sigma = 3, weights = c(0, 0, 1, 0))
des.known
# Groupsize:  50
# Futility boundaries  -0.27 0.65 1.29 1.82
# Efficacy boundaries  2.32 2.05 1.91 1.82
# ESS at null:     92.9
# ESS at CRD:      104.9
# Maximum ESS:     122.1
# Max sample-size: 200
des.known$ess
# [1]  92.93856 104.94725 122.11072
```

*Output obtained with OptGS 1.2; the design values used below are
hard-coded, so that the results do not depend on later versions of
OptGS.*

The design has 50 participants per arm and look (at most 200 per arm),
futility limits (-0.27, 0.65, 1.29, 1.82) and efficacy limits (2.32,
2.05, 1.91, 1.82), with expected sample sizes per arm of 92.9 under
$H_{0}$ and 104.9 under $H_{1}$.

For a second setting considering, as in the two-look example of Wason
(2015, sec. 2.6),

- **groups**: C and T with means 0 and 1 (clinically relevant difference
  $\delta_{1} = 1$),
- **standard deviation**: 1 in both arms, known ($z$-limits) or unknown
  (limits converted by quantile substitution, $t$-limits,
  `sd.known = FALSE`),
- **type I error rate**: a one-sided $\alpha$ of 0.05 (default),
- **power**: $\omega = 0.9$ (default), the probability of rejecting
  $H_{0}$ when $\mu_{T} - \mu_{C} = 1$ (known variance),
- **looks**: $J = 2$, with the default weights of `optgs`,

the group size and the limits can be obtained with `optgs` as follows:

``` r
set.seed(1)
des.z = optgs(J = 2, delta1 = 1, sigma = 1)
set.seed(1)
des.t = optgs(J = 2, delta1 = 1, sigma = 1, sd.known = FALSE)
des.z
# Groupsize:  9
# Futility boundaries  0.4 1.6
# Efficacy boundaries  3.17 1.6
# ESS at null:     12.1
# ESS at CRD:      16.3
# Maximum ESS:     16.5
# Max sample-size: 18
des.t
# Groupsize:  9
# Futility boundaries  0.4 1.65
# Efficacy boundaries  3.81 1.65
# ESS at null:     12.1
# ESS at CRD:      16.3
# Maximum ESS:     16.5
# Max sample-size: 18
des.z$ess
# [1] 12.10628 16.28719 16.50526
```

*Output obtained with OptGS 1.2; the design values used below are
hard-coded, so that the results do not depend on later versions of
OptGS.*

The design has 9 participants per arm and look (at most 18 per arm),
futility limits (0.4, 1.6) and efficacy limits (3.17, 1.6) with a known
variance, and (0.4, 1.65) and (3.81, 1.65) with an unknown variance, the
group size and the expected sample sizes per arm (12.1 under $H_{0}$ and
16.3 under $H_{1}$) being those of the known variance design.

### 2.2 Simulation

#### 2.2.1 Cases

To assess the operating characteristics of the designs defined above, we
consider three data-generating cases, with means 0 in C and T under
$H_{0}$, and 0 in C and 1 in T under $H_{1}$, in all cases:

1.  **known variance** (first setting): normal outcome with standard
    deviation 3, tested with the $z$-test ($\sigma = 3$ known) and the
    limits of `des.known`,
2.  **unknown variance, $z$-limits** (second setting): normal outcome
    with standard deviation 1, tested with the $z$-test ($\sigma = 1$
    known) and the limits of `des.z`,
3.  **unknown variance, $t$-limits** (second setting): normal outcome
    with standard deviation 1, tested with the $t$-test ($\sigma$
    estimated) and the limits of `des.t`.

The following Figures display the densities per group under $H_{1}$ (T:
solid line; C: dotted line), with a standard deviation of 3 (case 1) and
of 1 (cases 2 and 3):

![](gsd-continuous_files/figure-html/unnamed-chunk-3-1.png)

![](gsd-continuous_files/figure-html/unnamed-chunk-4-1.png)

#### 2.2.2 Code

The following code defines:

- `des_case`: the OptGS design of each case and test,
- `par_case`: the distribution parameters of each case,
- `run.fun`: a function running `mamss` for a given case, design and
  test, under $H_{1}$ and under $H_{0}$ (`H0 = TRUE`, setting the
  difference T-C to 0).

``` r
library(MAMSS)

# settings
# OptGS designs (hard-coded from the output of optgs above)
des.known = list(groupsize = 50,
                 futility  = c(-0.267249424587006, 0.646638959713451, 1.294948629954326, 1.820645050878882),
                 efficacy  = c(2.31557519199242, 2.05325120558565, 1.91380293228405, 1.82064505087888))
des.z     = list(groupsize = 9,
                 futility  = c(0.396373293107655, 1.603349675754821),
                 efficacy  = c(3.16618254624490, 1.60334967575482))
des.t     = list(groupsize = 9,
                 futility  = c(0.403627544301068, 1.646583288784897),
                 efficacy  = c(3.8085744124875, 1.6465832887849))
des_case = list(known = list(z = des.known), unknown = list(z = des.z, t = des.t)) # design per case and test

# distribution parameters per case (C, then T compared to C)
par_case = list(known   = list(var = rNO, coef.mu = c(0, 1), coef.sigma = log(3)),
                unknown = list(var = rNO, coef.mu = c(0, 1), coef.sigma = log(1)))
run.fun = function(par, des, test){
    J = length(des$efficacy)
    mamss(model           = y ~ group,
          var             = list(y = par$var, group = alloc.fixed),
          coef.mu         = par$coef.mu,
          coef.sigma      = par$coef.sigma,
          which           = 2,
          R               = 10000,
          n.kj            = rbind(C = des$groupsize*(1:J), T = des$groupsize*(1:J)),
          stats           = switch(test, z = stats.ztest, t = stats.ttest),
          stats.control   = switch(test, z = list(sigma = exp(par$coef.sigma)), t = NULL),
          eff.arm         = eff.arm.simple,
          eff.arm.control = list(lim = des$efficacy),
          fut.arm         = fut.arm.simple,
          fut.arm.control = list(lim = des$futility),
          H0              = TRUE)
}
```

Thus, for case 1 (`par_case$known`) for example, we have:

- `var = rNO`: normal outcome,
- `coef.mu = c(0, 1)`: mean 0 in C and difference T-C of 1 under $H_{1}$
  (identity link), the difference being set to 0 under $H_{0}$,
- `coef.sigma = log(3)`: standard deviation of 3 in both arms (log
  link), also given to the $z$-test (`exp(par$coef.sigma)`).

The operating characteristics of the designs are obtained with 10,000
trials per case, under $H_{0}$ (means 0, 0) for the type I error rate
and under $H_{1}$ (means 0, 1) for the power, with the expected sample
sizes per arm under both, as follows:

``` r
id.case = data.frame(case = c("known", "unknown", "unknown"), test = c("z", "z", "t"))
res = NULL
for(cw in 1:nrow(id.case)){# cw=1
    simw = run.fun(par_case[[id.case$case[cw]]], des_case[[id.case$case[cw]]][[id.case$test[cw]]], id.case$test[cw])
    rej0 = simw$H0$decision$type[1,]==1
    rej1 = simw$H1$decision$type[1,]==1
    res  = rbind(res, c(alpha  = mean(rej0), power = mean(rej1),
                        ess.H0 = mean(rowSums(simw$H0$sample$recruited))/2,
                        ess.H1 = mean(rowSums(simw$H1$sample$recruited))/2))
    }# end cw
cbind(id.case, round(res, 4))
#      case test  alpha  power  ess.H0   ess.H1
# 1   known    z 0.0509 0.8956 92.4900 105.3350
# 2 unknown    z 0.0526 0.8969 12.1527  16.2450
# 3 unknown    t 0.0542 0.8917 12.1473  16.7931
```

#### 2.2.3 Results

##### 2.2.3.1 Main operating characteristics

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

Known variance (case 1): type I error rate, power (nominal values
$\alpha = 0.05$, $\omega = 0.9$) and expected sample size per arm under
$H_{0}$ and $H_{1}$, with 10,000 trials:

| Method | Type I error |  Power | E(N) H0 | E(N) H1 |
|:-------|-------------:|-------:|--------:|--------:|
| Target |         0.05 |   0.90 |       – |       – |
| OptGS  |       0.0500 | 0.9000 |   92.94 |  104.95 |
| mamss  |       0.0509 | 0.8956 |   92.49 |  105.34 |

Unknown variance (cases 2 and 3): type I error rate, power (nominal
values $\alpha = 0.05$, $\omega = 0.9$) and expected sample size per arm
under $H_{0}$ and $H_{1}$, with 10,000 trials:

| Method                                | Type I error |  Power | E(N) H0 | E(N) H1 |
|:--------------------------------------|-------------:|-------:|--------:|--------:|
| Target                                |         0.05 |   0.90 |       – |       – |
| OptGS                                 |       0.0500 | 0.9000 |   12.11 |   16.29 |
| mamss, $z$-limits, $\sigma$ known     |       0.0526 | 0.8969 |   12.15 |   16.25 |
| mamss, $t$-limits, $\sigma$ estimated |       0.0542 | 0.8917 |   12.15 |   16.79 |

We can note that

- **$z$-test, $\sigma$ known** (cases 1 and 2): `mamss` reproduces the
  OptGS designs within Monte Carlo error.
- **Unknown variance, $t$-limits** (case 3): with an estimated variance
  and $t$-limits, the power falls to 0.892 and E(N) under $H_{1}$ rises
  to 16.8 (vs 16.3), as anticipated by Wason (2015).

##### 2.2.3.2 Estimates at stopping

``` r
parw    = par_case$known
sim.est = mamss(model           = y ~ group,
                var             = list(y = parw$var, group = alloc.fixed),
                coef.mu         = parw$coef.mu,
                coef.sigma      = parw$coef.sigma,
                which           = 2,
                R               = 10000,
                n.kj            = rbind(C = des.known$groupsize*(1:4), T = des.known$groupsize*(1:4)),
                stats           = stats.ztest,
                stats.control   = list(sigma = 3),
                eff.arm         = eff.arm.simple,
                eff.arm.control = list(lim = des.known$efficacy),
                fut.arm         = fut.arm.simple,
                fut.arm.control = list(lim = des.known$futility),
                H0              = FALSE,
                extended        = 2)    # 2: gamlss estimates of the targets at stopping
plot(sim.est, which = 6, ask = FALSE)
```

![](figures/gsd-continuous-optgs-estimates.png)

Trials stopping for efficacy at look 1 overestimate the difference (mean
estimate of 1.75, for a true value of 1), and futility stops
underestimate it; over all trials, the mean estimate is 1.12.

## 3 lrstat R package

### 3.1 Design

For a first setting considering, as in Example 1 of
`getDesignMeanDiffEquiv` (difference in means),

- **groups**: C and T with equal means (true difference 0), and
  equivalence margins $\pm 1.3$ on the difference in means,
- **standard deviation**: a known standard deviation of 2.2 in both
  arms,
- **type I error rate**: a one-sided $\alpha$ of 0.05 for each of the
  two one-sided tests,
- **power**: 0.9, the probability of concluding equivalence when the
  true difference is 0 (normal approximation, known variance),
- **looks**: $J = 4$, with O’Brien-Fleming type $\alpha$-spending,

the sample sizes and the limits can be obtained with
`getDesignMeanDiffEquiv` as follows:

``` r
library(lrstat)
des.md = getDesignMeanDiffEquiv(beta = 0.1, n = NA, meanDiffLower = -1.3, meanDiffUpper = 1.3,
                                meanDiff = 0, stDev = 2.2, kMax = 4, alpha = 0.05, typeAlphaSpending = "sfOF")
des.md$byStageResults[, c("numberOfSubjects", "efficacyBounds", "rejectPerStage")]
#   numberOfSubjects efficacyBounds rejectPerStage
# 1               32       3.749552   0.0000000000
# 2               64       2.539942   0.0001800404
# 3               96       2.016070   0.6281060573
# 4              128       1.720177   0.2740887903
des.md$overallResults[, c("overallReject", "expectedNumberOfSubjectsH1")]
#   overallReject expectedNumberOfSubjectsH1
# 1     0.9023749                   107.8891
```

*Output obtained with lrstat 0.3.4; the design values used below are
hard-coded, so that the results do not depend on later versions of
lrstat.*

The design has 16 participants per arm and look (at most 128
participants) and efficacy limits (3.750, 2.540, 2.016, 1.720), with a
power of 0.902 and an expected total sample size of 107.9 under $H_{1}$.

For a second setting considering, as in Example 1 of
`getDesignMeanRatioEquiv` (ratio of means),

- **groups**: C and T with equal means (true ratio of means 1), and
  equivalence margins 0.8 and 1.25 on the ratio of means,
- **coefficient of variation**: 0.35 in both arms, the analysis being
  performed on the log scale, where the standard deviation equals
  $\sqrt{\log\left( 1 + \text{CV}^{2} \right)} = 0.340$ and the margins
  are $\pm \log(1.25)$,
- **type I error rate**: a one-sided $\alpha$ of 0.05 for each of the
  two one-sided tests,
- **power**: 0.9, the probability of concluding equivalence when the
  true ratio is 1 (normal approximation, known variance),
- **looks**: $J = 4$, with O’Brien-Fleming type $\alpha$-spending,

the sample sizes and the limits can be obtained with
`getDesignMeanRatioEquiv` as follows:

``` r
des.mr = getDesignMeanRatioEquiv(beta = 0.1, n = NA, meanRatioLower = 0.8, meanRatioUpper = 1.25,
                                 meanRatio = 1, CV = 0.35, kMax = 4, alpha = 0.05, typeAlphaSpending = "sfOF")
des.mr$byStageResults[, c("numberOfSubjects", "efficacyBounds", "rejectPerStage")]
#   numberOfSubjects efficacyBounds rejectPerStage
# 1               26       3.749552   3.469447e-18
# 2               52       2.539942   1.843779e-04
# 3               78       2.016070   6.301445e-01
# 4              104       1.720177   2.729331e-01
des.mr$overallResults[, c("overallReject", "expectedNumberOfSubjectsH1")]
#   overallReject expectedNumberOfSubjectsH1
# 1     0.9032619                   87.60666
```

*Output obtained with lrstat 0.3.4; the design values used below are
hard-coded, so that the results do not depend on later versions of
lrstat.*

The design has 13 participants per arm and look (at most 104
participants) and the same efficacy limits, with a power of 0.903 and an
expected total sample size of 87.6 under $H_{1}$.

### 3.2 Simulation

#### 3.2.1 Cases

To assess the operating characteristics of the designs defined above, we
consider two data-generating cases, with mean 0 in C (on the log scale
for the ratio) in all cases:

1.  **difference in means**: normal outcome with standard deviation 2.2,
    with means in T of 0 under $H_{1}$, and of -1.3 and 1.3 at the
    margins, tested with the $z$-test ($\sigma = 2.2$ known, as assumed
    by lrstat) and the $t$-test ($\sigma$ estimated),
2.  **ratio of means**: log-normal outcome with standard deviation
    $\sqrt{\log\left( 1 + 0.35^{2} \right)} = 0.340$ on the log scale
    (coefficient of variation 0.35), with log-scale means in T of 0
    under $H_{1}$, and of $\log(0.8)$ and $\log(1.25)$ at the margins
    (ratios of means T/C of 1, 0.8 and 1.25), analysed on the log scale
    with the $z$-test ($\sigma = 0.340$ known) and the $t$-test
    ($\sigma$ estimated).

The following Figures display the densities per group (C, and T under
$H_{1}$: solid line; T at the margins: dashed lines), for the difference
in means (case 1) and the ratio of means (case 2):

![](gsd-continuous_files/figure-html/unnamed-chunk-11-1.png)

![](gsd-continuous_files/figure-html/unnamed-chunk-12-1.png)

#### 3.2.2 Code

The following code redefines `des_case`, `par_case` and `run.fun` of the
OptGS section, and defines:

- `des_case` and `margin_case`: the lrstat design and the equivalence
  margin (on the log scale for the ratio) of each case,
- `par_case`: the distribution parameters of each case, with one row of
  `coef.mu` per hypothesis ($H_{1}$ and the two margins),
- `stats.equiv.fun`: the TOST statistic of `stats.ztest` (`test = "z"`)
  or `stats.ttest` (`test = "t"`), with `type = "equivalence"` and the
  margin `margin`, oriented so that large values support equivalence,
  computed on the log outcome when `log.scale = TRUE`,
- `run.fun`: a function running `mamss` for a given case, hypothesis,
  design and test.

``` r
library(MAMSS)

# settings
# lrstat designs (hard-coded from the output of getDesignMeanDiffEquiv and getDesignMeanRatioEquiv above)
lim.lrstat  = c(3.74955183720612, 2.53994206943562, 2.01606964515472, 1.72017745535197)
des.md      = list(byStageResults = data.frame(numberOfSubjects = c(32, 64, 96, 128), efficacyBounds = lim.lrstat))
des.mr      = list(byStageResults = data.frame(numberOfSubjects = c(26, 52, 78, 104), efficacyBounds = lim.lrstat))
des_case    = list(diff = des.md, ratio = des.mr) # design per case
margin_case = c(diff = 1.3, ratio = log(1.25))    # equivalence margin per case (log scale for the ratio)

# distribution parameters per case (C, then T compared to C), one row of coef.mu per hypothesis
par_case = list(diff  = list(var = rNO, coef.mu = rbind(H1 = c(0, 0), lower = c(0, -1.3), upper = c(0, 1.3)),
                             coef.sigma = log(2.2)),
                ratio = list(var = rLOGNO, coef.mu = rbind(H1 = c(0, 0), lower = c(0, log(0.8)), upper = c(0, log(1.25))),
                             coef.sigma = log(sqrt(log(1+0.35^2)))))
stats.equiv.fun = function(data, outcome, group, test, sigma = NULL, margin, log.scale = FALSE, look = 1){
    if(log.scale){data[,outcome] = log(data[,outcome])}
    if(test=="z"){
        stats.ztest(data, outcome, group, sigma = sigma, type = "equivalence", margin = margin, look = look)
    }else{
        stats.ttest(data, outcome, group, type = "equivalence", margin = margin, look = look)
    }
}
run.fun = function(par, hyp, des, test, margin, log.scale){
    n.k = des$byStageResults$numberOfSubjects/2
    mamss(model           = list(y ~ group),
          var             = list(y = par$var, group = alloc.fixed),
          coef.mu         = par$coef.mu[hyp,],
          coef.sigma      = par$coef.sigma,
          which           = 2,
          R               = 10000,
          n.kj            = rbind(C = n.k, T = n.k),
          stats           = stats.equiv.fun,
          stats.control   = list(test = test, sigma = exp(par$coef.sigma), margin = margin, log.scale = log.scale),
          eff.arm         = eff.arm.simple,
          eff.arm.control = list(lim = des$byStageResults$efficacyBounds),
          fut.arm         = fut.arm.nostop,
          H0              = FALSE)
}
```

Thus, for case 1 (`par_case$diff`) for example, we have:

- `var = rNO`: normal outcome,
- `coef.mu`: mean 0 in C and difference T-C (identity link), with one
  row per hypothesis: 0 under $H_{1}$, and -1.3 and 1.3 at the margins,
- `coef.sigma = log(2.2)`: standard deviation of 2.2 in both arms (log
  link), also given to the $z$-test (`exp(par$coef.sigma)`).

For case 2, `rLOGNO` has the mean and the standard deviation of the log
outcome as parameters (identity and log links), so that the coefficient
of T is the log ratio of means.

The operating characteristics of the designs are obtained with 10,000
trials per case, test and hypothesis, under $H_{1}$ (difference 0,
ratio 1) for the probabilities of stopping for equivalence at each look,
the power and the expected total sample size, and at both margins for
the type I error rates, as follows:

``` r
id.case = data.frame(case = rep(c("diff", "ratio"), each = 2), test = rep(c("z", "t"), 2))
res = NULL
for(cw in 1:nrow(id.case)){# cw=1
    casew = id.case$case[cw]
    resw  = list()
    for(hw in c("H1", "lower", "upper")){# hw="H1"
        simw       = run.fun(par_case[[casew]], hw, des_case[[casew]], id.case$test[cw], margin_case[casew], casew=="ratio")
        resw[[hw]] = list(look = sapply(1:4, function(jw){mean(simw$H1$decision$look[1,]==jw & simw$H1$decision$type[1,]==1)}),
                          ess  = mean(rowSums(simw$H1$sample$recruited)))
        }# end hw
    res = rbind(res, c(look = resw$H1$look, power = sum(resw$H1$look), alpha.lower = sum(resw$lower$look),
                       alpha.upper = sum(resw$upper$look), ess.H1 = resw$H1$ess))
    }# end cw
cbind(id.case, round(res, 4))
#    case test look1  look2  look3  look4  power alpha.lower alpha.upper   ess.H1
# 1  diff    z     0 0.0000 0.6193 0.2825 0.9018      0.0486      0.0456 108.1824
# 2  diff    t     0 0.0221 0.5944 0.2858 0.9023      0.0490      0.0492 107.5648
# 3 ratio    z     0 0.0000 0.6292 0.2822 0.9114      0.0455      0.0437  87.6408
# 4 ratio    t     0 0.0318 0.5927 0.2851 0.9096      0.0483      0.0494  86.9362
```

#### 3.2.3 Results

##### 3.2.3.1 Main operating characteristics

Difference in means (case 1): probability of stopping for equivalence at
each look and power under $H_{1}$, type I error rate at each margin, and
expected total sample size under $H_{1}$, with 10,000 trials:

| Method          | Look 1 | Look 2 | Look 3 | Look 4 |  Power | Type I error ($- m$) | Type I error ($m$) | E(N) H1 |
|:----------------|-------:|-------:|-------:|-------:|-------:|---------------------:|-------------------:|--------:|
| Target          |      – |      – |      – |      – |   0.90 |                 0.05 |               0.05 |       – |
| lrstat          | 0.0000 | 0.0002 | 0.6281 | 0.2741 | 0.9024 |               0.0500 |             0.0500 |   107.9 |
| mamss, $z$-test | 0.0000 | 0.0000 | 0.6193 | 0.2825 | 0.9018 |               0.0486 |             0.0456 |   108.2 |
| mamss, $t$-test | 0.0000 | 0.0221 | 0.5944 | 0.2858 | 0.9023 |               0.0490 |             0.0492 |   107.6 |

Ratio of means (case 2): probability of stopping for equivalence at each
look and power under $H_{1}$ (ratio 1), type I error rate at each margin
(ratios 0.8 and 1.25), and expected total sample size under $H_{1}$,
with 10,000 trials:

| Method          | Look 1 | Look 2 | Look 3 | Look 4 |  Power | Type I error (0.8) | Type I error (1.25) | E(N) H1 |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------------------:|--------------------:|--------:|
| Target          |      – |      – |      – |      – |   0.90 |               0.05 |                0.05 |       – |
| lrstat          | 0.0000 | 0.0002 | 0.6301 | 0.2729 | 0.9033 |             0.0500 |              0.0500 |    87.6 |
| mamss, $z$-test | 0.0000 | 0.0000 | 0.6292 | 0.2822 | 0.9114 |             0.0455 |              0.0437 |    87.6 |
| mamss, $t$-test | 0.0000 | 0.0318 | 0.5927 | 0.2851 | 0.9096 |             0.0483 |              0.0494 |    86.9 |

We can note that

- **Difference in means** (case 1): with a known standard deviation,
  `mamss` reproduces lrstat (type I error rates 0.049 and 0.046,
  slightly below 0.05). With the $t$-test, power and type I error rates
  are unchanged, but 2.2% of trials stop at look 2 (vs 0.02% for
  lrstat).
- **Ratio of means** (case 2): Power (0.911 $z$-test, 0.910 $t$-test) is
  slightly above lrstat’s 0.903 with seeds 1:10000 (0.901 for the
  $z$-test with seeds 10001:40000, i.e., seed fluctuation), type I error
  rates 0.044–0.049; as for the difference in means, the $t$-test stops
  earlier (3.2% at look 2 vs 0.02% for lrstat).

##### 3.2.3.2 Estimates at stopping

``` r
parw    = par_case$diff
n.k     = des.md$byStageResults$numberOfSubjects/2
sim.est = mamss(model           = list(y ~ group),
                var             = list(y = parw$var, group = alloc.fixed),
                coef.mu         = parw$coef.mu["H1",],
                coef.sigma      = parw$coef.sigma,
                which           = 2,
                R               = 10000,
                n.kj            = rbind(C = n.k, T = n.k),
                stats           = stats.equiv.fun,
                stats.control   = list(test = "z", sigma = 2.2, margin = 1.3, log.scale = FALSE),
                eff.arm         = eff.arm.simple,
                eff.arm.control = list(lim = des.md$byStageResults$efficacyBounds),
                fut.arm         = fut.arm.nostop,
                H0              = FALSE,
                extended        = 2)    # 2: gamlss estimates of the targets at stopping
plot(sim.est, which = 6, ask = FALSE)
```

![](figures/gsd-continuous-lrstat-estimates.png)

Equivalence is declared for estimates close to 0 on both sides, so that
the mean estimate (0.00) equals the true difference: the stopping rule,
symmetric in the difference, does not bias the estimate.

## References

Lu, Kaifeng. 2026. *lrstat: Power and Sample Size Calculation for
Non-Proportional Hazards and Beyond*.
<https://CRAN.R-project.org/package=lrstat>.

Wason, James M. S. 2015. “OptGS: An R Package for Finding Near-Optimal
Group-Sequential Designs.” *Journal of Statistical Software* 66 (2):
1–13. <https://doi.org/10.18637/jss.v066.i02>.

Whitehead, John, Elsa Valdés-Márquez, and Anna Lissmats. 2009. “A Simple
Two-Stage Design for Quantitative Responses with Application to a Study
in Diabetic Neuropathic Pain.” *Pharmaceutical Statistics* 8 (2):
125–35.
