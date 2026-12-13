# Two-Arm Multi-Stage: Binary endpoints \[S+E\]

## 1 Context

We consider group sequential trials with:

- **outcome**: binary, with response probabilities $p_{C}$ and $p_{T}$,
- **design**: one experimental arm (T) compared with a control arm (C),
  and $J$ analyses (looks).

This tutorial evaluates with `mamss` the operating characteristics of
three published designs, which differ by their decision rule:

- **gsDesign** (Anderson 2026): the trial stops for efficacy at look $j$
  when the binomial statistic $Z_{j}$ exceeds the efficacy limit
  $e_{j}$, obtained by $\alpha$-spending; there is no futility stop. The
  stopping probabilities rely on a normal approximation of $Z_{j}$,
- **curtailment** (Law 2023): with $S_{j}$ the number of responses on T
  plus the number of non-responses on C at look $j$, the trial stops for
  efficacy (go) when $S_{j} \geq s_{j}$ and for futility (no go) when
  $S_{j} \leq f_{j}$. The operating characteristics are computed
  exactly,
- **lrstat** (Lu 2026): equivalence, with $\theta$ the difference
  between T and C and the margins $( - m,m)$, i.e.,
  $H_{0}:\theta \leq - m$ or $\theta \geq m$ against
  $H_{1}: - m < \theta < m$, tested by two one-sided tests (TOST) at
  level $\alpha$ each. The trial stops for equivalence at look $j$ when
  $Z_{j} = \min\{\left( {\widehat{\theta}}_{j} + m \right)/\text{se}_{j},\left( m - {\widehat{\theta}}_{j} \right)/\text{se}_{j}\}$
  exceeds the efficacy limit $e_{j}$, obtained by $\alpha$-spending;
  there is no futility stop. The operating characteristics rely on a
  normal approximation of the statistic with a known variance.

## 2 gsDesign R package

### 2.1 Design

For a setting considering, as in the gsDesign vignette *Integer sample
size and event counts*,

- **groups**: a control arm (C) and an experimental arm (T) with
  response probabilities $p_{C} = 0.2$ and $p_{T} = 0.1$ (a smaller rate
  favouring T), and a 2:1 randomisation (T:C),
- **type I error rate**: a one-sided $\alpha = 0.025$,
- **looks**: at 50%, 75% and 100% of the sample size, with an efficacy
  limit only (Lan-DeMets O’Brien-Fleming spending),
- **power**: a probability of 0.8 of stopping for efficacy at one of the
  looks when $p_{T} = 0.1$ (normal approximation),

the sample sizes and efficacy limits $e_{j}$ can be obtained with
**gsDesign** as follows:

``` r
library(gsDesign)
n.fix     = nBinomial(p1 = 0.2, p2 = 0.1, alpha = 0.025, beta = 0.2, ratio = 2)
x.gsd     = gsDesign(alpha = 0.025, beta = 0.2, n.fix = n.fix, test.type = 1, sfu = sfLDOF, timing = c(0.5, 0.75))
x.integer = toInteger(x.gsd, ratio = 2)
x.integer$n.I
# [1] 219 329 441
x.integer$upper$bound
# [1] 2.974067 2.366106 2.012987
# probability of crossing the efficacy limit at each look under H0 (first column) and H1 (second column)
round(x.integer$upper$prob, 4)
#        [,1]   [,2]
# [1,] 0.0015 0.1649
# [2,] 0.0080 0.3726
# [3,] 0.0155 0.2650
round(colSums(x.integer$upper$prob), 4)
# [1] 0.0250 0.8025
```

*Output obtained with gsDesign 3.11.0; the design values used below are
hard-coded, so that the results do not depend on later versions of
gsDesign.*

The design has looks at 219, 329 and 441 participants in total (one
third on C, two thirds on T), with efficacy limits
$e = (2.974,2.366,2.013)$.

### 2.2 Simulation

#### 2.2.1 Cases

To assess the operating characteristics of the design defined above, we
consider one data-generating case, the design assumptions: a binary
outcome with response probabilities of 0.2 in C and 0.1 in T under
$H_{1}$, and of 0.2 in both arms under $H_{0}$, tested with the binomial
statistic of gsDesign.

The following Figure displays the response probabilities per group under
$H_{1}$:

![](gsd-binary_files/figure-html/unnamed-chunk-2-1.png)

#### 2.2.2 Code

The following code defines:

- `par_case`: the distribution parameters of the case,
- `stats.gsbin.fun`: the binomial $Z$ statistic of gsDesign
  (`testBinomial`), with C as first group, so that positive values
  favour T,
- `oc.fun`: the probabilities of stopping for efficacy and for futility
  at each look, and the expected total sample size,
- `run.fun`: a function running `mamss` for a given case.

``` r
library(MAMSS)

# settings
n.j = c(219, 329, 441)          # total sample size at each look (T:C = 2:1)
lim = c(2.97406711360846, 2.36610596920737, 2.01298655574436)    # efficacy limits (x.integer$upper$bound)

# distribution parameters (C, then T compared to C)
par_case = list(binomial = list(var = rBI, coef.mu = c(qlogis(0.2), qlogis(0.1)-qlogis(0.2))))
stats.gsbin.fun = function(data, outcome, group){
    s.k = tapply(data[,outcome], data[,group], sum)
    n.k = tapply(data[,outcome], data[,group], length)
    testBinomial(x1 = s.k[1], n1 = n.k[1], x2 = s.k[2], n2 = n.k[2])
}
oc.fun = function(sim, hyp){
    d = sim[[hyp]]$decision
    J = nrow(sim$look)
    list(efficacy = sapply(1:J, function(jw){mean(d$look[1,]==jw & d$type[1,]==1)}),
         futility = sapply(1:J, function(jw){mean(d$look[1,]==jw & d$type[1,]==2)}),
         ess      = mean(rowSums(sim[[hyp]]$sample$recruited)))
}
run.fun = function(par){
    mamss(model           = y ~ group,
          var             = list(y = par$var, group = alloc.fixed),
          coef.mu         = par$coef.mu,
          which           = 2,
          R               = 10000,
          n.kj            = rbind(C = n.j/3, T = 2*n.j/3),
          stats           = stats.gsbin.fun,
          eff.arm         = eff.arm.simple,
          eff.arm.control = list(lim = lim),
          fut.arm         = fut.arm.nostop,
          H0              = TRUE)
}
```

Thus, for the case (`par_case$binomial`), we have:

- `var = rBI`: binary outcome (logit link),
- `coef.mu = c(qlogis(0.2), qlogis(0.1)-qlogis(0.2))`: logit of the
  response probability of C (0.2), and log odds ratio of T (0.1)
  compared to C, `mamss` setting the log odds ratio to 0 under $H_{0}$
  (`H0 = TRUE`),
- no `coef.sigma`: the binomial distribution has no dispersion
  parameter.

The operating characteristics of the design (219, 329 and 441
participants) are obtained with 10,000 trials, under $H_{1}$ for the
power and under $H_{0}$ for the type I error rate, as follows:

``` r
id.case = data.frame(case = "binomial", test = "binomial")
res = NULL
for(cw in 1:nrow(id.case)){# cw=1
    simw = run.fun(par_case[[id.case$case[cw]]])
    h1   = oc.fun(simw, "H1")
    h0   = oc.fun(simw, "H0")
    res  = rbind(res, c(eff.H1 = h1$efficacy, power = sum(h1$efficacy), eff.H0 = h0$efficacy, alpha = sum(h0$efficacy)))
    }# end cw
cbind(id.case, round(res, 4))
#       case     test eff.H11 eff.H12 eff.H13  power eff.H01 eff.H02 eff.H03
# 1 binomial binomial  0.1953  0.3661  0.2504 0.8118  0.0025  0.0068  0.0165
#    alpha
# 1 0.0258
```

#### 2.2.3 Results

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

Probability of stopping for efficacy at each look and power under
$H_{1}$, and at each look and type I error rate under $H_{0}$ (nominal
values: power 0.8, $\alpha = 0.025$), with 10,000 trials:

| Method                          | Look 1 (H1) | Look 2 (H1) | Look 3 (H1) |  Power | Look 1 (H0) | Look 2 (H0) | Look 3 (H0) | Type I error |
|:--------------------------------|------------:|------------:|------------:|-------:|------------:|------------:|------------:|-------------:|
| Target                          |           – |           – |           – |   0.80 |           – |           – |           – |        0.025 |
| gsDesign (normal approximation) |      0.1649 |      0.3726 |      0.2650 | 0.8025 |      0.0015 |      0.0080 |      0.0155 |       0.0250 |
| mamss                           |      0.1953 |      0.3661 |      0.2504 | 0.8118 |      0.0025 |      0.0068 |      0.0165 |       0.0258 |

We can note that

- **Type I error rate**: it agrees with gsDesign (0.026 vs 0.025).
- **Power**: it is slightly above that of gsDesign (0.812 vs 0.803).
- **First look**: the efficacy stopping probability under $H_{1}$ is
  larger (0.195 vs 0.165), as the binomial statistic is not yet close to
  normal.

## 3 curtailment R package

### 3.1 Design

For a setting considering, as in the example of the help page of
`twoarmDesign`,

- **groups**: a control arm (C) and an experimental arm (T) with
  response probabilities $p_{C} = 0.1$ and $p_{T} = 0.4$, and a 1:1
  randomisation,
- **type I error rate**: a one-sided $\alpha$ of at most 0.1,
- **looks**: after every block of 8 participants (4 per arm), with at
  most 20 to 24 participants per arm,
- **power**: a probability of at least 0.8 of stopping for efficacy (go)
  when $p_{T} = 0.4$ (exact binomial computation),

the limits $s_{j}$ (`success`) and $f_{j}$ (`fail`) can be obtained with
**curtailment** as follows, `drawDiagram` returning the limits at each
look, `m` being the total number of participants:

``` r
library(curtailment)
des = twoarmDesign(nmin.arm = 20, nmax.arm = 24, block.size = 8, pc = 0.1, pt = 0.4, alpha = 0.1, power = 0.8,
                   maxthetaF = 0.4, minthetaE = 0.7, max.combns = 1e4)
des$all.des
#     n.arm r block      alpha     power    EssH0      Ess    thetaF    thetaE  n
# 436    20 3     8 0.06684044 0.8529684 23.95394 19.25384 0.2295628 0.9251885 40
#     stage eff.minstop
# 436     5           8
bounds = drawDiagram(des, print.row = 1)$bounds.mat
bounds
#    m success fail
# 1  8       6    2
# 2 16      11    7
# 3 24      16   12
# 4 32      20   17
# 5 40      24   23
```

*Output obtained with curtailment 0.2.6; the design values used below
are hard-coded, so that the results do not depend on later versions of
curtailment.*

The design has at most 20 participants per arm (40 in total), with five
looks after 8, 16, 24, 32 and 40 participants, efficacy limits
$s = (6,11,16,20,24)$ and futility limits $f = (2,7,12,17,23)$.

### 3.2 Simulation

#### 3.2.1 Cases

To assess the operating characteristics of the design defined above, we
consider one data-generating case, the design assumptions: a binary
outcome with response probabilities of 0.1 in C and 0.4 in T under
$H_{1}$, and of 0.1 in both arms under $H_{0}$, with the statistic
$S_{j}$.

The following Figure displays the response probabilities per group under
$H_{1}$:

![](gsd-binary_files/figure-html/unnamed-chunk-6-1.png)

#### 3.2.2 Code

The function `oc.fun` of the gsDesign section is reused. The following
code defines:

- `par_case`: the distribution parameters of the case,
- `stats.curtail.fun`: the statistic $S_{j}$, the number of responses on
  T plus the number of non-responses on C,
- `run.fun`: a function running `mamss` for a given case (redefined,
  with the futility rule). As `eff.arm.simple` and `fut.arm.simple` use
  strict inequalities (`>` and `<`), the integer limits are shifted by
  0.5:
  $\left. S_{j} \geq s_{j}\Leftrightarrow S_{j} > s_{j} - 0.5 \right.$
  and
  $\left. S_{j} \leq f_{j}\Leftrightarrow S_{j} < f_{j} + 0.5 \right.$.

``` r
# settings
m       = c(8, 16, 24, 32, 40)    # total sample size at each look (T:C = 1:1)
success = c(6, 11, 16, 20, 24)    # efficacy (go) limits of S
fail    = c(2, 7, 12, 17, 23)     # futility (no go) limits of S

# distribution parameters (C, then T compared to C)
par_case = list(binomial = list(var = rBI, coef.mu = c(qlogis(0.1), qlogis(0.4)-qlogis(0.1))))
stats.curtail.fun = function(data, outcome, group){
    s.k = tapply(data[,outcome], data[,group], sum)
    n.k = tapply(data[,outcome], data[,group], length)
    s.k[2]+(n.k[1]-s.k[1])
}
run.fun = function(par){
    mamss(model           = y ~ group,
          var             = list(y = par$var, group = alloc.fixed),
          coef.mu         = par$coef.mu,
          which           = 2,
          R               = 10000,
          n.kj            = rbind(C = m/2, T = m/2),
          stats           = stats.curtail.fun,
          eff.arm         = eff.arm.simple,
          eff.arm.control = list(lim = success-0.5),
          fut.arm         = fut.arm.simple,
          fut.arm.control = list(lim = fail+0.5),
          H0              = TRUE)
}
```

Thus, for the case (`par_case$binomial`), we have:

- `var = rBI`: binary outcome (logit link),
- `coef.mu = c(qlogis(0.1), qlogis(0.4)-qlogis(0.1))`: logit of the
  response probability of C (0.1), and log odds ratio of T (0.4)
  compared to C, set to 0 under $H_{0}$ (`H0 = TRUE`),
- no `coef.sigma`: the binomial distribution has no dispersion
  parameter.

The operating characteristics of the design (at most 40 participants)
are obtained with 10,000 trials, under $H_{1}$ for the power and under
$H_{0}$ for the type I error rate, as follows:

``` r
id.case = data.frame(case = "binomial", test = "S")
res = NULL
for(cw in 1:nrow(id.case)){# cw=1
    simw = run.fun(par_case[[id.case$case[cw]]])
    h1   = oc.fun(simw, "H1")
    h0   = oc.fun(simw, "H0")
    res  = rbind(res, c(power = sum(h1$efficacy), alpha = sum(h0$efficacy), ess.H1 = h1$ess, ess.H0 = h0$ess))
    }# end cw
cbind(id.case, round(res, 4))
#       case test  power  alpha  ess.H1  ess.H0
# 1 binomial    S 0.8515 0.0675 19.1344 23.9048
```

#### 3.2.3 Results

Power, type I error rate and expected total sample size (over both arms,
as `Ess` and `EssH0` of curtailment) under $H_{1}$ and $H_{0}$ (nominal
values: power 0.8, $\alpha = 0.1$), with 10,000 trials:

| Method              |  Power | Type I error | E(N) H1 | E(N) H0 |
|:--------------------|-------:|-------------:|--------:|--------:|
| Target              |   0.80 |       ≤ 0.10 |       – |       – |
| curtailment (exact) | 0.8530 |       0.0668 |   19.25 |   23.95 |
| mamss               | 0.8515 |       0.0675 |   19.13 |   23.90 |

We can note that

- **Design assumptions**: `mamss` reproduces the exact operating
  characteristics of the curtailed design within Monte Carlo error.

## 4 equivalence (lrstat R package)

### 4.1 Design

For a setting considering, as in the equivalence example of
`getDesignRiskDiffEquiv` in the lrstat reference manual (difference in
proportions),

- **groups**: a control arm (C) and an experimental arm (T) with
  response probabilities of 0.12 in both arms, and a 1:1 randomisation,
- **margins**: equivalence margins of $\pm 0.1$ for the difference in
  proportions $\theta = p_{T} - p_{C}$,
- **type I error rate**: $\alpha = 0.05$ for each one-sided test,
- **looks**: three looks with O’Brien-Fleming type $\alpha$-spending,
- **power**: a probability of 0.8 of declaring equivalence at one of the
  looks when both response probabilities are 0.12 (normal approximation,
  with the variance of the risk difference under the assumed
  probabilities),

the sample sizes and efficacy limits $e_{j}$ can be obtained with
**lrstat** as follows:

``` r
library(lrstat)
des.rd = getDesignRiskDiffEquiv(beta = 0.2, n = NA, riskDiffLower = -0.1, riskDiffUpper = 0.1,
                                pi1 = 0.12, pi2 = 0.12, kMax = 3, alpha = 0.05, typeAlphaSpending = "sfOF")
des.rd$byStageResults[, c("numberOfSubjects", "efficacyBounds", "rejectPerStage")]
#   numberOfSubjects efficacyBounds rejectPerStage
# 1              123       3.200102      0.0000000
# 2              246       2.140815      0.2166125
# 3              369       1.694812      0.5840599
des.rd$overallResults[, c("overallReject", "attainedAlphaH10", "attainedAlphaH20", "expectedNumberOfSubjectsH1")]
#   overallReject attainedAlphaH10 attainedAlphaH20 expectedNumberOfSubjectsH1
# 1     0.8006725       0.04998856       0.04998856                   342.3567
```

*Output obtained with lrstat 0.3.4; the design values used below are
hard-coded, so that the results do not depend on later versions of
lrstat.*

The design has looks at 123, 246 and 369 participants in total, i.e.,
61.5, 123 and 184.5 per arm, rounded up to 62, 123 and 185, with
efficacy limits $e = (3.200,2.141,1.695)$.

### 4.2 Simulation

#### 4.2.1 Cases

To assess the operating characteristics of the design defined above, we
consider one data-generating case, the design assumptions: a binary
outcome with a response probability of 0.12 in C and, in T, of 0.12
under $H_{1}$ and of 0.02 and 0.22 at the margins $- m$ and $m$ under
$H_{0}$, tested with two TOST statistics:

1.  **score**: the score statistic of lrstat (`zstatRiskDiff`),
2.  **Wald**: the unpooled Wald statistic.

The following Figure displays the response probabilities per group:

![](gsd-binary_files/figure-html/unnamed-chunk-10-1.png)

#### 4.2.2 Code

The function `oc.fun` of the gsDesign section is reused. The following
code defines:

- `par_case`: the distribution parameters of the case, with one row of
  `coef.mu` per configuration (H1, $- m$ and $m$),
- `stats.rd.score`: the TOST score statistic of lrstat
  (`zstatRiskDiff`),
- `stats.rd.wald`: the TOST unpooled Wald statistic,
- `run.fun`: a function running `mamss` for a given case, configuration
  and statistic (redefined).

``` r
# settings
n.k = c(62, 123, 185)                         # sample size per arm at each look (rounded up)
lim = c(3.20010197162684, 2.14081515769354, 1.69481199012319)    # efficacy limits (des.rd$byStageResults$efficacyBounds)

# distribution parameters (C, then T compared to C), one row of coef.mu per configuration (H1, then T at the margins)
par_case = list(binomial = list(var = rBI, coef.mu = rbind(H1   = c(qlogis(0.12), 0),
                                                           "-m" = c(qlogis(0.12), qlogis(0.02)-qlogis(0.12)),
                                                           m    = c(qlogis(0.12), qlogis(0.22)-qlogis(0.12)))))
stats.rd.score = function(data, outcome, group, lower, upper){
    y = tapply(data[,outcome], data[,group], sum)
    n = tapply(data[,outcome], data[,group], length)
    min(zstatRiskDiff(n[2], y[2], n[1], y[1], lower), -zstatRiskDiff(n[2], y[2], n[1], y[1], upper))
}
stats.rd.wald = function(data, outcome, group, lower, upper){
    p  = tapply(data[,outcome], data[,group], mean)
    n  = tapply(data[,outcome], data[,group], length)
    d  = p[2]-p[1]
    se = sqrt(p[2]*(1-p[2])/n[2]+p[1]*(1-p[1])/n[1])
    z  = min((d-lower)/se, (upper-d)/se)
    if(!is.finite(z)){z = 0}
    z
}
run.fun = function(par, hyp, test){
    mamss(model           = list(y ~ group),
          var             = list(y = par$var, group = alloc.fixed),
          coef.mu         = par$coef.mu[hyp,],
          which           = 2,
          R               = 10000,
          n.kj            = rbind(C = n.k, T = n.k),
          stats           = list(score = stats.rd.score, wald = stats.rd.wald)[[test]],
          stats.control   = list(lower = -0.1, upper = 0.1),
          eff.arm         = eff.arm.simple,
          eff.arm.control = list(lim = lim),
          fut.arm         = fut.arm.nostop,
          H0              = FALSE)
}
```

Thus, for the case (`par_case$binomial`), we have:

- `var = rBI`: binary outcome (logit link),
- `coef.mu`: logit of the response probability of C (0.12), and log odds
  ratio of T compared to C, with one row per configuration: 0 under
  $H_{1}$ (0.12 in T), and `qlogis(0.02)-qlogis(0.12)` and
  `qlogis(0.22)-qlogis(0.12)` at the margins (0.02 and 0.22 in T),
- no `coef.sigma`: the binomial distribution has no dispersion
  parameter.

Each configuration being given by `coef.mu`, `mamss` is run with
`H0 = FALSE`, the stopping probabilities being read in `$H1`. The
operating characteristics of the design (at most 185 participants per
arm) are obtained with 10,000 trials per statistic and configuration,
under $H_{1}$ for the power and at the margins for the type I error
rates, as follows:

``` r
id.case = data.frame(case = "binomial", test = c("score", "wald"))
res = NULL
for(cw in 1:nrow(id.case)){# cw=1
    parw = par_case[[id.case$case[cw]]]
    ocw  = list()
    for(hw in rownames(parw$coef.mu)){# hw="H1"
        ocw[[hw]] = oc.fun(run.fun(parw, hw, id.case$test[cw]), "H1")
        }# end hw
    res = rbind(res, c(eff = ocw$H1$efficacy, power = sum(ocw$H1$efficacy),
                       alpha.lower = sum(ocw[["-m"]]$efficacy), alpha.upper = sum(ocw$m$efficacy), ess = ocw$H1$ess))
    }# end cw
cbind(id.case, round(res, 4))
#       case  test eff1   eff2   eff3  power alpha.lower alpha.upper      ess
# 1 binomial score    0 0.1783 0.6120 0.7903      0.0412      0.0430 347.8908
# 2 binomial  wald    0 0.2224 0.5817 0.8041      0.0640      0.0466 342.4224
```

#### 4.2.3 Results

Probability of stopping for equivalence at each look and power under
$H_{1}$ (response probabilities of 0.12 in both arms), type I error rate
at each margin (response probabilities of 0.02 and 0.22 in T), and
expected total sample size under $H_{1}$ (nominal values: power 0.8,
$\alpha = 0.05$ for each one-sided test), with 10,000 trials per
statistic:

| Method       | Look 1 | Look 2 | Look 3 |  Power | Type I error ($- m$) | Type I error ($m$) | E(N) H1 |
|:-------------|-------:|-------:|-------:|-------:|---------------------:|-------------------:|--------:|
| Target       |      – |      – |      – |   0.80 |                 0.05 |               0.05 |       – |
| lrstat       | 0.0000 | 0.2166 | 0.5841 | 0.8007 |               0.0500 |             0.0500 |   342.4 |
| mamss, score | 0.0000 | 0.1783 | 0.6120 | 0.7903 |               0.0412 |             0.0430 |   347.9 |
| mamss, Wald  | 0.0000 | 0.2224 | 0.5817 | 0.8041 |               0.0640 |             0.0466 |   342.4 |

We can note that

- **Score statistic** (lrstat): the TOST is conservative (type I error
  rates of 0.041 and 0.043) and its power is 0.790.
- **Wald statistic**: its power (0.804) agrees with lrstat, but its type
  I error rate at the lower margin is inflated (0.064), reflecting a
  problem of variance estimation when a proportion is close to 0.

## References

Anderson, Keaven. 2026. *gsDesign: Group Sequential Design*.
<https://CRAN.R-project.org/package=gsDesign>.

Law, Martin. 2023. *curtailment: Finds Binary Outcome Designs Using
Stochastic Curtailment*.
<https://CRAN.R-project.org/package=curtailment>.

Lu, Kaifeng. 2026. *lrstat: Power and Sample Size Calculation for
Non-Proportional Hazards and Beyond*.
<https://CRAN.R-project.org/package=lrstat>.
