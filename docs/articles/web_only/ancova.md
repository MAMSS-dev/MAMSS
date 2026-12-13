# ANCOVA \[S\]

## 1 Context

This example is motivated by the EMPACT trial - a phase IIb randomised
controlled clinical trial exploring the efficacy and safety of
psilocybin-assisted psychotherapy (PAP) in the treatment of people
diagnosed with treatment resistant major depressive disorder.

EMPACT compares the average reversed ‘Hamilton Depression Rating Scale’
scores (R-HAM-D; where large R-HAM-D correspond to better outcome) one
month after the last PAP session for patients allocated to an
experimental group compared with the control group.

We revisit EMPACT with a multi-arm multi-stage (MAMS) design with
simultaneous stopping rules, analysed by an ANCOVA model on the baseline
R-HAM-D score, which reduces the required sample size by a factor
$\left( 1 - \rho^{2} \right)$, $\rho$ being the correlation between the
baseline and one-month R-HAM-D scores (Zhang et al. 2014). The setting
is as follows:

- **outcome**: R-HAM-D score at one month, normal given the treatment
  group, with a standard deviation $\sigma_{y}$ common to all groups,
  analysed with or without adjustment for the baseline R-HAM-D score,
- **design**: $K$ experimental arms compared to a shared control arm
  (superiority; experimental arms are not compared to one another) at
  $J$ stages, with equal allocation and equal numbers of participants
  per stage,
- **efficacy rule**: the trial stops for efficacy at stage $j$ as soon
  as one experimental arm $k$ has a test statistic $Z_{kj}$ larger than
  the upper bound $u_{j}$ (`eff.arm.simple` with
  `eff.arm.control = list(lim = u)` and `eff.trial.any`),
- **futility rule**: an experimental arm $k$ is stopped for futility at
  stage $j$ when $Z_{kj}$ is lower than the lower bound $l_{j}$, and the
  trial stops for futility when all experimental arms have been stopped
  for futility (`fut.arm.simple` with `fut.arm.control = list(lim = l)`
  and `fut.trial.all`).

## 2 Design

For a setting considering

- **groups**: an active control group (Ctrl) and three groups treated
  with different psilocybin doses (D1, D2 and D3), with means
  respectively equal to 5, 10, 6 and 6 (an effect of 5 in D1 and of 1 in
  D2 and D3, the least favourable configuration),
- **standard deviation**: 7 in all groups,
- **stages**: 3 stages, with equal allocation and equal numbers of
  participants per stage,
- **FWER**: a one-sided FWER of 0.05 under the global null hypothesis,
- **power**: a probability of 0.8 of declaring D1 effective with the
  best test statistic when D1 has an effect of 5 and D2 and D3 an effect
  of 1 (as in `mams`),

the bounds $u_{j}$ and $l_{j}$ and the sample size per arm and stage can
be obtained with the function `mams` of the **MAMS** package (Jaki,
Pallmann, and Magirr 2019), with O’Brien-Fleming upper bounds and fixed
lower bounds of 0 (default values), as follows:

``` r
library(MAMS)
set.seed(1)
fit.mams = mams(K = 3, J = 3, r = 1:3, r0 = 1:3, alpha = 0.05, power = 0.8,
                delta = 5, delta0 = 1, sd = 7, method = "simultaneous")
fit.mams
# Design parameters for a 3 stage trial with 3 treatments:
#
#                                             Stage 1 Stage 2 Stage 3
# Cumulative sample size per stage (control):      12      24      36
# Cumulative sample size per stage (active):       12      24      36
#
# Maximum total sample size:  144
#
#              Stage 1 Stage 2 Stage 3
# Upper bound:   3.613   2.555   2.086
# Lower bound:   0.000   0.000   2.086
#
#
# Simulated error rates based on 50000 simulations:
#
# Prop. rejecting at least 1 hypothesis:               0.820
# Prop. rejecting first hypothesis (Z_1>Z_2,...,Z_K)   0.807
# Prop. rejecting hypothesis 1:                        0.813
# Expected sample size:                              101.869
```

*Output obtained with MAMS 3.0.3; the design values used below are
hard-coded, so that the results do not depend on later versions of
MAMS.*

The design has upper bounds $u = (3.613,2.555,2.086)$, lower bounds
$l = (0,0,2.086)$ and 12 participants per arm and stage (at most 144 in
total). With `stats.ztest` (`sigma = 7`), `mamss` reproduces
`summary(fit.mams)` (power 0.805 vs 0.807, E(N) 101.7 vs 101.9).

## 3 Simulation

### 3.1 Cases

To assess the operating characteristics of the design defined above, we
consider three data-generating cases, with means 5, 10, 6 and 6 in Ctrl,
D1, D2 and D3 under H1 (5 in all groups under H0) and a standard
deviation of the one-month R-HAM-D score given the group of
$\sigma_{y} = 7$ in all cases. For the $i$th participant, the assumed
model is

$$y_{i} = \beta_{0} + \beta_{1}\iota\left( x_{i1} = \prime D1\prime \right) + \beta_{2}\iota\left( x_{i1} = \prime D2\prime \right) + \beta_{3}\iota\left( x_{i1} = \prime D3\prime \right) + \beta_{4}x_{i2} + \epsilon_{i},$$

where $x_{i1}$ is the treatment group (Ctrl being the reference group),
$x_{i2}$ the centered baseline R-HAM-D score with standard deviation
$\sigma_{x_{2}}$, $\iota(.)$ the indicator function and
$\epsilon_{i} \sim N\left( 0,\sigma_{\epsilon}^{2} \right)$, so that
$\left\lbrack \beta_{0},\beta_{1},\beta_{2},\beta_{3} \right\rbrack^{T} = \lbrack 5,5,1,1\rbrack^{T}$
under H1. With $\rho$ the correlation between the baseline and one-month
scores given the group, to hold $\sigma_{y} = 7$ fixed as $\rho$ varies,
$\beta_{4} = \rho\,\sigma_{y}/\sigma_{x_{2}}$ and
$\sigma_{\epsilon} = \sqrt{\sigma_{y}^{2} - \beta_{4}^{2}\sigma_{x_{2}}^{2}}$.
The cases are:

1.  **no adjustment**: no baseline score
    ($\sigma_{\epsilon} = \sigma_{y} = 7$), with the test statistics of
    a linear model on the group,
2.  **baseline, $\rho = 0$**: a baseline score with
    $\sigma_{x_{2}} = 3.5$ unrelated to the outcome ($\beta_{4} = 0$,
    $\sigma_{\epsilon} = 7$), with the test statistics of the ANCOVA
    model on the group and baseline score; a very unlikely case showing
    the drop in power induced by adding a predictor unrelated to the
    response,
3.  **baseline, $\rho = 0.6$** (a value mentioned in the EMPACT
    protocol): $\sigma_{x_{2}} = 3.5$,
    $\beta_{4} = 0.6 \times 7/3.5 = 1.2$ and
    $\sigma_{\epsilon} = \sqrt{7^{2} - 1.2^{2} \times 3.5^{2}} = 5.6$,
    with the test statistics of the ANCOVA model.

The following Figure displays the densities of the one-month score per
group under H1, the same in the three cases (D1: solid line; D2 and D3:
dashed line; control: dotted line):

![](ancova_files/figure-html/unnamed-chunk-2-1.png)

### 3.2 Code

The following code defines:

- `par_case`: the model, variables and distribution parameters of each
  case,
- `stats.lm.fun`: a function returning, for each experimental arm, the t
  value of its coefficient in a linear model fitted to the `data` of the
  look of interest, with the treatment group as factor and, optionally,
  the covariates indicated in `covariate` (`data`, `outcome` and `group`
  are *ingredients* described in the [Ingredients
  section](https://mamss-dev.github.io/MAMSS/articles/web_only/ingredients.md),
  and `covariate` is specified in `stats.control`),
- `run.fun`: a function running `mamss` for a given case and test (`lm`:
  group only; `ancova`: group and baseline score).

``` r
library(MAMSS)

# settings
n.kj = matrix(c(12, 24, 36), nrow = 4, ncol = 3, byrow = TRUE,
              dimnames = list(c("Ctrl", "D1", "D2", "D3"), NULL))  # cumulative sample sizes per arm and stage
u    = c(3.612644, 2.554525, 2.085761)                              # upper (efficacy) bounds
l    = c(0, 0, 2.085761)                                            # lower (futility) bounds

# distribution parameters per case under H1 (Ctrl, then D1, D2 and D3 compared to Ctrl, then baseline)
par_case = list(none  = list(model       = y ~ group,
                             var         = list(y = rNO, group = alloc.fixed),
                             var.control = NULL,
                             coef.mu     = c(5, 5, 1, 1),
                             coef.sigma  = log(7)),
                rho0  = list(model       = y ~ group + baseline,
                             var         = list(y = rNO, group = alloc.fixed, baseline = rNO),
                             var.control = list(baseline = list(mu = 0, sigma = 3.5)),
                             coef.mu     = c(5, 5, 1, 1, 0),
                             coef.sigma  = log(7)),
                rho06 = list(model       = y ~ group + baseline,
                             var         = list(y = rNO, group = alloc.fixed, baseline = rNO),
                             var.control = list(baseline = list(mu = 0, sigma = 3.5)),
                             coef.mu     = c(5, 5, 1, 1, 1.2),
                             coef.sigma  = log(5.6)))
stats.lm.fun = function(data, outcome, group, covariate = NULL){
    fitw = lm(reformulate(c(group, covariate), response = outcome), data = data)
    summary(fitw)$coefficients[paste0(group, levels(data[,group])[-1]), "t value"]
}
run.fun = function(par, test){
    mamss(model           = par$model,
          var             = par$var,
          var.control     = par$var.control,
          coef.mu         = par$coef.mu,
          coef.sigma      = par$coef.sigma,
          which           = 2:4,
          R               = 10000,
          n.kj            = n.kj,
          stats           = stats.lm.fun,
          stats.control   = if(test=="ancova"){list(covariate = "baseline")}else{NULL},
          eff.arm         = eff.arm.simple,
          eff.arm.control = list(lim = u),
          eff.trial       = eff.trial.any,
          fut.arm         = fut.arm.simple,
          fut.arm.control = list(lim = l),
          fut.trial       = fut.trial.all,
          H0              = TRUE)
}
```

Thus, for case 3 (`par_case$rho06`) for example, we have:

- `var = list(y = rNO, group = alloc.fixed, baseline = rNO)` and
  `var.control`: normal outcome, fixed allocation, and a normal baseline
  score with mean 0 and standard deviation 3.5,
- `coef.mu = c(5, 5, 1, 1, 1.2)`: mean of 5 in Ctrl, differences with
  Ctrl of 5 in D1 and 1 in D2 and D3, and $\beta_{4} = 1.2$,
- `coef.sigma = log(5.6)`: residual standard deviation
  $\sigma_{\epsilon} = 5.6$ (`NO` has a log link for `sigma`; check the
  [gamlss distributions
  section](https://mamss-dev.github.io/MAMSS/articles/web_only/gamlss.md)).

The operating characteristics of the design (12 participants per arm and
stage) are obtained with 10,000 trials per case, under H1 and under the
global null hypothesis (`H0 = TRUE`), as follows:

``` r
id.case = data.frame(case = c("none", "rho0", "rho06"),
                     test = c("lm", "ancova", "ancova"))
res = NULL
for(cw in 1:nrow(id.case)){# cw=1
    simw = run.fun(par_case[[id.case$case[cw]]], id.case$test[cw])
    effw = simw$H1$target$par$efficacy
    res  = rbind(res, c(fwer  = simw$H0$target$global$efficacy[1],
                        D1    = effw[1],
                        D2    = effw[2],
                        D3    = effw[3],
                        best  = unname(summary(simw)$H1$best[1]),
                        en.h1 = mean(rowSums(simw$H1$sample$recruited)),
                        en.h0 = mean(rowSums(simw$H0$sample$recruited))))
    }# end cw
cbind(id.case, round(res, 4))
#    case   test   fwer     D1     D2     D3   best    en.h1   en.h0
# 1  none     lm 0.0541 0.8111 0.0325 0.0322 0.8062 100.8936 95.5044
# 2  rho0 ancova 0.0534 0.8022 0.0289 0.0321 0.7963 101.7000 94.8240
# 3 rho06 ancova 0.0534 0.9444 0.0258 0.0288 0.9417  93.4956 94.8240
```

### 3.3 Results

#### 3.3.1 Main operating characteristics

FWER under the global null hypothesis, probability of declaring each
intervention arm effective (D1 to D3), probability of declaring D1
effective with the best test statistic (the power of the design), and
expected sample size E(N) under H1 and H0, with 10,000 trials per case.
Blue gives the targets of the design (row `Target`); the simulated cases
use the t statistics of a linear model instead of the z statistics
assumed by the design, so that no result is in dark green; brown gives
FWERs significantly above, and powers significantly below, their target
(two-sided test at the 5% level, with Monte Carlo standard error
$\sqrt{p(1 - p)/R}$ at the target value $p$ and $R$ trials).

| Case   | Adjustment             |   FWER |    D1 |    D2 |    D3 | D1 is best | E(N) H1 | E(N) H0 |
|:-------|:-----------------------|-------:|------:|------:|------:|-----------:|--------:|--------:|
| Target | –                      |   0.05 |     – |     – |     – |       0.80 |       – |       – |
| 1      | none                   | 0.0541 | 0.811 | 0.033 | 0.032 |      0.806 |   100.9 |    95.5 |
| 2      | baseline, $\rho = 0$   | 0.0534 | 0.802 | 0.029 | 0.032 |      0.796 |   101.7 |    94.8 |
| 3      | baseline, $\rho = 0.6$ | 0.0534 | 0.944 | 0.026 | 0.029 |      0.942 |    93.5 |    94.8 |

We can note that

- **FWER**: 0.053 to 0.054 in all cases, slightly above 0.05 but not
  significantly (t statistics instead of the z statistics assumed by the
  design).
- **No adjustment** (case 1): the power (D1 is best) is 0.806, as
  targeted.
- **Baseline, $\rho = 0$** (case 2): adjusting for an unrelated baseline
  score costs little (power 0.796, E(N) under H1 of 101.7 instead of
  100.9).
- **Baseline, $\rho = 0.6$** (case 3): the power rises from 0.81 to 0.94
  and E(N) under H1 drops from 100.9 to 93.5, with the same FWER as in
  case 2.

#### 3.3.2 Estimates at stopping

``` r
parw    = par_case$rho06
sim.est = mamss(model           = parw$model,
                var             = parw$var,
                var.control     = parw$var.control,
                coef.mu         = parw$coef.mu,
                coef.sigma      = parw$coef.sigma,
                which           = 2:4,
                R               = 10000,
                n.kj            = n.kj,
                stats           = stats.lm.fun,
                stats.control   = list(covariate = "baseline"),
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

![](figures/ancova-estimates.png)

Trials stopping early for efficacy overestimate the effect of D1 (mean
estimate of 8.9 at look 1 and 5.6 at look 2, for a true value of 5), and
futility stops underestimate the effects of D2 and D3 (mean estimates of
0.65, for a true value of 1).

## References

Jaki, Thomas, Philip Pallmann, and Dominic Magirr. 2019. “The R Package
MAMS for Designing Multi-Arm Multi-Stage Clinical Trials.” *Journal of
Statistical Software* 88 (4): 1–25.
<https://doi.org/10.18637/jss.v088.i04>.

Zhang, Shiyuan, James Paul, Manyat Nantha-Aree, Norman Buckley, Uswa
Shahzad, Ji Cheng, Justin DeBeer, et al. 2014. “Empirical Comparison of
Four Baseline Covariate Adjustment Methods in Analysis of Continuous
Outcomes in Randomized Controlled Trials.” *Clin Epidemiol.* 6: 227–35.
