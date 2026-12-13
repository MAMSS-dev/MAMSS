# Multi-Arm Single-Stage: shared control (Dunnett) \[S\]

## 1 Context

The setting of the Dunnett procedure (Dunnett 1955) is as follows:

- **outcome**: normal (or sample size large enough for means to be
  normally distributed), with a known standard deviation $\sigma_{0}$
  common to all groups,
- **design**: $K$ experimental arms compared to a shared control arm in
  a single analysis,
- **efficacy rule**: an experimental arm $k$ is declared ‘effective’
  when its test statistic $Z_{k}$ exceeds a common critical value $c$,
  chosen so that the familywise error rate (FWER, the probability of
  declaring at least one ineffective arm effective) equals $\alpha$
  under the global null hypothesis.

As this procedure takes the dependence induced by the shared control
group into account, its critical value $c$ is smaller than the one of
the Bonferroni procedure.

## 2 Design

For a setting considering

- **groups**: a shared control group and three treatment arms (T1, T2,
  and T3) with means respectively equal to 0, 0.5, 0 and 0,
- **standard deviation**: 1 (so that the difference in means between T1
  and Ctrl corresponds to a Cohen’s d effect size),
- **FWER**: a one-sided FWER of 0.05,
- **power**: a probability of 0.8 of declaring T1 effective when T1 has
  the target difference and T2 and T3 are ineffective (as in `mams`),

the critical value $c$ (the $1 - \alpha$ quantile of the maximum of $K$
correlated standard normal statistics) and sample size per arm $n$
leading to the target power can be obtained with **mvtnorm** (Genz and
Bretz 2009) as follows:

``` r
library(mvtnorm)
K = 3; alpha = 0.05; d = 0.5
# critical value: correlation 1/2 between the statistics (equal sample sizes)
corrw = matrix(0.5, K, K)
diag(corrw) = 1
set.seed(1)
crit = qmvnorm(1-alpha, tail = "lower.tail", corr = corrw, abseps = 1e-5)$quantile
crit
# [1] 2.062111
# power of T1 for n participants per arm
power.fun = function(n){1-pnorm(crit - d/sqrt(2/n))}
x.n = 65:70
round(power.fun(x.n), 4)
# [1] 0.7847 0.7911 0.7973 0.8033 0.8091 0.8149
min(x.n[power.fun(x.n)>=0.8])
# [1] 68
```

The design, i.e., in this case $c$ (cut-off) and $n$ (sample size per
group) values, can also be obtained via the function `mams` of the
**MAMS** package (Jaki, Pallmann, and Magirr 2019) as the Dunnett design
corresponds to the single-stage case ($J = 1$) of the multi-arm
multi-stage designs of Magirr, Jaki, and Whitehead (2012). For this
setting, the `mams` code is given by:

``` r
library(MAMS)
fit.mams = mams(K = 3, J = 1, r = 1, r0 = 1, alpha = 0.05, power = 0.8,
                delta = 0.5, delta0 = 0, sd = 1)
fit.mams$u
# [1] 2.062083
fit.mams$n
# [1] 68
```

*Output obtained with MAMS 3.0.3; the design values used below are
hard-coded, so that the results do not depend on later versions of
MAMS.*

Both give $c = 2.062$ and $n = 68$ participants per arm (272 in total).

## 3 Simulation

### 3.1 Cases

To assess the operating characteristics of the design defined above, we
consider five data-generating cases:

1.  **design assumptions**: normal outcome with known $\sigma_{0} = 1$,
    tested with the z-test (`stats.ztest` with `sigma = 1`),
2.  **estimated $\sigma_{0}$**: normal outcome with standard deviation
    $\sigma_{0}$, estimated by the pooled t-test (`stats.ttest`) or by
    the Welch test (Welch 1947) (`stats.welch`),
3.  **heteroscedasticity**: normal outcome with standard deviations
    $\sigma_{C} = \sigma_{0}$ in the control arm and
    $\sigma_{T} = 2\sigma_{C} = 2\sigma_{0}$ in each experimental arm,
4.  **t-family**: `TF` outcome with $\nu = 5$ degrees of freedom and
    $\sigma_{TF} = \sigma_{0}\sqrt{(\nu - 2)/\nu}$, so that its standard
    deviation equals $\sigma_{0}$,
5.  **gamma**: `GA` outcome with a mean of 1 in the control arm, the
    same mean differences as above in the experimental arms, and a
    common $\sigma_{GA} = \sigma_{0}/\mu_{C}$ (the coefficient of
    variation), so that the control arm has a standard deviation of
    $\sigma_{0}$ and arm $k$ a standard deviation of
    $\sigma_{GA}\mu_{k}$ (heteroscedastic).

The following Figure displays the densities per group under H1 (T1:
solid; control, T2 and T3: dotted; symmetric cases left, gamma right):

![](mass-dunnett_files/figure-html/unnamed-chunk-3-1.png)

### 3.2 Code

The following code defines:

- `par_case`: the distribution parameters of each case,
- `run.fun`: a function running `mamss` for a given case and test.

``` r
library(MAMSS)

# settings
n      = 68           # sample size per arm
sigma0 = 1            # assumed sigma
lim    = 2.0621       # defined cut-off value

# distribution parameters per case under H1 (Ctrl, then T1, T2 and T3 compared to Ctrl)
par_case = list(known     = list(var = rNO, coef.mu = c(1, 0.5, 0, 0), 
                                 coef.sigma = c(0, 0, 0, 0)),
                estimated = list(var = rNO, coef.mu = c(1, 0.5, 0, 0), 
                                 coef.sigma = c(0, 0, 0, 0)),
                hetero    = list(var = rNO, coef.mu = c(1, 0.5, 0, 0), 
                                 coef.sigma = c(0, log(2), log(2), log(2))),
                TF        = list(var = rTF, coef.mu = c(1, 0.5, 0, 0), 
                                 coef.sigma = c(log(sqrt(3/5)), 0, 0, 0), coef.nu = log(5)),
                GA        = list(var = rGA, coef.mu = c(0, log(1.5), 0, 0), 
                                 coef.sigma = c(0, 0, 0, 0)))
run.fun = function(par, test, H0 = TRUE){
    mamss(model           = list(y ~ group, sigma.formula = ~ group),
          var             = list(y = par$var, group = alloc.fixed),
          coef.mu         = par$coef.mu,
          coef.sigma      = par$coef.sigma,
          coef.nu         = par$coef.nu,
          which           = 2:4,
          R               = 10000,
          n.kj            = cbind(c(Ctrl = n, T1 = n, T2 = n, T3 = n)),
          stats           = list(z = stats.ztest, t = stats.ttest, welch = stats.welch)[[test]],
          stats.control   = if(test=="z"){list(sigma = sigma0)}else{NULL},
          eff.arm         = eff.arm.simple,
          eff.arm.control = list(lim = lim),
          fut.arm         = NULL,
          H0              = H0)
}
```

Thus, for case 1 (`par_case$known`) for example, we have:

- `var = rNO`: normal outcome,
- `coef.mu = c(1, 0.5, 0, 0)`: mean of 1 in Ctrl, and differences with
  Ctrl of 0.5 in T1 and 0 in T2 and T3,
- `coef.sigma = c(0, 0, 0, 0)`: standard deviation of 1 in Ctrl (log
  link: log(1) = 0), and no difference in T1 to T3.

The operating characteristics of the design (68 participants per arm)
are obtained with 10,000 trials per case and test as follows (for the
gamma case, H0 and H1 are run separately, with `H0 = FALSE`):

``` r
id.case = data.frame(case = c("known", rep(c("estimated", "hetero", "TF", "GA"), each = 2)),
                     test = c("z", rep(c("t", "welch"), 4)))
res = NULL
for(cw in 1:nrow(id.case)){# cw=1
    parw  = par_case[[id.case$case[cw]]]
    testw = id.case$test[cw]
    if(id.case$case[cw]=="GA"){
        par0 = parw
        par0$coef.mu[2:4] = 0
        h0   = run.fun(par0, testw, H0 = FALSE)$H1
        h1   = run.fun(parw, testw, H0 = FALSE)$H1
    }else{
        simw = run.fun(parw, testw)
        h0   = simw$H0
        h1   = simw$H1
    }
    res = rbind(res, c(fwer  = h0$target$global$efficacy[1],
                       pwerr = mean(h0$target$par$efficacy),
                       power = h1$target$par$efficacy[1]))
    }# end cw
cbind(id.case, round(res, 3))
#        case  test  fwer pwerr power
# 1     known     z 0.050 0.020 0.801
# 2 estimated     t 0.051 0.020 0.797
# 3 estimated welch 0.051 0.020 0.797
# 4    hetero     t 0.059 0.021 0.412
# 5    hetero welch 0.059 0.021 0.412
# 6        TF     t 0.050 0.019 0.801
# 7        TF welch 0.050 0.019 0.801
# 8        GA     t 0.047 0.019 0.606
# 9        GA welch 0.047 0.019 0.606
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

FWER and pairwise type I error rate (mean over the three arms) under H0,
and power of T1 under H1 (T1 with the target difference, T2 and T3
ineffective), with 68 participants per arm and 10,000 trials per case:

| Case               | Test  |  FWER | Pairwise error | Power (T1) |
|:-------------------|:------|------:|---------------:|-----------:|
| Target             | –     | 0.050 |              – |      0.800 |
| mvtnorm (analytic) | –     | 0.050 |          0.020 |      0.803 |
| 1/ known           | z     | 0.050 |          0.020 |      0.801 |
| 2/ estimated       | t     | 0.051 |          0.020 |      0.797 |
| 2/ estimated       | Welch | 0.051 |          0.020 |      0.797 |
| 3/ heteroscedastic | t     | 0.059 |          0.021 |      0.412 |
| 3/ heteroscedastic | Welch | 0.059 |          0.021 |      0.412 |
| 4/ TF              | t     | 0.050 |          0.019 |      0.801 |
| 4/ TF              | Welch | 0.050 |          0.019 |      0.801 |
| 5/ gamma           | t     | 0.047 |          0.019 |      0.606 |
| 5/ gamma           | Welch | 0.047 |          0.019 |      0.606 |

We can note that

- **Design assumptions** (case 1): as expected, the z-test achieves the
  targeted FWER and power.
- **Estimated $\sigma_{0}$** (case 2) and **t-family** (case 4): no
  practical difference.
- **Heteroscedasticity** (case 3): the power drops to 0.41, as the
  standard deviations of the experimental arms are larger than assumed.
  The t and Welch statistics are identical (equal sample sizes per pair
  of arms), and the FWER exceeds 0.05 (0.059) while the pairwise error
  rates are correct.
- **Gamma** (case 5): the right skewness of the outcome makes the tests
  slightly conservative (FWER of 0.047). The power drops to 0.61, as the
  standard deviation of T1 under H1 ($\sigma_{GA}\mu_{T1} = 1.5$) is
  larger than assumed.

## References

Dunnett, Charles W. 1955. “A Multiple Comparison Procedure for Comparing
Several Treatments with a Control.” *Journal of the American Statistical
Association* 50 (272): 1096–1121.
<https://doi.org/10.1080/01621459.1955.10501294>.

Genz, Alan, and Frank Bretz. 2009. *Computation of Multivariate Normal
and t Probabilities*. Vol. 195. Lecture Notes in Statistics. Heidelberg:
Springer. <https://doi.org/10.1007/978-3-642-01689-9>.

Jaki, Thomas, Philip Pallmann, and Dominic Magirr. 2019. “The R Package
MAMS for Designing Multi-Arm Multi-Stage Clinical Trials.” *Journal of
Statistical Software* 88 (4): 1–25.
<https://doi.org/10.18637/jss.v088.i04>.

Magirr, Dominic, Thomas Jaki, and John Whitehead. 2012. “A Generalized
Dunnett Test for Multi-Arm Multi-Stage Clinical Studies with Treatment
Selection.” *Biometrika* 99 (2): 494–501.
<https://doi.org/10.1093/biomet/ass002>.

Welch, B. L. 1947. “The Generalization of ‘Student’s’ Problem When
Several Different Population Variances Are Involved.” *Biometrika* 34
(1/2): 28–35. <https://doi.org/10.2307/2332510>.
