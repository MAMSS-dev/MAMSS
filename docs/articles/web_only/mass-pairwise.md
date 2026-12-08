# Multi-Arm Single-Stage: all pairwise (contrasts) \[S\]

## 1 Context

In some settings, there is no common control group, and all $K(K - 1)/2$
pairwise null hypotheses $H_{kl}:\mu_{k} = \mu_{l}$ are of interest. The
typicall considered setting is then as follows:

- **outcome**: normal, with a known standard deviation $\sigma_{0}$ in
  all arms,
- **design**: all $K(K - 1)/2$ pairs of arms compared in a single
  analysis, controlling the familywise error rate (FWER), i.e., the
  probability of rejecting at least one true pairwise null hypothesis,
- **targets**: contrasts, the argument `which` of `mamss` accepting a
  contrast matrix $\mathbf{C}$, the targets being
  $\theta = \mathbf{C}\beta$ (one row per target, one column per
  `coef.mu` parameter); `target.group` optionally defines the arm(s)
  whose recruitment stops with each target.

We consider two procedures, which differ by their efficacy rule:

- **Tukey** (Tukey 1953): $H_{kl}$ is rejected when
  $\left| Z_{kl} \right|$ exceeds the $1 - \alpha$ quantile of the
  maximum of all absolute statistics, obtained, with equal sample sizes
  and variances, from the studentised range (`qtukey`, divided by
  $\sqrt{2}$) and, more generally, with
  `mvtnorm::qmvnorm(1-alpha, tail = "both.tails", corr = R)` (Genz and
  Bretz 2009), `R` being the correlation matrix of the statistics,
- **all pairwise Dunnett** (Burnett and Jaki 2026): a closed testing
  procedure (Marcus, Peritz, and Gabriel 1976) in which every
  intersection of pairwise hypotheses is tested by the maximum of its
  absolute statistics against its own critical value, a pairwise
  hypothesis being rejected when all intersections containing it are
  rejected. The critical values are computed by the function `pwbound`
  of the supplementary material of Burnett and Jaki (2026).

Both procedures assume normal (or, by the central limit theorem,
approximately normal) statistics, a known common standard deviation
$\sigma_{0}$ and the planned allocation.

## 2 Tukey

### 2.1 Design

For a setting considering

- **groups**: three treatments (A, B and C) with means respectively
  equal to 0, 0.5 and 0.5,
- **standard deviation**: 1 in all arms (so that the differences in
  means correspond to standardised differences),
- **FWER**: a two-sided FWER of 0.05,
- **sample size**: 80 participants per arm,
- **power**: the probability of rejecting the B-A hypothesis when B-A =
  0.5 (normal approximation),

the critical value $c$ (the $1 - \alpha$ quantile of the maximum of the
three absolute statistics) and the power can be obtained with `qtukey`
and `pnorm` as follows:

``` r
lim = qtukey(0.95, 3, Inf)/sqrt(2)
lim
# [1] 2.343701
# power of the B-A comparison when B-A = 0.5 (normal approximation)
z = 0.5/sqrt(2/80)
pnorm(z-lim) + pnorm(-z-lim)
# [1] 0.7934861
```

The targets, the pairwise differences, are the rows of the contrast
matrix (columns: intercept, B and C, A being the reference level):

``` r
C = rbind("B-A" = c(0, 1, 0), "C-A" = c(0, 0, 1), "C-B" = c(0, -1, 1))
```

The design has $c = 2.344$ and a power of 0.793 per comparison with 80
participants per arm (240 in total).

### 2.2 Simulation

#### 2.2.1 Cases

To assess the operating characteristics of the design defined above, we
consider five data-generating cases, with means (1, 1, 1) under H0 and
(1, 1.5, 1.5) under H1 in all cases (positive means, as required by the
gamma), $\sigma_{0} = 1$ denoting the standard deviation assumed by the
design (the critical value and sample size of the design being kept):

1.  **design assumptions**: normal outcome with known $\sigma_{0}$,
    tested with z statistics,
2.  **estimated $\sigma_{0}$**: normal outcome with standard deviation
    $\sigma_{0}$, estimated either by pooling the variances of all
    arms (t) or by the variances of the two arms of each pair (Welch),
3.  **heteroscedasticity**: normal outcome with standard deviations of
    $\sigma_{0}$, $1.25\sigma_{0}$ and $1.875\sigma_{0}$ in A, B and C,
4.  **t-family**: `TF` outcome with $\nu = 5$ degrees of freedom and
    $\sigma_{TF} = \sigma_{0}\sqrt{(\nu - 2)/\nu}$, so that its standard
    deviation equals $\sigma_{0}$,
5.  **gamma**: `GA` outcome with a common
    $\sigma_{GA} = \sigma_{0}/\mu_{0}$ (the coefficient of variation,
    $\mu_{0}$ being the baseline mean; `GA` has a log link for `mu`), so
    that the arms with the baseline mean have a standard deviation of
    $\sigma_{0}$ and arm $k$ a standard deviation of
    $\sigma_{GA}\mu_{k}$ (heteroscedastic).

Cases 2 to 5 assume that $\sigma_{0}$ is unknown and estimated, and
report both the t and Welch statistics.

The following Figure displays the densities per group under H1 (means
(1, 1.5, 1.5); B and C: solid; A: dotted; symmetric cases left, gamma
right):

![](mass-pairwise_files/figure-html/unnamed-chunk-3-1.png)

#### 2.2.2 Code

The following code defines:

- `par_case`: the distribution parameters of each case,
- `stats.pw.fun`: the z, t or Welch absolute statistic of each pair
  (rows of `pairs`, arm $k$ and arm $l$),
- `run.fun`: a function running `mamss` for a given case, hypothesis and
  test.

``` r
library(MAMSS)

# settings
n      = 80                               # sample size per arm
sigma0 = 1                                # assumed sigma
m.kj   = cbind(c(A = n, B = n, C = n))    # sample sizes (one row per arm)
pairs  = rbind("B-A" = c("B", "A"), "C-A" = c("C", "A"), "C-B" = c("C", "B")) # pairs (arm k, arm l)

# distribution parameters per case (A, then B and C compared to A), one row of coef.mu per hypothesis
par_case = list(known     = list(var = rNO, coef.mu = rbind(H0 = c(1, 0, 0), H1 = c(1, 0.5, 0.5)),
                                 coef.sigma = c(0, 0, 0)),
                estimated = list(var = rNO, coef.mu = rbind(H0 = c(1, 0, 0), H1 = c(1, 0.5, 0.5)),
                                 coef.sigma = c(0, 0, 0)),
                hetero    = list(var = rNO, coef.mu = rbind(H0 = c(1, 0, 0), H1 = c(1, 0.5, 0.5)),
                                 coef.sigma = c(0, log(1.25), log(1.875))),
                TF        = list(var = rTF, coef.mu = rbind(H0 = c(1, 0, 0), H1 = c(1, 0.5, 0.5)),
                                 coef.sigma = c(log(sqrt(3/5)), 0, 0), coef.nu = log(5)),
                GA        = list(var = rGA, coef.mu = rbind(H0 = c(0, 0, 0), H1 = c(0, log(1.5), log(1.5))),
                                 coef.sigma = c(0, 0, 0)))
stats.pw.fun = function(data, outcome, group, pairs, type, sigma = 1){
    y    = data[,outcome]
    g    = data[,group]
    ybar = tapply(y, g, mean)
    nk   = table(g)
    s2   = tapply(y, g, var)
    v    = switch(type,
                  z     = sigma^2*(1/nk[pairs[,1]]+1/nk[pairs[,2]]),
                  t     = sum((nk-1)*s2)/sum(nk-1)*(1/nk[pairs[,1]]+1/nk[pairs[,2]]),
                  welch = s2[pairs[,1]]/nk[pairs[,1]]+s2[pairs[,2]]/nk[pairs[,2]])
    as.vector(abs(ybar[pairs[,1]]-ybar[pairs[,2]])/sqrt(v))
}
run.fun = function(par, hyp, test, eff.arm = eff.arm.simple, eff.arm.control = list(lim = lim)){
    mamss(model           = list(y ~ group, sigma.formula = ~ group),
          var             = list(y = par$var, group = alloc.fixed),
          coef.mu         = par$coef.mu[hyp,],
          coef.sigma      = par$coef.sigma,
          coef.nu         = par$coef.nu,
          which           = C,
          R               = 10000,
          m.kj            = m.kj,
          stats           = stats.pw.fun,
          stats.control   = list(pairs = pairs, type = test, sigma = sigma0),
          eff.arm         = eff.arm,
          eff.arm.control = eff.arm.control,
          fut.arm         = NULL,
          H0              = FALSE)
}
```

Thus, for case 1 (`par_case$known`) for example, we have:

- `var = rNO`: normal outcome,
- `coef.mu`: mean of A, and differences B-A and C-A, with one row per
  hypothesis: (1, 0, 0) under H0 and (1, 0.5, 0.5) under H1,
- `coef.sigma = c(0, 0, 0)`: standard deviation of 1 in A (log link:
  log(1) = 0), and no difference in B and C.

The rejected pairwise hypotheses of each trial are the targets with
efficacy (`$H1$decision$type==1`), from which the FWER (rejection of at
least one pair with equal means) and the powers are obtained. The
operating characteristics of the design (80 participants per arm) are
obtained with 10,000 trials per case and test, under H0 (means 1, 1, 1)
for the FWER and under H1 (means 1, 1.5, 1.5) for the powers and the
rejection probability of C-B, as follows:

``` r
id.case = data.frame(case = c("known", rep(c("estimated", "hetero", "TF", "GA"), each = 2)),
                     test = c("z", rep(c("t", "welch"), 4)))
res = NULL
for(cw in 1:nrow(id.case)){# cw=1
    parw = par_case[[id.case$case[cw]]]
    rej0 = run.fun(parw, "H0", id.case$test[cw])$H1$decision$type==1
    rej1 = run.fun(parw, "H1", id.case$test[cw])$H1$decision$type==1
    res  = rbind(res, c(fwer = mean(colSums(rej0)>0), setNames(rowMeans(rej1), rownames(pairs))))
    }# end cw
cbind(id.case, round(res, 3))
#        case  test  fwer   B-A   C-A   C-B
# 1     known     z 0.050 0.791 0.787 0.021
# 2 estimated     t 0.052 0.791 0.786 0.021
# 3 estimated welch 0.053 0.789 0.787 0.022
# 4    hetero     t 0.056 0.444 0.446 0.037
# 5    hetero welch 0.051 0.667 0.399 0.021
# 6        TF     t 0.052 0.795 0.796 0.020
# 7        TF welch 0.052 0.793 0.792 0.019
# 8        GA     t 0.051 0.494 0.492 0.034
# 9        GA welch 0.050 0.562 0.563 0.020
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

FWER under the global null hypothesis (means 1, 1, 1), and power of the
B-A and C-A comparisons and rejection probability of the true null
hypothesis C-B under H1 (means 1, 1.5, 1.5), with 10,000 trials per
case:

| Case               | Test  | FWER (H0) | Power B-A | Power C-A | C-B (H1) |
|:-------------------|:------|----------:|----------:|----------:|---------:|
| Target             | –     |      0.05 |         – |         – |        – |
| normal theory      | –     |         – |     0.793 |     0.793 |        – |
| 1/ known           | z     |     0.050 |     0.791 |     0.787 |    0.021 |
| 2/ estimated       | t     |     0.052 |     0.791 |     0.786 |    0.021 |
| 2/ estimated       | Welch |     0.053 |     0.789 |     0.787 |    0.022 |
| 3/ heteroscedastic | t     |     0.056 |     0.444 |     0.446 |    0.037 |
| 3/ heteroscedastic | Welch |     0.051 |     0.667 |     0.399 |    0.021 |
| 4/ TF              | t     |     0.052 |     0.795 |     0.796 |    0.020 |
| 4/ TF              | Welch |     0.052 |     0.793 |     0.792 |    0.019 |
| 5/ gamma           | t     |     0.051 |     0.494 |     0.492 |    0.034 |
| 5/ gamma           | Welch |     0.050 |     0.562 |     0.563 |    0.020 |

We can note that

- **Design assumptions** (case 1): the z-test achieves the targeted
  FWER, with powers close to the normal-theory power.
- **Estimated $\sigma_{0}$** (case 2) and **t-family** (case 4): no
  practical difference with 80 participants per arm, the FWER remaining
  close to its target and the powers close to the normal-theory power
  despite the heavier tails of the t-family.
- **Heteroscedasticity** (case 3): the variance pooled over the three
  arms (t) leads to an FWER of 0.056. The Welch statistics, based on the
  variances of the two arms of each pair, control the FWER, the power of
  each comparison reflecting its own variance (0.667 for B-A and 0.399
  for C-A).
- **Gamma** (case 5): the FWER is controlled (0.051 and 0.050), but the
  standard deviation of B and C (1.5) being larger than that of A, the
  powers drop to 0.49 (t) and 0.56 (Welch). The variance pooled over the
  three arms (t) also increases the rejection probability of the true
  null hypothesis C-B under H1 (0.034, against 0.020 with Welch).

## 3 All pairwise Dunnett

### 3.1 Design

For a setting considering, as in Burnett and Jaki (2026),

- **groups**: $K = 4$ treatments (T1 to T4), with the configurations of
  means (0,0,0,0) and (10,5,5,0),
- **standard deviation**: a known standard deviation of
  $\sigma_{0} = 26.72$ in each arm (so that a difference of 10
  corresponds to a standardised difference of 0.3743),
- **FWER**: a two-sided FWER of 0.05,
- **sample size**: 150 participants per arm (their Table 1),

the critical values of the closed testing procedure (one per
intersection of pairwise hypotheses) can be obtained with the function
`pwbound` of the supplementary material of Burnett and Jaki (2026) as
follows:

``` r
library(mvtnorm)
source("onestagefunctions.R")   # supplementary material of Burnett and Jaki (2026)
alpha  = 0.05
K      = 4
sigma0 = sqrt(300/(4*((qnorm(1-alpha/2)+qnorm(0.9))/10)^2))
set.seed(1)                     # pwbound uses qmvnorm (Monte Carlo integration)
bounds = pwbound(K, alpha, rep(1/K, K), rep(sigma0, K))
# hypotheses: T1-T2, T1-T3, T1-T4, T2-T3, T2-T4, T3-T4
# bounds$ctests: one row per intersection (indicators of the 6 hypotheses, critical value)
bounds$ctests[63, 7]
# [1] 2.572299
```

As all statistics are available at the single analysis, the closed
testing procedure is an `eff.arm` function, the critical values `ctests`
being given in `eff.arm.control`:

``` r
eff.arm.closed.fun = function(stats, ctests){
    nh   = ncol(ctests)-1
    # local rejection of each intersection: maximum absolute statistic > its critical value
    lrej = apply(ctests[, 1:nh, drop = FALSE]==1, 1, function(h){max(stats[h])}) > ctests[, nh+1]
    # global rejection: all intersections containing the hypothesis are rejected
    sapply(1:nh, function(k){all(lrej[ctests[, k]==1])})
}
```

The design has 150 participants per arm (600 in total), with critical
values from 1.960 (single pairwise hypotheses) to 2.572 (global
intersection).

### 3.2 Simulation

#### 3.2.1 Cases

To assess the operating characteristics of the design defined above, we
consider the same five data-generating cases as for the Tukey design,
with means (26.72, 26.72, 26.72, 26.72) under (0,0,0,0) and (36.72,
31.72, 31.72, 26.72) under (10,5,5,0) (positive means, as required by
the gamma), $\sigma_{0} = 26.72$ and, in case 3, standard deviations of
$\sigma_{0}$, $1.25\sigma_{0}$, $1.5\sigma_{0}$ and $1.875\sigma_{0}$ in
T1 to T4. The following Figure displays the densities per group under
(10,5,5,0) (T1 to T3: solid; T4: dotted; symmetric cases left, gamma
right):

![](mass-pairwise_files/figure-html/unnamed-chunk-8-1.png)

#### 3.2.2 Code

The functions `stats.pw.fun` and `run.fun` of the Tukey section are
reused. The following code redefines the settings (the pairs in the
order of `pwbound`, and the contrast matrix `C`, T1 being the reference
level) and `par_case`, organised as in the Tukey section with T1 as
reference arm and one row of `coef.mu` per configuration of means:

``` r
# settings
n      = 150                                          # sample size per arm
m.kj   = cbind(c(T1 = n, T2 = n, T3 = n, T4 = n))     # sample sizes (one row per arm)
pairs  = rbind("T1-T2" = c("T1", "T2"), "T1-T3" = c("T1", "T3"), "T1-T4" = c("T1", "T4"),
               "T2-T3" = c("T2", "T3"), "T2-T4" = c("T2", "T4"), "T3-T4" = c("T3", "T4"))
C      = rbind("T1-T2" = c(0, -1, 0, 0), "T1-T3" = c(0, 0, -1, 0), "T1-T4" = c(0, 0, 0, -1),
               "T2-T3" = c(0, 1, -1, 0), "T2-T4" = c(0, 1, 0, -1), "T3-T4" = c(0, 0, 1, -1))

# distribution parameters per case (T1, then T2, T3 and T4 compared to T1), one row of coef.mu per configuration of means,
# i.e. means (26.72, 26.72, 26.72, 26.72) and (36.72, 31.72, 31.72, 26.72)
mu.no = rbind("0,0,0,0" = c(26.72, 0, 0, 0), "10,5,5,0" = c(36.72, -5, -5, -10))
mu.ga = rbind("0,0,0,0" = c(log(26.72), 0, 0, 0), "10,5,5,0" = c(log(36.72), log(31.72/36.72), log(31.72/36.72), log(26.72/36.72)))
par_case = list(known     = list(var = rNO, coef.mu = mu.no, coef.sigma = c(log(sigma0), 0, 0, 0)),
                estimated = list(var = rNO, coef.mu = mu.no, coef.sigma = c(log(sigma0), 0, 0, 0)),
                hetero    = list(var = rNO, coef.mu = mu.no, coef.sigma = c(log(sigma0), log(1.25), log(1.5), log(1.875))),
                TF        = list(var = rTF, coef.mu = mu.no, coef.sigma = c(log(sigma0*sqrt(3/5)), 0, 0, 0), coef.nu = log(5)),
                GA        = list(var = rGA, coef.mu = mu.ga, coef.sigma = c(0, 0, 0, 0)))
```

The FWER (rejection of at least one pair with equal means) is obtained
with 10,000 trials per case, test and configuration of means as follows
(`id.case` as in the Tukey section):

``` r
# true null hypotheses (pairs with equal means) per configuration of means
true.null = rbind("0,0,0,0" = rep(TRUE, 6), "10,5,5,0" = rownames(pairs)=="T2-T3")
fwer = matrix(NA, nrow(id.case), 2, dimnames = list(NULL, rownames(true.null)))
for(cw in 1:nrow(id.case)){# cw=1
    parw = par_case[[id.case$case[cw]]]
    for(hw in rownames(true.null)){# hw="0,0,0,0"
        rej = run.fun(parw, hw, id.case$test[cw], eff.arm.closed.fun, list(ctests = bounds$ctests))$H1$decision$type==1
        fwer[cw, hw] = mean(colSums(rej[true.null[hw,], , drop = FALSE])>0)
        }# end hw
    }# end cw
cbind(id.case, round(fwer, 3))
#        case  test 0,0,0,0 10,5,5,0
# 1     known     z   0.050    0.018
# 2 estimated     t   0.052    0.018
# 3 estimated welch   0.053    0.018
# 4    hetero     t   0.059    0.011
# 5    hetero welch   0.052    0.016
# 6        TF     t   0.048    0.016
# 7        TF welch   0.048    0.016
# 8        GA     t   0.051    0.014
# 9        GA welch   0.050    0.014
```

#### 3.2.3 Results

FWER (rejection of at least one pair with equal means) under the global
null hypothesis (0,0,0,0) and under (10,5,5,0) (T2-T3 being the only
true null hypothesis), with 10,000 trials per case.

| Case               | Test  | FWER (0,0,0,0) | FWER (10,5,5,0) |
|:-------------------|:------|---------------:|----------------:|
| Target             | –     |         ≤ 0.05 |          ≤ 0.05 |
| 1/ known           | z     |          0.050 |           0.018 |
| 2/ estimated       | t     |          0.052 |           0.018 |
| 2/ estimated       | Welch |          0.053 |           0.018 |
| 3/ heteroscedastic | t     |          0.059 |           0.011 |
| 3/ heteroscedastic | Welch |          0.052 |           0.016 |
| 4/ TF              | t     |          0.048 |           0.016 |
| 4/ TF              | Welch |          0.048 |           0.016 |
| 5/ gamma           | t     |          0.051 |           0.014 |
| 5/ gamma           | Welch |          0.050 |           0.014 |

We can note that

- **Design assumptions** (case 1): the FWER is 0.050 under the global
  null hypothesis and 0.018 under (10,5,5,0), below its target.
- **Estimated $\sigma_{0}$** (case 2) and **t-family** (case 4): as for
  the Tukey design, a negligible impact with 150 participants per arm.
- **Gamma** (case 5): the FWER remains controlled in both configurations
  (at most 0.051).
- **Heteroscedasticity** (case 3): the variance pooled over all arms
  leads to an FWER of 0.059 under the global null hypothesis, while the
  Welch statistics control it (0.052).

## References

Burnett, Thomas, and Thomas Jaki. 2026. “Making All Pairwise Comparisons
in Multi-Arm Clinical Trials Without Control Treatment.” *Biometrics* 82
(1): ujag048.

Genz, Alan, and Frank Bretz. 2009. *Computation of Multivariate Normal
and t Probabilities*. Vol. 195. Lecture Notes in Statistics. Heidelberg:
Springer. <https://doi.org/10.1007/978-3-642-01689-9>.

Marcus, Ruth, Eric Peritz, and K. R. Gabriel. 1976. “On Closed Testing
Procedures with Special Reference to Ordered Analysis of Variance.”
*Biometrika* 63 (3): 655–60. <https://doi.org/10.1093/biomet/63.3.655>.

Tukey, John W. 1953. “The Problem of Multiple Comparisons.”
