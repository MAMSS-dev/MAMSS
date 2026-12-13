# Multi-Arm Multi-Stage: MAMSAP (all pairwise) \[S\]

## 1 Context

Greenstreet et al. (2025) propose a multi-arm multi-stage design for
trials without control in which all pairwise comparisons are of interest
(MAMSAP). Its setting is as follows:

- **outcome**: normal (or sample size large enough for means to be
  normally distributed), with a known standard deviation $\sigma_{0}$
  common to all arms,
- **design**: $K$ treatment arms, no control, and the $K(K - 1)/2$
  two-sided pairwise null hypotheses $H_{kl}:\mu_{k} = \mu_{l}$, tested
  at $J$ stages with the same number of participants per arm and stage
  (information fraction $t_{j} = j/J$), with the statistics
  $Z_{kl,j} = \left( {\bar{y}}_{k,j} - {\bar{y}}_{l,j} \right)/\sqrt{\sigma_{0}^{2}\left( 1/n_{k,j} + 1/n_{l,j} \right)}$
  for the pairs of arms not yet dropped, and the double triangular
  boundaries of Whitehead (1997) defined by a single constant $a$, the
  outer and inner boundaries being
  $$u_{j} = \frac{a\left( 1 + t_{j} \right)}{\sqrt{t_{j}}},\qquad u_{j}^{*} = \frac{\max\{ 0,a\left( 3t_{j} - 1 \right)\}}{\sqrt{t_{j}}},$$
  so that $u_{J}^{*} = u_{J} = 2a$,
- **outer rule**: at stage $j$, every pair with
  $\left| Z_{kl,j} \right| > u_{j}$ rejects $H_{kl}$ and the inferior
  arm is dropped (all pairs being evaluated simultaneously),
- **winner rule**: when a single arm is left, the trial stops and this
  arm is the ‘winner’,
- **inner rule**: if at least two arms remain and all remaining pairs
  have $\left| Z_{kl,j} \right| < u_{j}^{*}$, the trial stops and the
  remaining arms are declared similar (no similarity test when
  $u_{j}^{*} = 0$); the inner rule is *binding* (mandatory and accounted
  for in the FWER).

In **MAMSS**, the targets are the pairwise differences defined by a
contrast matrix in argument `which` (check the [all pairwise
single-stage
tutorial](https://mamss-dev.github.io/MAMSS/articles/web_only/mass-pairwise.md)),
and the argument `target.group` defines the arm whose recruitment stops
when a target is stopped. The rest of the design is specified by
user-defined functions.

## 2 Design

For a setting considering, as in Greenstreet et al. (2025),

- **groups**: $K = 4$ treatments (T1 to T4), with the configurations of
  means $\Theta_{0} = (0,0,0,0)$, $\Theta_{1} = (\delta,0,0,0)$,
  $\Theta_{2} = (\delta,\delta,0,0)$ and
  $\Theta_{3} = (\delta,\delta,\delta,0)$,
- **standard deviation**: a known standard deviation of $\sigma_{0} = 1$
  in each arm, and $\delta = 0.405$ (the effect for which 81
  participants per arm and stage provide a power of 0.9),
- **stages**: $J = 3$,
- **FWER**: a two-sided FWER of 0.05 under the global null hypothesis
  $\Theta_{0}$,
- **power**: a probability of 0.9 that the best arm is the only arm left
  under $\Theta_{1}$,

the boundaries, which Greenstreet et al. (2025) obtain with the binding
inner rule by numerical integration of the multivariate normal
distribution (MAMSAP is not implemented in the **MAMS** package), follow
from their constant $a = 2.742/2$ as follows:

``` r
K     = 4
J     = 3
t     = (1:J)/J
a     = 2.742/2
u     = a*(1+t)/sqrt(t)
ustar = pmax(0, a*(3*t-1))/sqrt(t)
round(rbind(u, ustar), 3)
#        [,1]  [,2]  [,3]
# u     3.166 2.799 2.742
# ustar 0.000 1.679 2.742
```

The design has $a = 1.371$, $u = (3.166,2.799,2.742)$,
$u^{*} = (0,1.679,2.742)$ and 81 participants per arm and stage (maximum
sample size 972).

## 3 Simulation

### 3.1 Cases

To assess the operating characteristics of the design defined above, we
consider five data-generating cases, with means (1, 1, 1, 1) under
$\Theta_{0}$, (1.405, 1, 1, 1) under $\Theta_{1}$, (1.405, 1.405, 1, 1)
under $\Theta_{2}$ and (1.405, 1.405, 1.405, 1) under $\Theta_{3}$ in
all cases (positive means, as required by the gamma), $\sigma_{0} = 1$
denoting the standard deviation assumed by the design (the boundaries
and sample sizes of the design being kept):

1.  **design assumptions**: normal outcome with known $\sigma_{0}$,
    tested with z statistics,
2.  **estimated $\sigma_{0}$**: normal outcome with standard deviation
    $\sigma_{0}$, estimated either by pooling the variances of all
    arms (t) or by the variances of the two arms of each pair (Welch),
3.  **heteroscedasticity**: normal outcome with standard deviations of
    $\sigma_{0}$, $1.25\sigma_{0}$, $1.5\sigma_{0}$ and
    $1.875\sigma_{0}$ in T1 to T4,
4.  **t-family**: `TF` outcome with $\nu = 5$ degrees of freedom and
    $\sigma_{TF} = \sigma_{0}\sqrt{(\nu - 2)/\nu} = \sqrt{3/5}$, so that
    its standard deviation equals $\sigma_{0}$,
5.  **gamma**: `GA` outcome with a common
    $\sigma_{GA} = \sigma_{0}/\mu_{T4} = 1$ (the coefficient of
    variation, $\mu_{T4} = 1$ being the mean of T4; `GA` has a log link
    for `mu`), so that arm T4 has a standard deviation of $\sigma_{0}$
    and arm $k$ a standard deviation of $\sigma_{GA}\mu_{k} = \mu_{k}$
    (heteroscedastic).

Cases 2 to 5 report both the t and Welch statistics.

The following Figure displays the densities per group under $\Theta_{1}$
(T1: solid; T2 to T4: dotted):

![](mams-mamsap_files/figure-html/unnamed-chunk-2-1.png)

### 3.2 Code

As the arm dropped after a rejection depends on the sign of the
statistic, we consider the 12 *directional* targets ‘Tk\>Tl’, i.e., the
contrasts $\mu_{k} - \mu_{l}$ tested with the default
`alternative = "greater"` of `mamss`: rejecting ‘Tk\>Tl’ means that Tl
is inferior to Tk, and Tl is dropped. A pairwise hypothesis $H_{kl}$ is
rejected when either ‘Tk\>Tl’ or ‘Tl\>Tk’ is rejected.

The following code defines:

- `pairs`, `C` and `target.group`: the 12 directional targets ‘Tk\>Tl’,
  their contrast matrix in terms of $\beta$ (the coefficients of
  `y ~ group`) and their inferior arm,
- `par_case`: the distribution parameters of each case,
- `stats.pw.fun`: the z, t or Welch statistics of the 12 targets, `NA`
  when an arm of the pair has been dropped (active arms from `m.k`),
- `eff.trial.gs.fun`: the winner rule, stopping the trial when at most
  one arm is left (the outer rule corresponds to `eff.arm.simple` with
  `eff.arm.control = list(lim = u)`, the rejection of ‘Tk\>Tl’ stopping
  the recruitment of Tl),
- `fut.arm.gs.fun` and `fut.trial.gs.fun`: the inner rule, `TRUE` for
  all targets when all remaining pairs are inside $u_{j}^{*}$, the trial
  stopping on any inner stop,
- `run.fun`: a function running `mamss` for a given case, configuration
  and test,
- `oc.fun`: the FWER (a pair with equal means rejected), the power (the
  best arm is the only one left) and E(N); the probabilities reported by
  `summary` are directional, pairwise ones being obtained with `oc.fun`.

``` r
library(MAMSS)

# settings
n      = 81                                                 # sample size per arm and stage
sigma0 = 1                                                  # assumed sigma
delta  = 0.4049                                             # effect
id.arm = paste0("T", 1:K)                                   # arms
m.kj   = matrix(n, K, J, dimnames = list(id.arm, NULL))     # sample sizes (one row per arm, one column per stage)
Theta  = rbind(Theta0 = c(0, 0, 0, 0), Theta1 = c(1, 0, 0, 0),
               Theta2 = c(1, 1, 0, 0), Theta3 = c(1, 1, 1, 0))*delta   # configurations of mean differences

# targets: the 12 directional pairs 'Tk>Tl', their contrasts and inferior arms
pairs           = as.matrix(expand.grid(k = id.arm, l = id.arm, stringsAsFactors = FALSE))
pairs           = pairs[pairs[,1]!=pairs[,2],]
rownames(pairs) = paste0(pairs[,1], ">", pairs[,2])
mx.mu_beta      = cbind(1, diag(K)[,-1])
C               = t(sapply(rownames(pairs), function(pw){
                    x = setNames(rep(0, K), id.arm); x[pairs[pw,1]] = 1; x[pairs[pw,2]] = -1; x}))%*%mx.mu_beta
target.group    = setNames(pairs[,2], rownames(pairs))

# distribution parameters per case (T1, then T2, T3 and T4 compared to T1), one row of coef.mu per configuration,
# i.e. means (1, 1, 1, 1), (1.4049, 1, 1, 1), (1.4049, 1.4049, 1, 1) and (1.4049, 1.4049, 1.4049, 1)
mu.no = rbind(Theta0 = c(1, 0, 0, 0),
              Theta1 = c(1.4049, -0.4049, -0.4049, -0.4049),
              Theta2 = c(1.4049, 0, -0.4049, -0.4049),
              Theta3 = c(1.4049, 0, 0, -0.4049))
mu.ga = rbind(Theta0 = c(0, 0, 0, 0),
              Theta1 = c(log(1.4049), -log(1.4049), -log(1.4049), -log(1.4049)),
              Theta2 = c(log(1.4049), 0, -log(1.4049), -log(1.4049)),
              Theta3 = c(log(1.4049), 0, 0, -log(1.4049)))
par_case = list(known     = list(var = rNO, coef.mu = mu.no, coef.sigma = c(0, 0, 0, 0)),
                estimated = list(var = rNO, coef.mu = mu.no, coef.sigma = c(0, 0, 0, 0)),
                hetero    = list(var = rNO, coef.mu = mu.no, coef.sigma = c(0, log(1.25), log(1.5), log(1.875))),
                TF        = list(var = rTF, coef.mu = mu.no, coef.sigma = c(log(sqrt(3/5)), 0, 0, 0), coef.nu = log(5)),
                GA        = list(var = rGA, coef.mu = mu.ga, coef.sigma = c(0, 0, 0, 0)))

stats.pw.fun = function(data, outcome, group, m.k, pairs, type = "z", sigma = 1){
    y    = data[,outcome]
    g    = data[,group]
    ybar = tapply(y, g, mean)
    nk   = table(g)
    s2   = tapply(y, g, var)
    v    = switch(type,
                  z     = sigma^2*(1/nk[pairs[,1]]+1/nk[pairs[,2]]),
                  t     = sum((nk-1)*s2)/sum(nk-1)*(1/nk[pairs[,1]]+1/nk[pairs[,2]]),
                  welch = s2[pairs[,1]]/nk[pairs[,1]]+s2[pairs[,2]]/nk[pairs[,2]])
    z    = (ybar[pairs[,1]]-ybar[pairs[,2]])/sqrt(v)
    z[!(is.element(pairs[,1], names(m.k)) & is.element(pairs[,2], names(m.k)))] = NA
    as.vector(z)
}
eff.trial.gs.fun = function(eff.target, loser, arms){length(setdiff(arms, loser[eff.target])) <= 1}
fut.arm.gs.fun = function(stats, look, active, u, ustar, pairs){
    p       = pairs[active,,drop=FALSE]
    ok      = !is.na(stats)
    cross   = ok & stats > u[look]
    arms    = setdiff(unique(c(p[ok,1], p[ok,2])), p[cross,2])
    rem     = ok & is.element(p[,1], arms) & is.element(p[,2], arms)
    similar = ustar[look] > 0 & length(arms) >= 2 & all(abs(stats[rem]) < ustar[look])
    rep(similar, length(stats)) & !cross
}
fut.trial.gs.fun = function(fut.target){any(fut.target)}
run.fun = function(par, theta, test){
    mamss(model             = list(y ~ group, sigma.formula = ~ group),
          var               = list(y = par$var, group = alloc.fixed),
          coef.mu           = par$coef.mu[theta,],
          coef.sigma        = par$coef.sigma,
          coef.nu           = par$coef.nu,
          which             = C,
          R                 = 10000,
          m.kj              = m.kj,
          stats             = stats.pw.fun,
          stats.control     = list(pairs = pairs, type = test, sigma = sigma0),
          eff.arm           = eff.arm.simple,
          eff.arm.control   = list(lim = u),
          eff.trial         = eff.trial.gs.fun,
          eff.trial.control = list(loser = target.group, arms = id.arm),
          fut.arm           = fut.arm.gs.fun,
          fut.arm.control   = list(u = u, ustar = ustar, pairs = pairs),
          fut.trial         = fut.trial.gs.fun,
          target.group      = target.group,
          H0                = FALSE)
}
oc.fun = function(sim, mu){
    type = sim$H1$decision$type
    rej  = matrix(is.element(type, c(1,3)), nrow = nrow(type), dimnames = dimnames(type))
    tie  = mu[match(pairs[,1], id.arm)]==mu[match(pairs[,2], id.arm)]
    surv = apply(rej, 2, function(r){setdiff(id.arm, target.group[r])})
    best = id.arm[mu==max(mu)]
    c(fwer  = mean(colSums(rej[tie,,drop=FALSE]) > 0),
      power = if(length(best)==1){mean(sapply(surv, function(s){identical(s, best)}))}else{NA},
      EN    = mean(rowSums(sim$H1$sample$recruited)))
}
```

Thus, for case 1 (`par_case$known`) for example, we have:

- `var = rNO`: normal outcome,
- `coef.mu`: mean of T1, and differences T2-T1, T3-T1 and T4-T1, with
  one row per configuration: (1, 0, 0, 0) under $\Theta_{0}$, (1.405,
  -0.405, -0.405, -0.405) under $\Theta_{1}$, (1.405, 0, -0.405, -0.405)
  under $\Theta_{2}$ and (1.405, 0, 0, -0.405) under $\Theta_{3}$ (for
  the gamma, `mu.ga` gives the same differences on the log scale),
- `coef.sigma = c(0, 0, 0, 0)`: standard deviation of 1 in T1 (log link:
  log(1) = 0), and no difference in T2 to T4.

The operating characteristics of the design (81 participants per arm and
stage) are obtained with 10,000 trials per case, test and configuration
(FWER under $\Theta_{0}$ to $\Theta_{3}$, power under $\Theta_{1}$, E(N)
under $\Theta_{0}$ to $\Theta_{3}$) as follows:

``` r
id.case = data.frame(case = c("known", rep(c("estimated", "hetero", "TF", "GA"), each = 2)),
                     test = c("z", rep(c("t", "welch"), 4)))
res = NULL
for(cw in 1:nrow(id.case)){# cw=1
    parw = par_case[[id.case$case[cw]]]
    ocw  = sapply(rownames(Theta), function(hw){oc.fun(run.fun(parw, hw, id.case$test[cw]), Theta[hw,])})
    res  = rbind(res, c(ocw["fwer",], ocw["power", "Theta1"], ocw["EN",]))
    }# end cw
colnames(res) = c(paste0("fwer", 0:3), "power", paste0("EN", 0:3))
cbind(id.case, round(res[,1:5], 3), round(res[,6:9], 1))
#        case  test fwer0 fwer1 fwer2 fwer3 power   EN0   EN1   EN2   EN3
# 1     known     z 0.050 0.010 0.012 0.028 0.901 750.8 646.8 629.9 672.6
# 2 estimated     t 0.051 0.011 0.013 0.028 0.903 750.7 645.7 628.3 672.4
# 3 estimated welch 0.052 0.011 0.014 0.029 0.903 750.4 644.2 626.8 671.6
# 4    hetero     t 0.061 0.033 0.018 0.014 0.391 746.6 833.9 790.9 761.0
# 5    hetero welch 0.053 0.013 0.016 0.030 0.469 749.3 775.3 788.3 799.1
# 6        TF     t 0.050 0.009 0.012 0.026 0.900 751.1 643.1 628.2 670.4
# 7        TF welch 0.050 0.009 0.012 0.027 0.897 751.4 641.2 625.6 669.2
# 8        GA     t 0.051 0.004 0.022 0.037 0.776 749.0 701.2 709.7 741.7
# 9        GA welch 0.050 0.011 0.013 0.026 0.690 748.8 753.9 718.8 719.9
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

FWER under $\Theta_{0}$ to $\Theta_{3}$, power under $\Theta_{1}$ and
expected sample size E(N) under $\Theta_{0}$ to $\Theta_{3}$, with
10,000 trials per case:

| Case                               | Test  | FWER $\Theta_{0}$ | FWER $\Theta_{1}$ | FWER $\Theta_{2}$ | FWER $\Theta_{3}$ | Power | E(N) $\Theta_{0}$ | E(N) $\Theta_{1}$ | E(N) $\Theta_{2}$ | E(N) $\Theta_{3}$ |
|:-----------------------------------|:------|------------------:|------------------:|------------------:|------------------:|------:|------------------:|------------------:|------------------:|------------------:|
| Target                             | –     |              0.05 |            ≤ 0.05 |            ≤ 0.05 |            ≤ 0.05 |  0.90 |                 – |                 – |                 – |                 – |
| Greenstreet et al. (2025), Table 3 | –     |             0.050 |                 – |                 – |                 – | 0.900 |             749.9 |             647.5 |             629.7 |             669.9 |
| 1/ known                           | z     |             0.050 |             0.010 |             0.012 |             0.028 | 0.901 |             750.8 |             646.8 |             629.9 |             672.6 |
| 2/ estimated                       | t     |             0.051 |             0.011 |             0.013 |             0.028 | 0.903 |             750.7 |             645.7 |             628.3 |             672.4 |
| 2/ estimated                       | Welch |             0.052 |             0.011 |             0.014 |             0.029 | 0.903 |             750.4 |             644.2 |             626.8 |             671.6 |
| 3/ heteroscedastic                 | t     |             0.061 |             0.033 |             0.018 |             0.014 | 0.391 |             746.6 |             833.9 |             790.9 |             761.0 |
| 3/ heteroscedastic                 | Welch |             0.053 |             0.013 |             0.016 |             0.030 | 0.469 |             749.3 |             775.3 |             788.3 |             799.1 |
| 4/ TF                              | t     |             0.050 |             0.009 |             0.012 |             0.026 | 0.900 |             751.1 |             643.1 |             628.2 |             670.4 |
| 4/ TF                              | Welch |             0.050 |             0.009 |             0.012 |             0.027 | 0.897 |             751.4 |             641.2 |             625.6 |             669.2 |
| 5/ gamma                           | t     |             0.051 |             0.004 |             0.022 |             0.037 | 0.776 |             749.0 |             701.2 |             709.7 |             741.7 |
| 5/ gamma                           | Welch |             0.050 |             0.011 |             0.013 |             0.026 | 0.690 |             748.8 |             753.9 |             718.8 |             719.9 |

We can note that

- **Design assumptions** (case 1): the simulation reproduces Table 3 of
  Greenstreet et al. (2025).
- **Estimated standard deviation** (case 2): with 81 participants per
  arm and stage, estimating $\sigma_{0}$ makes no practical difference,
  for both the t and Welch statistics.
- **Heteroscedasticity** (case 3): the pooled t statistics inflate the
  FWER (0.061 under $\Theta_{0}$), while the Welch statistics control it
  (0.053); in both cases the power drops (0.39, 0.47) and E(N) increases
  under $\Theta_{1}$ to $\Theta_{3}$ (compared to case 1).
- **t-family** (case 4): the results are close to those of normal data.
- **Gamma** (case 5): the FWER under $\Theta_{0}$ is controlled for both
  statistics (0.051, 0.050), but the power drops (0.78 with t, 0.69 with
  Welch) and E(N) increases under $\Theta_{1}$ to $\Theta_{3}$ (compared
  to case 1), the effective arm having the largest standard deviation
  ($1.405\sigma_{0}$).

## References

Greenstreet, Peter, Thomas Jaki, Alun Bedding, and Pavel Mozgunov. 2025.
“A Multi-Arm Multi-Stage Design for Trials with All Pairwise Testing.”

Whitehead, John. 1997. *The Design and Analysis of Sequential Clinical
Trials*. Revised second. Chichester: Wiley.
