# 'MAMSS' R package <img src="man/figures/logo.png" align="right" height="139" alt="" />

## Package description

**MAMSS** (*Multi-Arm Multi-Stage Trial Simulator*) is a flexible Monte Carlo simulation framework for designing, evaluating, and performing sensitivity analyses and sample size calculations for clinical trials across single-stage (fixed), group-sequential, and Multi-Arm Multi-Stage (MAMS) designs with a shared control, all pairwise comparisons or any contrast of interest.

MAMSS can be used in two main ways:

1. **Design evaluation and sensitivity analysis:** Estimate operating characteristics (such as family-wise error rate (FWER), power, expected sample size, estimation bias, and stage-wise stopping probabilities) for any (frequentist) design, whether self-defined or obtained from specialist R packages or publications, thus allowing users to verify published designs and test their robustness when standard assumptions are violated (e.g., unknown or unequal variances, overdispersion, non-normality, or covariate effects).
2. **Simulation-based sample size determination:** Determine required sample sizes in standard or complex Multi-Arm Multi-Stage settings where analytical formulas are unavailable, approximate, or rely on assumptions users wish to relax.

## Key features

* **Broad design & hypothesis coverage:** Supports single-stage (fixed), two-arm group-sequential, and multi-arm multi-stage trials with a shared control, all pairwise comparisons or any comparison defined by contrasts, testing superiority, non-inferiority, and equivalence hypotheses.
* **Flexible endpoint generation via `gamlss`:** Simulates responses from Generalised Additive Models for Location, Scale and Shape (`gamlss` / `gamlss.dist`), covering continuous, binary, count (e.g., Poisson, negative binomial), and time-to-event (e.g., Weibull / Cox regression) outcomes, with support for covariate adjustment (e.g., ANCOVA), heteroscedasticity, and alternative shape parameters.
* **Modular, customisable architecture:** Users can supply custom data-generating models, test statistics, and arm- or trial-level adaptation rules—including early stopping for efficacy or futility, drop-the-losers, and simultaneous stopping rules.
* **End-to-end simulation utilities:** Provides dedicated `summary()` and `plot()` methods for inspecting operating characteristics alongside utilities for combining distributed simulation outputs.
* **Parallel and cluster computation:** Designed for fast execution via built-in parallelisation on local PCs/Macs as well as high-performance computing (HPC) clusters.


## Vignettes and example designs

Explore the documentation by topic (the tags `[S]`, `[NI]` and `[E]` respectively denote *Superiority*, *Non-Inferiority* and *Equivalence*):

| Category | Design / Topic | Vignette | Source |
| :--- | :--- | :--- | :--- |
| **General** | Core components of a `MAMSS` simulation | [MAMSS ingredients](articles/web_only/ingredients.html) |  |
| | Specifying outcome models with `gamlss` | [gamlss distributions](articles/web_only/gamlss.html) |  |
| | Running simulations across cores and HPC clusters | [Parallel and cluster computation](articles/web_only/parallelisation.html) |  |
| **Sample size determination** | Two-arm single-stage difference in means `[S]` | [Gaussian SSD](articles/web_only/ssc-gaussian.html) |  |
| | Three-arm three-stage Cox regression `[S]` | [Weibull / Cox SSD](articles/web_only/ssc-weibull.html) | <span style="color:#C04000"><i>[1]</i></span> |
| **Multi-Arm Single-Stage (Fixed)** | Shared control — Continuous endpoint (Dunnett test) `[S]` | [Dunnett test](articles/web_only/mass-dunnett.html) | <span style="color:#C04000"><i>[1]</i></span> <span style="color:#C04000"><i>[2]</i></span> <span style="color:#C04000"><i>[3]</i></span> <span style="color:#C04000"><i>[4]</i></span> <span style="color:#C04000"><i>[5]</i></span> |
| | Shared control — Count endpoint (negative binomial) `[NI]` | [Negative binomial NI](articles/web_only/ni-negbin.html) | <span style="color:#C04000"><i>[6]</i></span> <span style="color:#C04000"><i>[7]</i></span> |
| | All pairwise comparisons — Continuous endpoint `[S]` | [All pairwise contrasts](articles/web_only/mass-pairwise.html) | <span style="color:#C04000"><i>[4]</i></span> <span style="color:#C04000"><i>[8]</i></span> <span style="color:#C04000"><i>[9]</i></span> <span style="color:#C04000"><i>[10]</i></span> |
| **Two-Arm Multi-Stage (Group-Sequential)** | Binary endpoint `[S+E]` | [GSD binary](articles/web_only/gsd-binary.html) | <span style="color:#C04000"><i>[11]</i></span> <span style="color:#C04000"><i>[12]</i></span> <span style="color:#C04000"><i>[13]</i></span> |
| | Count endpoint `[S]` | [GSD count](articles/web_only/gsd-count.html) | <span style="color:#C04000"><i>[6]</i></span> |
| | Continuous endpoint `[S+E]` | [GSD continuous](articles/web_only/gsd-continuous.html) | <span style="color:#C04000"><i>[13]</i></span> <span style="color:#C04000"><i>[14]</i></span> <span style="color:#C04000"><i>[15]</i></span> |
| **Multi-Arm Multi-Stage** | Shared control — Binary endpoints `[S]` | [MAMS binary](articles/web_only/mams-binary.html) | <span style="color:#C04000"><i>[16]</i></span> |
| | Shared control — Count endpoints `[S]` | [MAMS count](articles/web_only/mams-count.html) | <span style="color:#C04000"><i>[16]</i></span> |
| | Shared control — Continuous (Drop-The-Losers) `[S]` | [MAMS Drop-The-Losers](articles/web_only/mams-dtl.html) | <span style="color:#C04000"><i>[1]</i></span> <span style="color:#C04000"><i>[17]</i></span> |
| | Shared control — Continuous (Simultaneous stopping) `[S]` | [MAMS simultaneous](articles/web_only/mams-simultaneous.html) | <span style="color:#C04000"><i>[1]</i></span> <span style="color:#C04000"><i>[3]</i></span> <span style="color:#C04000"><i>[18]</i></span> |
| | Shared control — Continuous (Simultaneous stopping, ANCOVA) `[S]` | [MAMS ANCOVA](articles/web_only/ancova.html) | <span style="color:#C04000"><i>[1]</i></span> <span style="color:#C04000"><i>[19]</i></span> |
| | All pairwise comparisons — MAMSAP `[S]` | [MAMSAP](articles/web_only/mams-mamsap.html) | <span style="color:#C04000"><i>[18]</i></span> <span style="color:#C04000"><i>[20]</i></span> |

## References

::: {style="font-size: 0.8em"}
<span style="color:#C04000"><i>[1]</i></span> Jaki T, Pallmann P, Magirr D (2019). The R package <span style="color:#9400D3"><b>MAMS</b></span> for designing multi-arm multi-stage clinical trials. *Journal of Statistical Software*, 88(4), 1–25. <https://doi.org/10.18637/jss.v088.i04> \
<span style="color:#C04000"><i>[2]</i></span> Dunnett CW (1955). A multiple comparison procedure for comparing several treatments with a control. *Journal of the American Statistical Association*, 50(272), 1096–1121. <https://doi.org/10.1080/01621459.1955.10501294> \
<span style="color:#C04000"><i>[3]</i></span> Magirr D, Jaki T, Whitehead J (2012). A generalized Dunnett test for multi-arm multi-stage clinical studies with treatment selection. *Biometrika*, 99(2), 494–501. <https://doi.org/10.1093/biomet/ass002> \
<span style="color:#C04000"><i>[4]</i></span> Genz A, Bretz F (2009). *Computation of Multivariate Normal and t Probabilities*. Lecture Notes in Statistics 195. Springer, Heidelberg. <https://doi.org/10.1007/978-3-642-01689-9> \
<span style="color:#C04000"><i>[5]</i></span> Welch BL (1947). The generalization of 'Student's' problem when several different population variances are involved. *Biometrika*, 34(1/2), 28–35. <https://doi.org/10.2307/2332510> \
<span style="color:#C04000"><i>[6]</i></span> Wassmer G, Pahlke F (2026). <span style="color:#9400D3"><b>rpact</b></span>: Confirmatory Adaptive Clinical Trial Design and Analysis. R package version 5.0.0. <https://doi.org/10.32614/CRAN.package.rpact> \
<span style="color:#C04000"><i>[7]</i></span> Friede T, Schmidli H (2010). Blinded sample size reestimation with negative binomial counts in superiority and non-inferiority trials. *Methods of Information in Medicine*, 49(6), 618–624. <https://doi.org/10.3414/ME09-02-0060> \
<span style="color:#C04000"><i>[8]</i></span> Tukey JW (1953). The problem of multiple comparisons. Unpublished manuscript, Princeton University. \
<span style="color:#C04000"><i>[9]</i></span> Burnett T, Jaki T (2026). Making all pairwise comparisons in multi-arm clinical trials without control treatment. *Biometrics*, 82(1), ujag048. \
<span style="color:#C04000"><i>[10]</i></span> Marcus R, Peritz E, Gabriel KR (1976). On closed testing procedures with special reference to ordered analysis of variance. *Biometrika*, 63(3), 655–660. <https://doi.org/10.1093/biomet/63.3.655> \
<span style="color:#C04000"><i>[11]</i></span> Anderson K (2026). <span style="color:#9400D3"><b>gsDesign</b></span>: Group Sequential Design. R package version 3.11.0. https://CRAN.R-project.org/package=gsDesign \
<span style="color:#C04000"><i>[12]</i></span> Law M (2023). <span style="color:#9400D3"><b>curtailment</b></span>: Finds Binary Outcome Designs Using Stochastic Curtailment. R package version 0.2.6. https://CRAN.R-project.org/package=curtailment \
<span style="color:#C04000"><i>[13]</i></span> Lu K (2026). <span style="color:#9400D3"><b>lrstat</b></span>: Power and Sample Size Calculation for Non-Proportional Hazards and Beyond. R package version 0.3.4. https://CRAN.R-project.org/package=lrstat \
<span style="color:#C04000"><i>[14]</i></span> Wason JMS (2015). <span style="color:#9400D3"><b>OptGS</b></span>: An R package for finding near-optimal group-sequential designs. *Journal of Statistical Software*, 66(2), 1–13. <https://doi.org/10.18637/jss.v066.i02> \
<span style="color:#C04000"><i>[15]</i></span> Whitehead J, Valdés-Márquez E, Lissmats A (2009). A simple two-stage design for quantitative responses with application to a study in diabetic neuropathic pain. *Pharmaceutical Statistics*, 8(2), 125–135. \
<span style="color:#C04000"><i>[16]</i></span> Grayling MJ, Wason JMS (2020). A web application for the design of multi-arm clinical trials. *BMC Cancer*, 20, 80. <https://doi.org/10.1186/s12885-020-6525-0>. Reference of the R package <span style="color:#9400D3"><b>multiarm</b></span> (version 0.13.5). \
<span style="color:#C04000"><i>[17]</i></span> Wason J, Stallard N, Bowden J, Jennison C (2017). A multi-stage drop-the-losers design for multi-arm clinical trials. *Statistical Methods in Medical Research*, 26(1), 508–524. <https://doi.org/10.1177/0962280214550759> \
<span style="color:#C04000"><i>[18]</i></span> Whitehead J (1997). *The Design and Analysis of Sequential Clinical Trials*. Revised second edition. Wiley, Chichester. \
<span style="color:#C04000"><i>[19]</i></span> Zhang S, Paul J, Nantha-Aree M, Buckley N, Shahzad U, Cheng J, DeBeer J, Winemaker M, Wismer D, Punthakee D, Avram V, Thabane L (2014). Empirical comparison of four baseline covariate adjustment methods in analysis of continuous outcomes in randomized controlled trials. *Clinical Epidemiology*, 6, 227–235. \
<span style="color:#C04000"><i>[20]</i></span> Greenstreet P, Jaki T, Bedding A, Mozgunov P (2025). A multi-arm multi-stage design for trials with all pairwise testing. arXiv:2502.07013.
:::

## Installation instructions

To install the development version of the `MAMSS` package from GitHub, run:

```r
install.packages("pak")
pak::pak("MAMSS-dev/MAMSS")
```
