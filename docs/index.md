# ‘MAMSS’ R package

## Package description

**MAMSS** (*Multi-Arm Multi-Stage Trial Simulator*) is a flexible Monte
Carlo simulation framework for designing, evaluating, and performing
sensitivity analyses and sample size calculations for clinical trials
across single-stage (fixed), group-sequential, and Multi-Arm Multi-Stage
(MAMS) designs with a shared control, all pairwise comparisons or any
contrast of interest.

MAMSS can be used in two main ways:

1.  **Design evaluation and sensitivity analysis:** Estimate operating
    characteristics (such as family-wise error rate (FWER), power,
    expected sample size, estimation bias, and stage-wise stopping
    probabilities) for any (frequentist) design, whether self-defined or
    obtained from specialist R packages or publications, thus allowing
    users to verify published designs and test their robustness when
    standard assumptions are violated (e.g., unknown or unequal
    variances, overdispersion, non-normality, or covariate effects).
2.  **Simulation-based sample size determination:** Determine required
    sample sizes in standard or complex Multi-Arm Multi-Stage settings
    where analytical formulas are unavailable, approximate, or rely on
    assumptions users wish to relax.

## Key features

- **Broad design & hypothesis coverage:** Supports single-stage (fixed),
  two-arm group-sequential, and multi-arm multi-stage trials with a
  shared control, all pairwise comparisons or any comparison defined by
  contrasts, testing superiority, non-inferiority, and equivalence
  hypotheses.
- **Flexible endpoint generation via `gamlss`:** Simulates responses
  from Generalised Additive Models for Location, Scale and Shape
  (`gamlss` / `gamlss.dist`), covering continuous, binary, count (e.g.,
  Poisson, negative binomial), and time-to-event (e.g., Weibull / Cox
  regression) outcomes, with support for covariate adjustment (e.g.,
  ANCOVA), heteroscedasticity, and alternative shape parameters.
- **Modular, customisable architecture:** Users can supply custom
  data-generating models, test statistics, and arm- or trial-level
  adaptation rules—including early stopping for efficacy or futility,
  drop-the-losers, and simultaneous stopping rules.
- **End-to-end simulation utilities:** Provides dedicated
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods for
  inspecting operating characteristics alongside utilities for combining
  distributed simulation outputs.
- **Parallel and cluster computation:** Designed for fast execution via
  built-in parallelisation on local PCs/Macs as well as high-performance
  computing (HPC) clusters.

## Vignettes and example designs

Explore the documentation by topic (the tags `[S]`, `[NI]` and `[E]`
respectively denote *Superiority*, *Non-Inferiority* and *Equivalence*):

| Category                                   | Design / Topic                                                    | Vignette                                                                                                   | Source                                  |
|:-------------------------------------------|:------------------------------------------------------------------|:-----------------------------------------------------------------------------------------------------------|:----------------------------------------|
| **General**                                | Core components of a `MAMSS` simulation                           | [MAMSS ingredients](https://mamss-dev.github.io/MAMSS/articles/web_only/ingredients.md)                    |                                         |
|                                            | Specifying outcome models with `gamlss`                           | [gamlss distributions](https://mamss-dev.github.io/MAMSS/articles/web_only/gamlss.md)                      |                                         |
|                                            | Running simulations across cores and HPC clusters                 | [Parallel and cluster computation](https://mamss-dev.github.io/MAMSS/articles/web_only/parallelisation.md) |                                         |
| **Sample size determination**              | Two-arm single-stage difference in means `[S]`                    | [Gaussian SSD](https://mamss-dev.github.io/MAMSS/articles/web_only/ssc-gaussian.md)                        |                                         |
|                                            | Three-arm three-stage Cox regression `[S]`                        | [Weibull / Cox SSD](https://mamss-dev.github.io/MAMSS/articles/web_only/ssc-weibull.md)                    | *\[1\]*                                 |
| **Multi-Arm Single-Stage (Fixed)**         | Shared control — Continuous endpoint (Dunnett test) `[S]`         | [Dunnett test](https://mamss-dev.github.io/MAMSS/articles/web_only/mass-dunnett.md)                        | *\[1\]* *\[2\]* *\[3\]* *\[4\]* *\[5\]* |
|                                            | Shared control — Count endpoint (negative binomial) `[NI]`        | [Negative binomial NI](https://mamss-dev.github.io/MAMSS/articles/web_only/ni-negbin.md)                   | *\[6\]* *\[7\]*                         |
|                                            | All pairwise comparisons — Continuous endpoint `[S]`              | [All pairwise contrasts](https://mamss-dev.github.io/MAMSS/articles/web_only/mass-pairwise.md)             | *\[4\]* *\[8\]* *\[9\]* *\[10\]*        |
| **Two-Arm Multi-Stage (Group-Sequential)** | Binary endpoint `[S+E]`                                           | [GSD binary](https://mamss-dev.github.io/MAMSS/articles/web_only/gsd-binary.md)                            | *\[11\]* *\[12\]* *\[13\]*              |
|                                            | Count endpoint `[S]`                                              | [GSD count](https://mamss-dev.github.io/MAMSS/articles/web_only/gsd-count.md)                              | *\[6\]*                                 |
|                                            | Continuous endpoint `[S+E]`                                       | [GSD continuous](https://mamss-dev.github.io/MAMSS/articles/web_only/gsd-continuous.md)                    | *\[13\]* *\[14\]* *\[15\]*              |
| **Multi-Arm Multi-Stage**                  | Shared control — Binary endpoints `[S]`                           | [MAMS binary](https://mamss-dev.github.io/MAMSS/articles/web_only/mams-binary.md)                          | *\[16\]*                                |
|                                            | Shared control — Count endpoints `[S]`                            | [MAMS count](https://mamss-dev.github.io/MAMSS/articles/web_only/mams-count.md)                            | *\[16\]*                                |
|                                            | Shared control — Continuous (Drop-The-Losers) `[S]`               | [MAMS Drop-The-Losers](https://mamss-dev.github.io/MAMSS/articles/web_only/mams-dtl.md)                    | *\[1\]* *\[17\]*                        |
|                                            | Shared control — Continuous (Simultaneous stopping) `[S]`         | [MAMS simultaneous](https://mamss-dev.github.io/MAMSS/articles/web_only/mams-simultaneous.md)              | *\[1\]* *\[3\]* *\[18\]*                |
|                                            | Shared control — Continuous (Simultaneous stopping, ANCOVA) `[S]` | [MAMS ANCOVA](https://mamss-dev.github.io/MAMSS/articles/web_only/ancova.md)                               | *\[1\]* *\[19\]*                        |
|                                            | All pairwise comparisons — MAMSAP `[S]`                           | [MAMSAP](https://mamss-dev.github.io/MAMSS/articles/web_only/mams-mamsap.md)                               | *\[18\]* *\[20\]*                       |

## References

*\[1\]* Jaki T, Pallmann P, Magirr D (2019). The R package **MAMS** for
designing multi-arm multi-stage clinical trials. *Journal of Statistical
Software*, 88(4), 1–25. <https://doi.org/10.18637/jss.v088.i04>  
*\[2\]* Dunnett CW (1955). A multiple comparison procedure for comparing
several treatments with a control. *Journal of the American Statistical
Association*, 50(272), 1096–1121.
<https://doi.org/10.1080/01621459.1955.10501294>  
*\[3\]* Magirr D, Jaki T, Whitehead J (2012). A generalized Dunnett test
for multi-arm multi-stage clinical studies with treatment selection.
*Biometrika*, 99(2), 494–501. <https://doi.org/10.1093/biomet/ass002>  
*\[4\]* Genz A, Bretz F (2009). *Computation of Multivariate Normal and
t Probabilities*. Lecture Notes in Statistics 195. Springer, Heidelberg.
<https://doi.org/10.1007/978-3-642-01689-9>  
*\[5\]* Welch BL (1947). The generalization of ‘Student’s’ problem when
several different population variances are involved. *Biometrika*,
34(1/2), 28–35. <https://doi.org/10.2307/2332510>  
*\[6\]* Wassmer G, Pahlke F (2026). **rpact**: Confirmatory Adaptive
Clinical Trial Design and Analysis. R package version 5.0.0.
<https://doi.org/10.32614/CRAN.package.rpact>  
*\[7\]* Friede T, Schmidli H (2010). Blinded sample size reestimation
with negative binomial counts in superiority and non-inferiority trials.
*Methods of Information in Medicine*, 49(6), 618–624.
<https://doi.org/10.3414/ME09-02-0060>  
*\[8\]* Tukey JW (1953). The problem of multiple comparisons.
Unpublished manuscript, Princeton University.  
*\[9\]* Burnett T, Jaki T (2026). Making all pairwise comparisons in
multi-arm clinical trials without control treatment. *Biometrics*,
82(1), ujag048.  
*\[10\]* Marcus R, Peritz E, Gabriel KR (1976). On closed testing
procedures with special reference to ordered analysis of variance.
*Biometrika*, 63(3), 655–660.
<https://doi.org/10.1093/biomet/63.3.655>  
*\[11\]* Anderson K (2026). **gsDesign**: Group Sequential Design. R
package version 3.11.0. <https://CRAN.R-project.org/package=gsDesign>  
*\[12\]* Law M (2023). **curtailment**: Finds Binary Outcome Designs
Using Stochastic Curtailment. R package version 0.2.6.
<https://CRAN.R-project.org/package=curtailment>  
*\[13\]* Lu K (2026). **lrstat**: Power and Sample Size Calculation for
Non-Proportional Hazards and Beyond. R package version 0.3.4.
<https://CRAN.R-project.org/package=lrstat>  
*\[14\]* Wason JMS (2015). **OptGS**: An R package for finding
near-optimal group-sequential designs. *Journal of Statistical
Software*, 66(2), 1–13. <https://doi.org/10.18637/jss.v066.i02>  
*\[15\]* Whitehead J, Valdés-Márquez E, Lissmats A (2009). A simple
two-stage design for quantitative responses with application to a study
in diabetic neuropathic pain. *Pharmaceutical Statistics*, 8(2),
125–135.  
*\[16\]* Grayling MJ, Wason JMS (2020). A web application for the design
of multi-arm clinical trials. *BMC Cancer*, 20, 80.
<https://doi.org/10.1186/s12885-020-6525-0>. Reference of the R package
**multiarm** (version 0.13.5).  
*\[17\]* Wason J, Stallard N, Bowden J, Jennison C (2017). A multi-stage
drop-the-losers design for multi-arm clinical trials. *Statistical
Methods in Medical Research*, 26(1), 508–524.
<https://doi.org/10.1177/0962280214550759>  
*\[18\]* Whitehead J (1997). *The Design and Analysis of Sequential
Clinical Trials*. Revised second edition. Wiley, Chichester.  
*\[19\]* Zhang S, Paul J, Nantha-Aree M, Buckley N, Shahzad U, Cheng J,
DeBeer J, Winemaker M, Wismer D, Punthakee D, Avram V, Thabane L (2014).
Empirical comparison of four baseline covariate adjustment methods in
analysis of continuous outcomes in randomized controlled trials.
*Clinical Epidemiology*, 6, 227–235.  
*\[20\]* Greenstreet P, Jaki T, Bedding A, Mozgunov P (2025). A
multi-arm multi-stage design for trials with all pairwise testing.
arXiv:2502.07013.

## Installation instructions

To install the development version of the `MAMSS` package from GitHub,
run:

``` r
install.packages("pak")
pak::pak("MAMSS-dev/MAMSS")
```
