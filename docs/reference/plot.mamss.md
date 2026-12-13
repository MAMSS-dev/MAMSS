# Plot function for 'MAMSS' outputs

Plot for objects of class 'mamss'

## Usage

``` r
# S3 method for class 'mamss'
plot(
  x,
  which = 1:6,
  ask = TRUE,
  hypothesis = ifelse(is.null(x$H1), "H0", "H1"),
  title = TRUE,
  legend = TRUE,
  ess = TRUE,
  percentage = TRUE,
  beta = TRUE,
  col = c("#008B0040", "#8B3A3A40", "#8B897040", "#FF990075"),
  smooth = 1,
  ...
)
```

## Arguments

- x:

  An object of class 'mamss' (i.e., output of the function
  [mamss](https://mamss-dev.github.io/MAMSS/reference/mamss.md)).

- which:

  A vector of integers indicating which plots to display, with options 1
  (barplot of the frequency of stopping at each look), 2 and 3 (boxplots
  of the total and per group number of recruited and observed
  participants, respectively, in the Monte Carlo trials), 4 and 5
  (violin plots of the number of recruited and observed participants per
  group, respectively, the Monte Carlo trials being colour-coded
  according to their outcome) and 6 (for each target parameter, the
  estimate of each Monte Carlo trial at the look the corresponding arm
  was stopped, as a function of the number of recruited participants).
  Observed participants are the recruited participants who did not drop
  out (see argument `dropout` of
  [mamss](https://mamss-dev.github.io/MAMSS/reference/mamss.md));
  without dropout, plots 3 and 5 are identical to plots 2 and 4. Plot 6
  requires `extended` \> 1 in
  [mamss](https://mamss-dev.github.io/MAMSS/reference/mamss.md) (it is
  skipped with a message otherwise). Default `which = 1:6`.

- ask:

  A [logical](https://rdrr.io/r/base/logical.html) indicating if the
  user should be asked before each plot is displayed (default `TRUE`,
  set to `FALSE` when a single plot is requested).

- hypothesis:

  A character string indicating which hypothesis to use for analyses
  considering both "H0" and "H1", with options "H1" (default when
  available) and "H0".

- title:

  Either a [logical](https://rdrr.io/r/base/logical.html) indicating if
  a title should be added or a string (of class
  [character](https://rdrr.io/r/base/character.html)) indicating the
  title to be added. If `title` equals `TRUE` (default), the title
  'Under 'H1' or 'Under 'H0' (depending on the argument `hypothesis`) is
  added to the outer margin of the plot. No outer margin space is added
  if `title = FALSE`.

- legend:

  Either a [logical](https://rdrr.io/r/base/logical.html) (default
  `TRUE`) indicating if a legend should be added at the bottom of plots
  4, 5 and 6, or a list with optional elements `height` (relative height
  of the legend panel, default 0.15), `cex` (default 1) and `pt` (point
  size, default 2).

- ess:

  Either a [logical](https://rdrr.io/r/base/logical.html) (default
  `TRUE`) indicating if the expected sample size (ESS) should be
  displayed in plots 1, 4, 5 and 6, or a list with optional elements
  `col` (default "blue"), `cex` (default 1) and `bg` (background colour
  of the label in plots 4 and 5, default "#FFD70070").

- percentage:

  Either a [logical](https://rdrr.io/r/base/logical.html) (default
  `TRUE`) indicating if percentages should be displayed above the bars
  of plot 1, or a list with optional elements `col` (default "violet")
  and `cex` (default 1).

- beta:

  Either a [logical](https://rdrr.io/r/base/logical.html) (default
  `TRUE`) indicating if a horizontal line at the true value of the
  target parameter should be added to plot 6, or a list with optional
  elements `col` (default "blue"), `lwd` (default 1.5) and `lty`
  (default 1).

- col:

  a vector of length 4 specifying the colour respectively assigned to i/
  efficacy, ii/ futility, iii/ neither or iv/ both when color-coding
  trials in plots 4, 5 and 6. Default to
  c("#008B0040","#8B3A3A40","#8B897040","#FF990075") where the 2 last
  digits of the long hexadecimal strings specify the level of
  translucency. Refer to the Section 'colour specification' in
  [par](https://rdrr.io/r/graphics/par.html) for details. If the length
  of `col` equals 1, the same colour is used for all cases. The 3rd
  colour is also used for the bars of plot 1 and the boxplots of plots 2
  and 3.

- smooth:

  the standard deviation of the Gaussian kernel used for the violin
  plots (plots 4 and 5), passed as argument `bw` to
  [density](https://rdrr.io/r/stats/density.html). Default `smooth = 1`.

- ...:

  Additional arguments affecting the plot produced, like ylim and ylab.

## Value

Generates graphical displays of results for objects of class 'mamss'.

## Details

The estimates displayed in plot 6 are obtained by fitting, with
[gamlss](https://rdrr.io/pkg/gamlss/man/gamlss.html), the model used to
generate the data to the observed participants at the look each target
parameter was stopped (see argument `extended` of
[mamss](https://mamss-dev.github.io/MAMSS/reference/mamss.md)). The
decisions are based on the test statistics returned by `stats`, not on
these estimates. To reduce overlap, points are jittered by uniform noise
spanning 2% of the y-axis (plots 4 and 5) or of the width of each target
parameter's block (plot 6). Plot 6 shows the target parameters side by
side in a single panel; horizontal bars show, per sample size, the mean
of the estimates of the trials stopped for efficacy and for futility
(values on their right), and the true values of the target parameters
are marked on the right axis.

## See also

[`mamss()`](https://mamss-dev.github.io/MAMSS/reference/mamss.md), the
function generating S3 objects of class 'mamss'.

## Examples

``` r
sim = mamss(model = outcome ~ intervention,
            var = list(outcome = rNO, intervention = alloc.fixed),
            coef.mu = c(0, 0.5, 0), coef.sigma = 0, which = 2:3, R = 100,
            n.kj = rbind(Control = c(42, 84), T1 = c(42, 84), T2 = c(42, 84)),
            stats = stats.ztest, stats.control = list(sigma = 1),
            eff.arm = eff.arm.simple, eff.arm.control = list(lim = c(2.731, 1.931)),
            eff.trial = eff.trial.any,
            fut.arm = fut.arm.simple, fut.arm.control = list(lim = c(0, 1.931)),
            computation = "sequential")
#>     Initialisation
#>     Evaluation of H1
#>     Evaluation of H0
#>     Results
plot(sim, which = 1)

plot(sim, which = 2)

plot(sim, which = 4)

sim2 = mamss(model = outcome ~ intervention,
            var = list(outcome = rNO, intervention = alloc.fixed),
            coef.mu = c(0, 0.5, 0), coef.sigma = 0, which = 2:3, R = 50,
            n.kj = rbind(Control = c(42, 84), T1 = c(42, 84), T2 = c(42, 84)),
            stats = stats.ztest, stats.control = list(sigma = 1),
            eff.arm = eff.arm.simple, eff.arm.control = list(lim = c(2.731, 1.931)),
            eff.trial = eff.trial.any,
            fut.arm = fut.arm.simple, fut.arm.control = list(lim = c(0, 1.931)),
            dropout = dropout.logit,
            dropout.control = list(formula = ~ 1, coef = qlogis(0.1)),
            computation = "sequential", extended = 2)
#>     Initialisation
#>     Evaluation of H1
#>     Evaluation of H0
#>     Results
plot(sim2, which = 3)

plot(sim2, which = 5)

plot(sim2, which = 6)
```
