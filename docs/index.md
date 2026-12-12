# ‘MAMSS’ R package

## Package description

MAMSS - Multi-Arm Multi-Stage Trial Simulator - provides a flexible
structure for the fast simulation of MAMS adaptive designs for clinical
trials.

This package can be used to define and evaluate the operating
characteristics of MAMS designs, with limits defined via the ‘MAMS’
package, for various different types of primary outcomes (e.g., those
that follow a normal, binary, Poisson or negative binomial distribution)
and can incorporate the most common types of adaptations: stopping
treatments (or the entire trial) for efficacy or futility based on
user-defined adaptation rules.

Other important features of this highly modular package include:
parallel processing, customisability, use on a cluster computer or
PC/Mac, and adjustment for covariates.

## Installation instructions

To install the development version of the MAMSS package from GitHub, run

``` r
install.packages("pak")
pak::pak("dlc48/MAMSS")
```
