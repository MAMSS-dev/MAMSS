# MAMSS: Simulation of Multi-Arm Multi-Stage Trials

A flexible Monte Carlo simulation framework for designing, evaluating,
and performing sensitivity analyses and sample size calculations for
clinical trials across single-stage (fixed), group-sequential, and
Multi-Arm Multi-Stage (MAMS) designs with a shared control, all pairwise
comparisons or any contrast of interest. Trial responses are generated
from Generalised Additive Models for Location, Scale and Shape via
'gamlss' (Rigby and Stasinopoulos, 2005,
[doi:10.1111/j.1467-9876.2005.00510.x](https://doi.org/10.1111/j.1467-9876.2005.00510.x)
), supporting continuous, binary, count, and time-to-event endpoints as
well as covariate adjustment, unequal variances or shape parameters,
unknown variance, and misspecified conditional distributions. Modular,
user-definable test statistics and arm- or trial-level stopping rules
support superiority, non-inferiority, and equivalence hypotheses,
enabling users to reproduce and stress-test existing designs and
estimate family-wise error rate, power, expected sample size, estimation
bias, and stopping probabilities with built-in parallel and cluster
computing support.

## See also

Useful links:

- <https://github.com/MAMSS-dev/MAMSS>

## Author

**Maintainer**: Dominique-Laurent Couturier
<dominique.couturier@mrc-bsu.cam.ac.uk>
([ORCID](https://orcid.org/0000-0001-5774-5036))

Authors:

- Dominique-Laurent Couturier <dominique.couturier@mrc-bsu.cam.ac.uk>
  ([ORCID](https://orcid.org/0000-0001-5774-5036))

- Rainer Puhr

- Nikita Mozgunov ([ORCID](https://orcid.org/0000-0003-0941-718X))

- Thomas Jaki ([ORCID](https://orcid.org/0000-0002-1096-188X))
