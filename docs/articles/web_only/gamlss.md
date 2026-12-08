# gamlss distributions

The outcome of a **MAMSS** simulation is generated from a distribution
of the **gamlss.dist** package, specified as first element of argument
`var` of `mamss` via its random generation function (like `rNO` for the
normal distribution or `rBI` for the binomial distribution). Each
distribution has up to four parameters, `mu`, `sigma`, `nu` and `tau`,
each related to a linear predictor via a link function. The coefficients
of these linear predictors are given in arguments `coef.mu`,
`coef.sigma`, `coef.nu` and `coef.tau` of `mamss`, on the scale of the
link function.

The following table lists the distributions recognised by `mamss`, with

- the type of data they correspond to:
  - binary or binomial: binary outcomes or counts out of a known total
    (argument `bd` of the binomial distributions),
  - counts (N): non-negative integers,
  - proportions (0,1): real values between 0 and 1,
  - real line (R): real values,
  - positive real line (R+): positive real values,
- the default link function of each of their parameters (empty when the
  distribution does not have that parameter).

For example, the normal distribution `NO` has an identity link for `mu`
and a log link for `sigma`, so that `coef.sigma = log(7)` corresponds to
a standard deviation of 7 when `sigma.formula = ~1`.

| Distribution | Name                                                     | Data type               | mu       | sigma | nu          | tau         |
|:-------------|:---------------------------------------------------------|:------------------------|:---------|:------|:------------|:------------|
| BI           | Binomial                                                 | binary or binomial      | logit    |       |             |             |
| BB           | Beta Binomial                                            | binary or binomial      | logit    | log   |             |             |
| DBI          | Double Binomial                                          | binary or binomial      | logit    | log   |             |             |
| ZIBI         | Binomial Zero Inflated                                   | binary or binomial      | logit    | logit |             |             |
| ZABI         | Zero Adjusted Binomial                                   | binary or binomial      | logit    | logit |             |             |
| ZIBB         | Zero Inflated Beta Binomial                              | binary or binomial      | logit    | log   | logit       |             |
| ZABB         | Zero Adjusted Beta Binomial                              | binary or binomial      | logit    | log   | logit       |             |
| PO           | Poisson                                                  | counts (N)              | log      |       |             |             |
| GEOM         | Geometric                                                | counts (N)              | log      |       |             |             |
| GEOMo        | Geometric original                                       | counts (N)              | logit    |       |             |             |
| LG           | Logarithmic                                              | counts (N)              | logit    |       |             |             |
| YULE         | Yule                                                     | counts (N)              | log      |       |             |             |
| ZIPF         | zipf distribution                                        | counts (N)              | log      |       |             |             |
| WARING       | Waring                                                   | counts (N)              | log      | log   |             |             |
| GPO          | Generalised Poisson                                      | counts (N)              | log      | log   |             |             |
| DPO          | Double Poisson                                           | counts (N)              | log      | log   |             |             |
| BNB          | Beta Negative Binomial                                   | counts (N)              | log      | log   | log         |             |
| NBF          | NB Family                                                | counts (N)              | log      | log   | log         |             |
| NBI          | Negative Binomial type I                                 | counts (N)              | log      | log   |             |             |
| NBII         | Negative Binomial type II                                | counts (N)              | log      | log   |             |             |
| PIG          | Poisson.Inverse.Gaussian                                 | counts (N)              | log      | log   |             |             |
| ZIP          | Poisson Zero Inflated                                    | counts (N)              | log      | logit |             |             |
| ZIP2         | Zero Inflated Poisson 2                                  | counts (N)              | log      | logit |             |             |
| ZAP          | Zero Adjusted Poisson                                    | counts (N)              | log      | logit |             |             |
| ZALG         | Zero Adjusted Logarithmic                                | counts (N)              | logit    | logit |             |             |
| DEL          | Delaporte                                                | counts (N)              | log      | log   | logit       |             |
| ZAZIPF       | Zero Adjusted ZIPF                                       | counts (N)              | log      | logit |             |             |
| SI           | Sichel                                                   | counts (N)              | log      | log   | identity    |             |
| SICHEL       | Sichel                                                   | counts (N)              | log      | log   | identity    |             |
| ZANBI        | Zero Altered Negative binomial type I                    | counts (N)              | log      | log   | logit       |             |
| ZAPIG        | Zero altered Poisson inv. Gaussian                       | counts (N)              | log      | log   | logit       |             |
| ZINBI        | Zero inflated negative binomial type I                   | counts (N)              | log      | log   | logit       |             |
| ZIPIG        | Zero inflated Poisson inverse Gaussian                   | counts (N)              | log      | log   | logit       |             |
| ZINBF        | ZINBF                                                    | counts (N)              | log      | log   | log         | logit       |
| ZABNB        | Zero Adjusted BNB                                        | counts (N)              | log      | log   | log         | logit       |
| ZASICHEL     | zero adjusted Sichel                                     | counts (N)              | log      | log   | identity    | logit       |
| ZIBNB        | ZIBNB                                                    | counts (N)              | log      | log   | log         | logit       |
| ZISICHEL     | Zero inflated Sichel                                     | counts (N)              | log      | log   | identity    | logit       |
| BE           | Beta                                                     | proportions (0,1)       | logit    | logit |             |             |
| BEo          | Beta original                                            | proportions (0,1)       | log      | log   |             |             |
| BEINF0       | Beta Inflated zero                                       | proportions (0,1)       | logit    | logit | log         |             |
| BEINF1       | Beta Inflated one                                        | proportions (0,1)       | logit    | logit | log         |             |
| LOGITNO      | Logit Normal                                             | proportions (0,1)       | logit    | log   |             |             |
| SIMPLEX      | Simplex                                                  | proportions (0,1)       | logit    | log   |             |             |
| BEOI         | One Inflated Beta                                        | proportions (0,1)       | logit    | log   | logit       |             |
| BEZI         | Zero Inflated Beta                                       | proportions (0,1)       | logit    | log   | logit       |             |
| BEINF        | Beta Inflated                                            | proportions (0,1)       | logit    | logit | log         | log         |
| GB1          | Generalized beta type 1                                  | proportions (0,1)       | logit    | logit | log         | log         |
| NO           | Normal                                                   | real line (R)           | identity | log   |             |             |
| GU           | Gumbel                                                   | real line (R)           | identity | log   |             |             |
| RG           | Reverse Gumbel                                           | real line (R)           | identity | log   |             |             |
| LO           | Logistic                                                 | real line (R)           | identity | log   |             |             |
| NET          | Normal Exponential t                                     | real line (R)           | identity | log   | identity    | identity    |
| TF           | t Family                                                 | real line (R)           | identity | log   | log         |             |
| TF2          | t Family 2                                               | real line (R)           | identity | log   | logshiftto2 |             |
| PE           | Power Exponential                                        | real line (R)           | identity | log   | log         |             |
| PE2          | Power Exponential type 2                                 | real line (R)           | identity | log   | log         |             |
| SN1          | Skew normal type 1 (Azzalini type 1)                     | real line (R)           | identity | log   | identity    |             |
| SN2          | skew normal type 2                                       | real line (R)           | identity | log   | log         |             |
| exGAUS       | ex-Gaussian                                              | real line (R)           | identity | log   | log         |             |
| SHASH        | Sinh-Arcsinh                                             | real line (R)           | identity | log   | log         | log         |
| SHASHo       | Sinh-Arcsinh                                             | real line (R)           | identity | log   | identity    | log         |
| SHASHo2      | Sinh-Arcsinh                                             | real line (R)           | identity | log   | identity    | log         |
| EGB2         | Exponential generalized beta 2 (i.e. of the second kind) | real line (R)           | identity | log   | log         | log         |
| JSU          | Johnson SU                                               | real line (R)           | identity | log   | identity    | log         |
| JSUo         | Johnson SU original                                      | real line (R)           | identity | log   | identity    | log         |
| SEP1         | Skew exponential power (Azzalini type 1)                 | real line (R)           | identity | log   | identity    | log         |
| SEP2         | Skew Exponential Power type 2                            | real line (R)           | identity | log   | identity    | log         |
| SEP3         | skew exponential power type 3                            | real line (R)           | identity | log   | log         | log         |
| SEP4         | skew exponential power type 4                            | real line (R)           | identity | log   | log         | log         |
| ST1          | Skew t (Azzalini type 1)                                 | real line (R)           | identity | log   | identity    | log         |
| ST2          | Skew t (Azzalini type 2)                                 | real line (R)           | identity | log   | identity    | log         |
| ST3          | skew t type 3                                            | real line (R)           | identity | log   | log         | log         |
| ST4          | skew t type 4                                            | real line (R)           | identity | log   | log         | log         |
| ST5          | Skew t, type 5                                           | real line (R)           | identity | log   | identity    | log         |
| SST          | SST                                                      | real line (R)           | identity | log   | log         | logshiftto2 |
| GT           | Generalized t                                            | real line (R)           | identity | log   | log         | log         |
| EXP          | Exponential                                              | positive real line (R+) | log      |       |             |             |
| GA           | Gamma                                                    | positive real line (R+) | log      | log   |             |             |
| IG           | Inverse Gaussian                                         | positive real line (R+) | log      | log   |             |             |
| LOGNO        | Log Normal                                               | positive real line (R+) | identity | log   |             |             |
| LOGNO2       | Log Normal 2                                             | positive real line (R+) | log      | log   |             |             |
| WEI          | Weibull                                                  | positive real line (R+) | log      | log   |             |             |
| WEI2         | Weibull type 2                                           | positive real line (R+) | log      | log   |             |             |
| WEI3         | Weibull type 3                                           | positive real line (R+) | log      | log   |             |             |
| IGAMMA       | Inverse Gamma                                            | positive real line (R+) | log      | log   |             |             |
| PARETO2      | Pareto Type 2                                            | positive real line (R+) | log      | log   |             |             |
| PARETO2o     | Pareto Type 2                                            | positive real line (R+) | log      | log   |             |             |
| GP           | Generalized Pareto                                       | positive real line (R+) | log      | log   |             |             |
| BCCG         | Box-Cox-Cole-Green                                       | positive real line (R+) | identity | log   | identity    |             |
| BCCGo        | Box-Cox-Cole-Green-orig.                                 | positive real line (R+) | log      | log   | identity    |             |
| GG           | generalised Gamma Lopatatsidis-Green                     | positive real line (R+) | log      | log   | identity    |             |
| GIG          | Generalised Inverse Gaussian                             | positive real line (R+) | log      | log   | identity    |             |
| LNO          | Box-Cox                                                  | positive real line (R+) | identity | log   |             |             |
| BCTo         | Box-Cox-t-orig.                                          | positive real line (R+) | log      | log   | identity    | log         |
| BCT          | Box-Cox t                                                | positive real line (R+) | identity | log   | identity    | log         |
| BCPEo        | Box-Cox Power Exponential-orig.                          | positive real line (R+) | log      | log   | identity    | log         |
| BCPE         | Box-Cox Power Exponential                                | positive real line (R+) | identity | log   | identity    | log         |
| GB2          | Generalized beta 2 (i.e. of the second kind)             | positive real line (R+) | log      | log   | log         | log         |

The help page of each distribution (like
[`?NO`](https://rdrr.io/pkg/gamlss.dist/man/NO.html) or
[`?BI`](https://rdrr.io/pkg/gamlss.dist/man/BI.html)) describes its
parameterisation.
