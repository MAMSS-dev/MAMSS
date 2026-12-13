# Logistic dropout function

At each look, defines which newly recruited participants drop out (i.e.,
have a missing outcome) according to a logistic model defining the log
odds of dropout of each participant via the (one-sided) `formula`
evaluated on the data of the newly recruited participants with the
vector of coefficients `coef`. Depending on `formula`, dropout is
completely at random (`~ 1`), depends on the group
(`~ 0 + intervention`, for example), on covariates
(`~ intervention + x1`) or on the outcome itself
(`~ intervention + outcome`, missing not at random).

## Usage

``` r
dropout.logit(data, formula, coef)
```

## Arguments

- data:

  the 'MAMSS' ingredient '`data`', the data of the participants
  recruited since the previous look (outcome included).

- formula:

  a one-sided [formula](https://rdrr.io/r/stats/formula.html) defining
  the linear predictor of the dropout model.

- coef:

  a numerical vector of parameter values for the linear predictor of the
  dropout model (on the logit scale). Its length has to match the number
  of columns of the model matrix induced by `formula` (check
  [model.matrix](https://rdrr.io/r/stats/model.matrix.html)).

## Value

dropout.logit returns a logical vector with one value per participant,
`TRUE` indicating a dropout.

## Details

Note: Infinite values in `coef` are allowed: a coefficient equal to
`-Inf` (`qlogis(0)`) leads to a dropout probability of 0 for the
participants concerned.

## See also

[mamss](https://mamss-dev.github.io/MAMSS/reference/mamss.md), argument
`dropout`.

## Examples

``` r
group = c("Ctrl","A","B")
data  = data.frame(intervention = factor(rep(group, each = 1000), levels = group),
                   outcome      = rnorm(3000))
# dropout rates of 0, 10% and 20% in groups Ctrl, A and B
out = dropout.logit(data, formula = ~ 0 + intervention, coef = qlogis(c(0, 0.1, 0.2)))
tapply(out, data$intervention, mean)
#>  Ctrl     A     B 
#> 0.000 0.093 0.189 
# dropout more likely for lower outcomes (missing not at random)
out = dropout.logit(data, formula = ~ outcome, coef = c(qlogis(0.1), -1))
tapply(data$outcome, out, mean)
#>      FALSE       TRUE 
#>  0.1240740 -0.7626374 
```
