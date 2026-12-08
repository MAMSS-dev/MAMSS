# Exact allocation function

alloc.fixed allocates the planned number of experimental units
(participants) to each active group at a given look, as defined in
argument `n.kj` or `m.kj` of
[mamss](https://mamss-dev.github.io/MAMSS/reference/mamss.md).

## Usage

``` r
alloc.fixed(m.k)
```

## Arguments

- m.k:

  the 'MAMSS' ingredient '`m.k`', a named vector of the number of
  participants to be allocated to each active group at the current look.

## Value

alloc.fixed returns an object of class
[factor](https://rdrr.io/r/base/factor.html) of length `round(sum(m.k))`
with levels matching the names of the vector '`m.k`'.

## Details

When the elements of `m.k` are natural numbers, each group receives
exactly `m.k` participants. When some are rational (e.g., `rMat*n` of
[mams](https://tjaki.github.io/MAMS/reference/MAMS.html) with
non-integer cells), each group first receives `floor(m.k)` participants,
and the remaining `round(sum(m.k)) - sum(floor(m.k))` participants are
allocated by a multinomial draw
([rmultinom](https://rdrr.io/r/stats/Multinom.html)) with probabilities
proportional to the fractional parts `m.k - floor(m.k)`. The total is
then `round(sum(m.k))` and, when the fractional parts sum to an integer,
the expected number of participants of each group equals `m.k`.

## Examples

``` r
alloc.fixed(m.k = c(Control=42, T1=28, T2=28))
#>  [1] Control Control Control Control Control Control Control Control Control
#> [10] Control Control Control Control Control Control Control Control Control
#> [19] Control Control Control Control Control Control Control Control Control
#> [28] Control Control Control Control Control Control Control Control Control
#> [37] Control Control Control Control Control Control T1      T1      T1     
#> [46] T1      T1      T1      T1      T1      T1      T1      T1      T1     
#> [55] T1      T1      T1      T1      T1      T1      T1      T1      T1     
#> [64] T1      T1      T1      T1      T1      T1      T1      T2      T2     
#> [73] T2      T2      T2      T2      T2      T2      T2      T2      T2     
#> [82] T2      T2      T2      T2      T2      T2      T2      T2      T2     
#> [91] T2      T2      T2      T2      T2      T2      T2      T2     
#> Levels: Control T1 T2
table(alloc.fixed(m.k = c(Control=42, T1=28, T2=28)))
#> 
#> Control      T1      T2 
#>      42      28      28 
table(alloc.fixed(m.k = c(Control=42, T1=28.5, T2=28.5)))
#> 
#> Control      T1      T2 
#>      42      28      29 
```
