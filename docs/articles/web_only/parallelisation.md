# Parallel and cluster computation

To speed up computation, the `mamss` function can use parallelisation on
a single machine by setting `computation = "parallel"` (the default; see
the help of `mamss` for details).

When using multiple machines and/or a cluster, parallelisation can be
achieved by splitting the set of seeds - corresponding to as many
simulated trials - between machines or cluster CPUs, saving the `mamss`
outputs, and merging them using the function `mamss.combine`.

We describe here how to use the functions `mamss` and `mamss.combine` in
two settings when:

- using several machines,
- using a cluster.

All examples consider the design of the help page of `mamss`: 2
intervention arms and a shared control, 3 looks, and boundaries and
sample sizes obtained with
[`MAMS::mams`](https://tjaki.github.io/MAMS/reference/MAMS.html).

``` r
n.kj = rbind(Control = c(30, 60, 90), T1 = c(30, 60, 90), T2 = c(30, 60, 90))
u    = c(3.365, 2.379, 1.943)
l    = c(0, 0, 1.943)
```

## Several machines

We assume 10,000 simulated trials and two computers with 10 CPUs each.

The strategy we suggest consists of

- running `mamss` on each computer for a different subset of 5,000 seeds
  among the 10,000 seeds of interest specified in the argument `R`, with
  - argument `computation` set to `parallel` and the argument `mc.cores`
    set to `10` (or
    [`parallel::detectCores()`](https://rdrr.io/r/parallel/detectCores.html)),
    the number of CPUs of the computer of interest,
  - argument `extended` set to `1` or larger (check
    [`?mamss`](https://mamss-dev.github.io/MAMSS/reference/mamss.md) for
    details),
- saving the `mamss` output as RData files with the function `save`
  under a name specific to the task of each computer (such as the first
  or last seed evaluated by each computer),
- finally, using the function `mamss.combine` to combine these outputs.

Note that `mamss.combine` checks that the calls generating the outputs
to be combined are identical, apart from argument `R`, and that the
functions and control lists they used (stored in element `par` of each
output) are identical.

The first computer runs seeds 1 to 5,000 and saves the output under
`seed1to5000.rdata`:

``` r
library(MAMSS)

##
## run seeds 1 to 5000
##

seed1to5000 = mamss(
                model            = outcome ~ intervention,
                var              = list(outcome = rNO, intervention = alloc.fixed),
                coef.mu          = c(0, 0.5, 0),
                coef.sigma       = 0,
                which            = 2:3,
                R                = 1:5000,
                n.kj             = n.kj,
                stats            = stats.ttest,
                eff.arm          = eff.arm.simple,
                eff.arm.control  = list(lim = u),
                eff.trial        = eff.trial.any,
                fut.arm          = fut.arm.simple,
                fut.arm.control  = list(lim = l),
                fut.trial        = fut.trial.all,
                H0               = TRUE,
                computation      = "parallel",
                mc.cores         = 10,
                extended         = 1)

##
## save results as an rdata file
##

# specify here the folder in which to save the output
path_computer1 = "~/"
# save
save(seed1to5000, file = paste0(path_computer1, "seed1to5000.rdata"))
```

The second computer runs the same code with `R = 5001:10000`, saving
`seed5001to10000` in `seed5001to10000.rdata`.

Transfer the files `seed1to5000.rdata` and `seed5001to10000.rdata` to
the same folder of the same computer, for example `path_computer1`
above, and merge the objects with the function `mamss.combine` as
follows:

``` r
# combine
seed1to10000 = mamss.combine(
    paths = paste0(path_computer1, c("seed1to5000", "seed5001to10000"), ".rdata"))

# look at combined results
summary(seed1to10000)
```

## Cluster

On a cluster, the strategy is the same, each CPU playing the role of a
computer above:

- each CPU runs `mamss` for its own subset of the seeds of interest
  (argument `R`), with `computation` set to `sequential` as
  parallelisation is already achieved by the number of CPUs,
- each CPU saves its `mamss` output as an RData file with a name
  specific to its task (such as the first seed it evaluates),
- once all CPUs are done, `mamss.combine` merges the saved outputs, as
  above.

With 10,000 simulated trials and 500 CPUs, for example, the CPU with
task id `task` (from 1 to 500, given by the workload manager of the
cluster) can run every 500th seed from `task` onwards:

``` r
seed.list = seq(task, 10000, 500)
sim = mamss(..., R = seed.list, computation = "sequential")
save(sim, file = paste0("out/", seed.list[1], ".rdata"))
```

and, once all CPUs are done, the outputs are merged with

``` r
sim = mamss.combine(paste0("out/", dir("out/")))
```

How tasks are submitted and identified depends on the cluster and its
workload manager. A complete example on a Linux cluster with Slurm is
given in the
[Parallelisation](https://batss-stable.github.io/BATSS/articles/web_only/parallelisation.html)
tutorial of the BATSS package with `batss.glm` and `batss.combine` in
place of `mamss` and `mamss.combine`.
