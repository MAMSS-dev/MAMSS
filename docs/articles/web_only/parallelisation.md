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

We now assume 10,000 simulated trials and 500 CPUs of a cluster.

The strategy we suggest consists of

- running `mamss` on each CPU for a specific subset of the 10,000 seeds
  of interest specified in the argument `R`, with argument `computation`
  set to `sequential` (as parallelisation is already achieved by the
  large number of CPUs),
- saving each CPU’s `mamss` output as an RData file using the function
  `save` with filenames indicating the task (e.g., based on the first
  seed evaluated by each CPU),
- using the `mamss.combine` function to merge all these outputs into a
  single one.

We assume that

- the cluster runs a **Linux OS** with **Slurm** as workload manager,
- the working directory for this simulation is `~/mamss-example/`, which
  contains:
  - a folder `~/mamss-example/in/` with optional inputs (parameter
    values in RData format, or an R script of user-defined functions
    such as `stats.lm.fun` from the ANCOVA tutorial) sourced by each
    CPU,
  - a folder `~/mamss-example/out/` where all outputs from the CPUs will
    be stored,
  - an R script `~/mamss-example/1-run.r`, which
    - optionally loads and sources elements of the folder
      `~/mamss-example/in/`,
    - runs the `mamss` function for a set of seeds assigned by
      **Slurm**,
    - saves the output in the folder `~/mamss-example/out/`,
  - an R script `~/mamss-example/2-combine.r`, which merges the 500
    `mamss` outputs with the function `mamss.combine`,
  - a shell script `~/mamss-example/mamss_sim.sh` containing the
    instructions for each CPU.

The simulation is conducted by:

- i/ invoking the `sbatch` command, which
- ii/ runs the shell script `~/mamss-example/mamss_sim.sh` on each CPU,
  which
- iii/ starts R and executes the `~/mamss-example/1-run.r` script that
  performs the parallelised simulation,
- iv/ and finally executing the `~/mamss-example/2-combine.r` script
  that merges all simulation results.

### sbatch command

This submits a job array of 500 tasks (one per CPU), each running
`mamss_sim.sh` with arguments `in` and `out`:

``` bash
# move to the folder of interest
cd ~/mamss-example
# sbatch function
sbatch --array=1-500 mamss_sim.sh in out
```

For time, memory or e-mail options, see the `sbatch` help or your
cluster’s documentation.

### mamss_sim.sh shell script

Each CPU starts `R` and runs `1-run.r` with arguments `$1` and `$2` (the
`in` and `out` folders), saving its `.Rout` file (named by
`$SLURM_ARRAY_TASK_ID`) in `out`:

``` bash
R --slave --vanilla < 1-run.r --args $SLURM_ARRAY_TASK_ID $1 $2 > $2/${SLURM_ARRAY_TASK_ID}.Rout 2>&1
```

If `R` is not on the path, give its full path or load it in the script
(e.g. with `module`); check with your cluster manager.

### 1-run.r R script

The following code shows the content of the R script run by each CPU.
The code

- loads the library **MAMSS**,
- reads the arguments passed by the shell script,
- defines the vector of 20 seeds of the CPU, every 500th seed from its
  **Slurm** job ID (e.g. 3, 503, …, 9503 for job 3),
- runs `mamss` for that vector of seeds with `computation` set to
  `sequential` and `extended` set to 1,
- saves the results in the output folder under a name that corresponds
  to the first seed.

``` r
###################################
## setup
###################################

# load library
library(MAMSS)

# arguments passed by the shell script: job id, in/ and out/ folders
args = commandArgs(trailingOnly = TRUE)

# define list of seeds for the CPU to handle where
# - args[1] is the job id attributed by slurm
#   that we will use as first seed
# - 10000 is the number of simulations (i.e., seeds)
# - 500 is the number of CPUs
seed.list = seq(as.numeric(args[1]), 10000, 500)

# define path to in/ and out/ folders (input of sbatch)
path_in  = paste0(args[2], "/")
path_out = paste0(args[3], "/")
# optionally load/source info from relevant files
# of "in/" here

# design
n.kj = rbind(Control = c(30, 60, 90), T1 = c(30, 60, 90), T2 = c(30, 60, 90))
u    = c(3.365, 2.379, 1.943)
l    = c(0, 0, 1.943)


###################################
## simulation
###################################

# only compute results if needed
file.out = paste0(seed.list[1], ".rdata")
if(!is.element(file.out, dir(path_out))){
    start = Sys.time()
    sim   = mamss(
            model            = outcome ~ intervention,
            var              = list(outcome = rNO, intervention = alloc.fixed),
            coef.mu          = c(0, 0.5, 0),
            coef.sigma       = 0,
            which            = 2:3,
            R                = seed.list,
            n.kj             = n.kj,
            stats            = stats.ttest,
            eff.arm          = eff.arm.simple,
            eff.arm.control  = list(lim = u),
            eff.trial        = eff.trial.any,
            fut.arm          = fut.arm.simple,
            fut.arm.control  = list(lim = l),
            fut.trial        = fut.trial.all,
            H0               = TRUE,
            computation      = "sequential",
            extended         = 1)
    finish = Sys.time()

    ## print required time
    cat("\trequired time: ", format(finish - start), "\n\n")

    ## store results
    save(sim, file = paste0(path_out, file.out))
}

cat("\n\t", date(), "\n")
cat("\n\t DONE!\n")
q("no")
```

### 2-combine.r R script

Once the simulation is complete, the following code merges all results
into a single object:

``` r
# load library
library(MAMSS)

# define list of 'successful' jobs
job.list = dir("out/")[!grepl("Rout", dir("out/"))]

# list of potential 'unsuccessful' slurm jobs to be
# investigated by looking at the corresponding
# 'out' (slurm) and 'Rout' (R) files
seq(1, 500)[is.na(match(paste0(seq(1, 500), ".rdata"), job.list))]

# merge
sim = mamss.combine(paste0("out/", job.list))

# store results
save(sim, file = "full.rdata")
```
