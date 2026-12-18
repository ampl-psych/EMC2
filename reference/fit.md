# Model Estimation in EMC2

General purpose function to estimate models specified in EMC2.

## Usage

``` r
# S3 method for class 'emc'
fit(
  emc,
  stage = NULL,
  iter = 1000,
  stop_criteria = NULL,
  search_width = 1,
  step_size = 100,
  verbose = TRUE,
  fileName = NULL,
  particle_factor = 50,
  cores_per_chain = 1,
  cores_for_chains = length(emc),
  max_tries = 20,
  thin = FALSE,
  on_singular = NULL,
  history_proposals = TRUE,
  ...
)

fit(emc, ...)
```

## Arguments

- emc:

  An emc object created with `make_emc`, or a path to where the emc
  object is stored.

- stage:

  A string. Indicates which stage to start the run from, either
  `preburn`, `burn`, `adapt` or `sample`. If unspecified, it will run
  the subsequent stage (if there is one).

- iter:

  An integer. Indicates how many iterations to run in the sampling
  stage.

- stop_criteria:

  A list. Defines the stopping criteria and for which types of
  parameters these should hold. See the details and examples section.

- search_width:

  A double. Tunes target acceptance probability of the MCMC process.
  This fine-tunes the width of the search space to obtain the desired
  acceptance probability. 1 is the default width, increases lead to
  broader search.

- step_size:

  An integer. After each step, the stopping requirements as specified by
  `stop_criteria` are checked and, in the stages before `sample`,
  proposal distributions are updated. Defaults to 100.

- verbose:

  Logical. Whether to print messages between each step with the current
  status regarding the `stop_criteria`.

- fileName:

  A string. If specified, will auto-save emc object at this location on
  every iteration.

- particle_factor:

  An integer. `particle_factor` multiplied by the square root of the
  number of sampled parameters determines the number of particles used.

- cores_per_chain:

  An integer. How many cores to use per chain. Parallelizes across
  participant calculations using native threads.

- cores_for_chains:

  An integer. How many cores to use across chains. Defaults to the
  number of chains. The total number of cores used is equal to
  `cores_per_chain` \* `cores_for_chains`.

- max_tries:

  An integer. How many times should it try to meet the finish conditions
  as specified by `stop_criteria`? Defaults to 20. In `sample`, this
  limit applies even if the requested number of draws has not been
  reached. In earlier stages, the requested number of iterations must be
  reached first.

- thin:

  A boolean. If `TRUE` will automatically thin the MCMC samples, closely
  matched to the ESS. Can also be set to a double, in which case 1/thin
  of the chain will be removed (does not have to be an integer).

- on_singular:

  A list or `NULL` (default). Controls recovery when the group-level
  covariance becomes computationally singular during sampling. `NULL`:
  up to 3 re-draws of the group step, then an error. A list may set
  `max_retries` (integer, re-draw the group step on failure).

- history_proposals:

  Logical. Add a mixture of per-chain history proposals during burn,
  adaptation and sampling. Defaults to `TRUE` for new fits. Resumed fits
  keep the saved setting. Changing it after adaptation uses the previous
  draws as warmup history and restarts adaptation. Mixture weights are
  learned during warmup. History is refreshed after the final warmup
  block, then proposals and tuning are fixed during sampling.

- ...:

  Additional optional arguments

## Value

An emc object

## Details

`stop_criteria` is either a list of lists with names of the stages, or a
single list in which case its assumed to be for the sample `stage` (see
examples). The potential stop criteria to be set are:

`selection` (character vector): For which parameters the `stop_criteria`
should hold

`mean_gd` (numeric): The mean Gelman-Rubin diagnostic across all
parameters in the selection

`max_gd` (numeric): The max Gelman-Rubin diagnostic across all
parameters in the selection

`gd_quantile` (numeric in (0, 1\], only with `max_gd`): use this
quantile of the subject-level (`alpha`) diagnostics. All other selected
parameters must still pass `max_gd`. Default `NULL` uses the maximum
throughout.

`mean_gd` and `max_gd` use the split-Rhat reported by
[`gd_summary()`](https://ampl-psych.github.io/EMC2/reference/gd_summary.md),
checked every `step_size` iterations. After a failed check, the first
third of the stage's draws is dropped only if all stopping criteria pass
on the remaining draws.

`min_unique` (integer): The minimum number of unique samples in the MCMC
chains across all parameters in the selection

Hierarchical models also require the largest subject-parameter Rhat over
the last 250 `adapt` iterations to fall below 1.2, unless three checks
show no improvement or 1000 iterations are reached.
`options(emc.adapt_converge = FALSE)` disables this extra condition. The
`sample` proposals are then built and fixed.

If mixing is poor, `adapt` compares coupled subject proposals and
covariance rotations in two rounds of 50 iterations per schedule. Each
round measures multi-chain ESS and mean squared jump distance per
second. Squared jumps are divided by each parameter's variance over the
previous 250 adaptation draws per chain. The lowest rate across
parameters is used for each measure. A more expensive schedule must
improve both rates beyond a 5% tolerance. Move counts and scales are
fixed before `sample` and preserved on continuation.

`min_es` (integer): The minimum number of effective samples across all
parameters in the selection

`omit_mpsrf` (Boolean): Whether to include the multivariate point-scale
reduction factor in the Gelman-Rubin diagnostic. Default is `FALSE`.

`iter` (integer): The number of MCMC samples to collect.

Chains share fixed likelihood inputs in one process. Each chain has its
own native RNG, seeded from R, with its state saved in the samples for
resuming fits. Resuming with a different C++ library seeds fresh chain
RNGs from R.

The estimation is performed using particle-metropolis within-Gibbs
sampling. For sampling details see:

Gunawan, D., Hawkins, G. E., Tran, M.-N., Kohn, R., & Brown, S. (2020).
New estimation approaches for the hierarchical linear ballistic
accumulator model. *Journal of Mathematical Psychology* ,96, 102368.
doi.org/10.1016/j.jmp.2020.102368

Stevenson, N., Donzallaz, M. C., Innes, R. J., Forstmann, B., Matzke,
D., & Heathcote, A. (2024). EMC2: An R Package for cognitive models of
choice. doi.org/10.31234/osf.io/2e4dq

## Examples

``` r
# \donttest{
# Define a design first
ADmat <- matrix(c(-1/2,1/2),ncol=1,dimnames=list(NULL,"d"))
# We also define a match function for lM
matchfun=function(d)d$S==d$lR

# Drop most subjects for speed
dat <- forstmann[forstmann$subjects %in% unique(forstmann$subjects)[1:2],]
dat$subjects <- droplevels(dat$subjects)

design_LNR <- design(data = dat,model=LNR,matchfun=matchfun,
                     formula=list(m~lM,s~1,t0~1),
                     contrasts=list(m=list(lM=ADmat)))
#> 
#>  Sampled Parameters: 
#> [1] "m"     "m_lMd" "s"     "t0"   
#> 
#>  Design Matrices: 
#> $m
#>     lM m m_lMd
#>   TRUE 1   0.5
#>  FALSE 1  -0.5
#> 
#> $s
#>  s
#>  1
#> 
#> $t0
#>  t0
#>   1
#> 
# Before fit can be called, we first need to make an emc object
LNR_s <- make_emc(dat, design_LNR, rt_resolution = 0.05, n_chains = 2, compress = FALSE)
#> Processing data set 1
# Run fit, here illustrating how to use stop_criteria (also for speed purposes)
# LNR_s <- fit(LNR_s, cores_for_chains = 1, stop_criteria = list(
#   preburn = list(iter = 10), burn = list(mean_gd = 2.5), adapt = list(min_unique = 20),
#   sample = list(iter = 25, max_gd = 2)), verbose = FALSE, particle_factor = 30, step_size = 25)

# For a transient singular group covariance during burn, retry the group step:
# LNR_s <- fit(LNR_s, on_singular = list(max_retries = 3))
# }
```
