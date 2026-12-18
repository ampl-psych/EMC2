# Information Criteria and Log Marginal Likelihood

Returns the BPIC/DIC and optionally marginal deviance (-2 x log marginal
likelihood) for a list of samples objects.

## Usage

``` r
compare(
  sList,
  stage = "sample",
  filter = NULL,
  use_best_fit = FALSE,
  type = "conditional",
  BayesFactor = TRUE,
  WAIC = TRUE,
  cores_for_props = 4,
  cores_per_prop = 1,
  print_summary = TRUE,
  digits = 0,
  digits_p = 3,
  ...
)
```

## Arguments

- sList:

  List of samples objects

- stage:

  A string. Specifies which stage the samples are to be taken from
  `"preburn"`, `"burn"`, `"adapt"`, or `"sample"`

- filter:

  An integer or vector. If it's an integer, iterations up until the
  value set by `filter` will be excluded. If a vector is supplied, only
  the iterations in the vector will be considered.

- use_best_fit:

  By default (`FALSE`), DIC and BPIC use the deviance at the posterior
  mean of each participant's parameters. If `TRUE`, use the deviance of
  that participant's best-fitting posterior draw when it is lower.

- type:

  Character. `"conditional"` (default) uses only the data likelihood for
  DIC/BPIC. `"joint"` uses the joint likelihood including the
  hierarchical prior; this option is experimental.

- BayesFactor:

  Boolean, defaults to `TRUE`. Include marginal deviance (`-2 * log`
  marginal likelihood) as estimated using WARP-III bridge sampling.
  Usually takes a minute per model added to calculate

- WAIC:

  Boolean, defaults to `TRUE`. Include WAIC (Watanabe-Akaike Information
  Criterion) computed via the `loo` package. Requires computing
  per-trial log-likelihoods across all posterior samples.

- cores_for_props:

  Integer, how many cores to use for the Bayes factor calculation, here
  4 is the default for the 4 different proposal densities to evaluate,
  only 1, 2 and 4 are sensible.

- cores_per_prop:

  Integer, how many cores to use for the Bayes factor calculation if you
  have more than 4 cores available. Cores used will be cores_for_props
  \* cores_per_prop. Best to prioritize cores_for_props being 4 or 2

- print_summary:

  Boolean (default `TRUE`), print table of results

- digits:

  Integer, significant digits in printed table for information criteria

- digits_p:

  Integer, significant digits in printed table for model weights

- ...:

  Additional, optional arguments

## Value

Matrix of effective number of parameters, mean deviance, deviance of
mean, DIC, BPIC, Marginal Deviance (if `BayesFactor=TRUE`) and
associated weights.

## Details

Computes DIC and BPIC using a deviance based on either (a) the data
likelihood only ("conditional", default) or (b) the joint likelihood
including the hierarchical prior over subject-level parameters ("joint",
non-standard, experimental).

If the model already contains DIC and BPIC values saved by
[`add_ICs_MLL()`](https://ampl-psych.github.io/EMC2/reference/add_ICs_MLL.md),
`compare()` reuses them. Run
[`add_ICs_MLL()`](https://ampl-psych.github.io/EMC2/reference/add_ICs_MLL.md)
again to change `use_best_fit`.

## Examples

``` r
# \donttest{
compare(list(samples_LNR), cores_for_props = 1)
#>     MD wMD WAIC wWAIC  DIC wDIC BPIC wBPIC EffectiveN meanD Dmean minD
#> 1 -571   1 -622     1 -624    1 -612     1         12  -636  -648 -651
# Typically we would define a list of two (or more) different models:
# # Here the full model is an emc object with the hypothesized effect
# # The null model is an emc object without the hypothesized effect
# design_full <- design(data = forstmann,model=DDM,
#                            formula =list(v~0+S,a~E, t0~1, s~1, Z~1, sv~1, SZ~1),
#                            constants=c(s=log(1)))
# # Now without a ~ E
# design_null <- design(data = forstmann,model=DDM,
#                            formula =list(v~0+S,a~1, t0~1, s~1, Z~1, sv~1, SZ~1),
#                            constants=c(s=log(1)))
#
# full_model <- make_emc(forstmann, design_full)
# full_model <- fit(full_model)
#
# null_model <- make_emc(forstmann, design_null)
# null_model <- fit(null_model)
# sList <- list(full_model, null_model)
# # By default emc uses 4 cores to parallelize marginal likelihood estimation across proposals
# # So cores_per_prop = 3 results in 12 cores used.
# compare(sList, cores_per_prop = 3)
# }
```
