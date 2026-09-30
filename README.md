# EMC2 with BYOM

This branch replaces EMC2's PMwG estimation and posterior representation with
BYOM. It starts from the `AccumulatR` branch.

EMC2 declares cognitive models, prepares observations, supplies native diffusion
and other model likelihoods, and simulates and plots predictive data. BYOM builds
both population and observation designs, maps coefficients to row-wise parameters
in C++, samples the hierarchy, and computes prior/posterior parameter moments.
AccumulatR supplies its own race likelihoods and simulations through its installed
C++ interface. No R likelihood callback runs inside MCMC.

## Install locally

Install AccumulatR, then BYOM from the `LMM` directory, then this package:

```sh
R CMD INSTALL ~/Documents/2025/AccumulatR
R CMD INSTALL ~/Documents/2026/AmortizedHierarchical/LMM
R CMD INSTALL .
```

BYOM installs its headers and registers its native mapping interface. Provider
packages use `LinkingTo: BYOM, RcppEigen, BH` and include
`<byom/mapping_api.hpp>`; they do not copy BYOM implementation files.

## Fit and inspect

```r
library(EMC2)
d <- design(data = forstmann, model = DDM,
            formula = list(v ~ S, a ~ E, t0 ~ 1), report_p_vector = FALSE)
p <- prior(d, mean = c(t0 = log(.2)), covariance = .5, scale = .3)
x <- make_emc(forstmann, d, prior = p, chains = 4)
x <- fit(x, iterations = 2000, warmup = 1000, seed = 729)

# Structured BYOM arrays: chain, iteration, then parameter dimensions.
draws(x, "individual", "natural")
draws(x, "mean", "natural", ~ S)
draws(x, "covariance", "natural", ~ S)

# Standard posterior::draws_array: iteration, chain, variable.
parameters(x, "mean", "coefficient")
summary(x, selection = "mean", scale = "natural", formula = ~ S)
diagnostics(x, selection = "individual", scale = "coefficient")
plot(x, selection = "mean", scale = "coefficient", type = "trace")

pdraws <- BYOM::sample_prior(x$model, iterations = 1000, seed = 730)
draws(pdraws, "mean", "natural", ~ S)

pp <- predict(x, n_post = 20, seed = 731)
pp_new <- predict(x, n_post = 20, new_individuals = TRUE, seed = 732)
```

`individual` on the coefficient scale means Gaussian random deviations. On the
linear or natural scale it means complete fitted parameters. Population means
and covariances integrate over new individuals conditional on each joint
population draw. They do not summarize the finite fitted participants. An
averaging formula retains the named conditions and averages omitted conditions;
it is unavailable on the coefficient scale. Constant parameters have zero
variance and undefined correlations.

Population regressions use `group_design(list(v ~ age), data, d)` and the
`group_design` argument of both `prior()` and `make_emc()`. Covariates must be
constant within participant. Full Huang--Wand covariance is the default;
`blocks` partitions coefficient names into independent covariance blocks.
`prior()` uses Gaussian `mean` and `covariance`, and Huang--Wand `df` and `scale`.
Defaults preserve EMC2's previous standard prior: zero, identity, 2 and 0.3.

The original RT precision is retained unless `rt_resolution` is supplied.
Likelihood compression preserves trial multiplicities. BYOM records candidate
likelihood rows and compact observation trials, including construction, warm-up
and rejected proposals. `x$fit$cost` contains the counters. Observation counts
exclude multiplicity-only repetitions; they do not count internal density/CDF
or numerical solver iterations.

## AccumulatR models

```r
spec <- AccumulatR::race_spec() |>
  AccumulatR::add_accumulator("left", "lognormal") |>
  AccumulatR::add_accumulator("right", "lognormal") |>
  AccumulatR::add_outcome("left", "left") |>
  AccumulatR::add_outcome("right", "right") |>
  AccumulatR::finalize_model()
model <- AccumulatR_model(spec)
d <- design(data = forstmann, model = model,
            formula = list(m ~ lM, s ~ 1, t0 ~ 1),
            matchfun = function(data) data$S == data$lR,
            report_p_vector = FALSE)
x <- make_emc(forstmann, d)
```

Existing native model constructors remain available. AccumulatR mixtures also
check joint weight support before calling the trusted native kernel.

## Persistence and boundaries

Use `saveRDS()`/`readRDS()` for model objects. Native likelihood pointers are
reconstructed from their retained declarations when fitting. Use
`fit(x, checkpoint = "run.byom", ...)` and subsequently
`fit(x, checkpoint = "run.byom", resume = TRUE, ...)` to resume the native sampler.
The retained horizon may increase; chain count, warm-up, seed, model and adaptation
settings must match. The checkpoint identity includes observations and mappings.

This front end currently supports one dataset with participant-level Gaussian
coefficients, population regressions and Huang--Wand covariance blocks. BYOM's
crossed designs remain available directly. Joint-dataset declarations, the old
factor/SEM/diagonal-gamma priors, R likelihood callbacks, PMwG stages, automatic
thinning, bridge evidence and old `emc[[chain]]$samples` objects are not retained.

Trend fitting and nonidentity coefficient pretransforms are explicitly rejected
until their reporting semantics are connected. The native mapping plan retains
premap, pretransform and posttransform stages for that work. Affine
`parameter_design` compositions already use BYOM's shared design compiler.
Standalone trend declarations and simulations remain in EMC2.

Fixed BYOM transitions retain their likelihood corrections. Continued online
adaptation has no general convergence guarantee; `adaptation = "warmup"` freezes
adaptation after warm-up. This integration does not change the sampler algorithm.
