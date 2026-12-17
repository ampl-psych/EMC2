# EMC2 (development)

## Trends

-   Build trends with `make_kernel()` and `make_base()`, then pass the bases to `make_trend()`. Register custom C++ kernels with `register_kernel()`.

## Custom models

-   `custom_model()` compiles native C++ likelihoods for hierarchical and joint models, retaining parallel sampling. Data are supplied already coded as numeric columns. Simulators and pointwise likelihoods are optional, with clear errors when prediction or WAIC requires a missing capability.
-   `EMC2/wald.hpp` exposes native point-start Wald log densities and log survivors for custom likelihoods.

## Numerical accuracy

-   Improved tail accuracy and fixed truncation and censoring calculations.
-   Removed pnorm precision modes and fast-math build options.

## Sampler

-   `burn`, `adapt` and `sample` use exact ensemble and importance-resampling kernels, fixing biased posterior spreads and stuck chains. Burn and adaptation share proposal machinery; `preburn` retains the search kernel.
-   Curvature is estimated within each chain. Joint updates automatically learn multiple weak directions and include a broad prior-scale translation, without additional sampler arguments.
-   New fits use a mixture of per-chain history proposals by default. History is refreshed after the final warmup block and then frozen. Set `history_proposals = FALSE` to disable it.
-   Independent particle draws now follow their mixture probabilities without forcing a draw from every component. Parameter blocks update sequentially, and shared likelihoods are counted once.
-   Forked sampling now advances L'Ecuyer-CMRG streams between batches and uses separate participant substreams.
-   Sample proposals are built from `adapt`, tuned for 100 more adapt iterations, then fixed. Hierarchical adaptation checks subject-level Rhat over the last 250 draws (target 1.2; stops after three checks without improvement or 1000 iterations). Disable this check with `options(emc.adapt_converge = FALSE)`.
-   Hierarchical subject proposals follow the current group mean and covariance using estimated likelihood precision. `lik_precision()` brackets finite-difference steps and avoids spurious curvature at model bounds.
-   Standard hierarchical models add exact scale moves and, without a group-level design, location moves to improve funnel mixing. Tuning ends before sampling. Disable with `options(emc.scale_move = FALSE)`; state is stored in `attr(samples, "scale_move")`.
-   Summaries, plots and stopping rules now share split-Rhat without coda's correction or transform. Stop checks are computed in one pass. `stop_criteria$gd_quantile` optionally uses a subject-level quantile; other parameters still use their largest Rhat.
-   Singular group-covariance draws are retried up to 3 times; `on_singular = list(max_retries = 0)` disables retries.
-   Windows workers now receive the `emc.*` options.
-   SBC plot bands use directly computed binomial quantiles and root-finding for simultaneous coverage.
-   The long posterior-preservation test runs locally and is skipped on CRAN and CI.

## New features (cens_trunc2-SS-dEXG3mu)

-   New built-in trend kernels `slin_incr` (`k = min(1, k_sat * c)`) and `slin_decr` (`k = -min(1, k_sat * c)`); non-finite covariates give 0. With a `lin` base and `design(transform = list(func = c(<target>.w = "exp")))` they give a rise (or fall) that saturates, e.g. the dEXG3 stop-signal model (`muS = muS(0) + d * min(1, k * SSD)`).
-   `make_ssd()` generators can be given to `design(functions = list(SSD = ...))`: they are pre-trial design functions that run the staircase trial by trial in `make_data()` (`conditional_on_data = FALSE`), so parameters that depend on SSD see the realised SSD. `make_ssd()` gains a `UC` argument for the late-response rule. `make_data(functions = )` keeps the vectorised staircase for models without a trend on SSD.
-   `get_data()` keeps `make_ssd()` columns (observed SSDs are data), so `predict(conditional_on_data = TRUE)` predicts at the observed delays.

# EMC2 3.5

## Bug fixes

- Fixed fMRI designs when factor levels are present in only some runs.
- Fixed failures when `group_design()` is used during sampling or model comparison.
- Applied parameter bounds consistently to trend parameters and prevented a degenerate RDM parameter region.

## New features

- Added multinomial and ordered choice-response models, with `plot_fit_choice()` diagnostics.
- Extended `group_design()` support, including nested random-effects specifications.
- Extended trends with custom kernels, covariate maps, parameter inputs, latent-stream outputs, and improved `plot_trend()` support.
- Added `add_ICs_MLL()` to retain information criteria and marginal likelihoods; DIC/BPIC now defaults to the conditional form.
- Added graphical-model support with `graphical_model()`.


## Bug fixes

- Not all factor levels have to be defined across runs for MRI anymore
- group_design() works a lot better in sampling/model comparison

#   EMC2 3.4.1

## Bug fixes

- Small makevars corrections for new CRAN checks

## New features

- Trend parameters are now also returned with map = TRUE

# EMC2 3.4.0

## Bug fixes

- Fixed some maths that was wrong about the ECDF plot for SBC

## New features

- Finished general trends implementation (stay tuned; tutorial still on the way)

# EMC2 3.3.0

## Bug fixes

- Addressed a major issue in `map = TRUE`, so that now mapping of population level parameters is now done correctly. See issue #119

## New features

- More general support for `group_design` (tutorial on the way), also using `map = TRUE`

- Start of a more general trends implementation (stay tuned; tutorial still on the way)

- Some more SEM/FA functionality added i.e. `rotate_loadings`

# EMC2 3.2.1

## Bug fix

- Added a warning that in hierarchical models, using `map = TRUE` in functions like `map = TRUE` or `map = TRUE` does not return the population-level marginal mean and variances on the original scale for group-level parameters. See issue #119

# EMC2 3.2.0

## New features

- group_design specification (tutorial coming up)

- trends specification (tutorial also coming up)

- broader continuous covariates support with `map = TRUE`

- fMRI joint modelling (tutorial on <https://osf.io/preprints/psyarxiv/rhfk3_v1>)

- Made changes to how lR was used in compressed likelihood for race models. Run `update2version` to reuse older samples

## Bug fixes

- Made legend including or excluding more flexible for `plot_cdf`, `plot_density` and `plot_stat`

# EMC2 3.1.1

## New features

- added thin to fit/run_emc which can either be set to TRUE to automatically thin based on ESS, or on a numeric to only keep 1/x samples

- added probit/SDT model for bimanual choices

## Bug fixes

- Rare bug in sampling removed

- Small bug fixes in plot_data to make it more flexible

- cleared up argumentation of run_emc/fit

# EMC2 3.1.0

## New features

- model_averaging function, which allows you to compare evidence for an effect across a set of models

## Bug fixes

- Small hotfix in which creating proposals and the start of burn would sometimes fail for large number of subjects

- Patched up old error in which model bounds weren't considered in data generation

- Fixed error in which compare_subject would return IC for whole dataset for every subject.

# EMC2 3.0.0

## New features

- IMPORTANT: to keep your old samples compatible with current EMC2, run update2version(<name of old samples>)

- IMPORTANT: Design and prior are now also S3 methods with their own S3 classes, see EMC2 paper

- plot_fit is deprecated and has branched of into plot_density, plot_cdf and plot_stat

- sampled_p_vector is deprecated and is now named sampled_pars

- Added a design_plot function, which makes a plot of the proposed accumulation process

- Sampling is completely reworked. Adaptive tuning of the number of particles and more stable convergence

## Bug Fixes

- Fixed rare case where conditional MVN would break

- Fixed bug in predict on joint models

- Suppressed unwanted print statements in DDM estimation/prediction

- Added more checks to a wide array of functions to ensure proper input format

# EMC2 2.1.0

## New features

- Added a website with vignettes, changelog and a reference

- Added `run_sbc()` function to perform simulation-based calibration for a design

- Added `prior_help()` to get more information on the prior for a certain `type`

- Changed DDM implementation, which is faster and more accurate

- Bridge sampling now also works for `type = "blocked"`

## Bug Fixes

- Made bridge sampling for inverse-gamma and inverse-wishart more robust

- Made `prior()` function work more generally
