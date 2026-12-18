# EMC2 (development)

## Bug fixes

- Fixed important issues in the sampler that could lead to overestimated posterior standard deviations and chains getting stuck, particularly in higher-dimensional models.
- Fixed the calculation of BPIC and DIC when `use_best_fit = TRUE`, which previously selected the worst-fitting posterior draw instead of the best-fitting draw. Already included in 3.5. See [#155](https://github.com/ampl-psych/EMC2/issues/155).
- Fixed an issue where specifying priors could change a diagonal model into a full covariance model. See [#208](https://github.com/ampl-psych/EMC2/issues/208).
- Fixed several issues with truncation, censoring and missing responses.
- Fixed issues with resuming interrupted fits and specifying stopping criteria.
- Various fixes to SEM models, fMRI models, parameter mapping and simulation.

## New features

- Added circular and spherical diffusion models.
- Added the ex-Gaussian race model (`REXG()`).
- Added stop-signal models with various stop distributions, staircase simulation, SSRT estimation and posterior predictive plots.
- Added WAIC to `compare()` and `compare_subject()`.
- Added `custom_model()` for specifying custom likelihoods in C++.
- Reworked and extended the trend functionality using `make_kernel()`, `make_base()` and `make_trend()`.
- Extended support for truncation and censoring through `make_missing()` and the `TC` argument in `design()` and `make_data()`.

## Other improvements

- Reimplemented the sampler in C++, with improved mixing, parallelisation and automatic selection of sampling moves during adaptation.
- Convergence diagnostics and stopping criteria now consistently use split-Rhat.
- Improved numerical accuracy and efficiency of likelihood calculations.
- Extended SBC functionality, including recovery of interrupted runs with `recover_sbc()`.
- Various improvements to plotting, progress messages and documentation.

## Breaking changes

- `compare()`, `compare_subject()` and `add_ICs_MLL()` now default to `use_best_fit = FALSE`. DIC and BPIC use the deviance at the posterior mean of the parameters. Set `use_best_fit = TRUE` for the previous behaviour.
- Removed `DDMGNG()` and `type = "factor"`.
- Replaced R-based custom likelihoods with `custom_model()`.
- Replaced `register_trend()` and the previous `make_trend()` interface.
- Replaced the `staircase` argument in `make_data()` with `make_ssd()`.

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
