# Moving to EMC2 on the BYOM branch

Before building EMC2, install BYOM from `main`, AccumulatR from `gradient` and rogR from `driftR`’s `main` branch. This guide covers changes from EMC2 `dev` and the earlier BYOM branch.

## Fitting

``` r
library(EMC2)
d <- subset(forstmann, subjects %in% levels(subjects)[1:2])
des <- design(data = d, model = DDM, formula = list(v ~ S, a ~ 1, t0 ~ 1))
model <- make_emc(d, des, rt_resolution = NULL)
prior_template(model)
model <- prior(model, t0 = list(intercept = coefficient(log(.2), .15)))
fit1 <- fit(model, chains = 4, iterations = 1000, cores = 4)
```

| Earlier call or object | Current use |
|------------------------------------|------------------------------------|
| `make_emc(..., chains = ...)`, `run_emc()`, `run_hyper()` | `make_emc()` prepares the model. `fit(model, ...)` calls `BYOM::sample_mcmc()`. Pass `chains`, `cores`, `warmup`, `adapt`, `iterations` and convergence targets here. Defaults are 4 chains, up to 500 warmup sweeps (previously 1,000), up to 4,096 adaptation sweeps and at least 2,000 retained draws per chain. |
| `hierarchical` | Ordinary formulas use fixed coefficients for one participant and correlated participant effects for several. Specify any bar term or use `mixed()` to declare the entire random structure. `mixed(fixed = v ~ S)` fits a fixed model regardless of participant count. |
| Sampling stages, `init_chains()`, `merge_chains()`, `auto_thin()`, `chain_n()` | BYOM manages chains and discarded training. `iterations` is the minimum retained length per chain. The default Rhat target is 1.1. Use `ess`, `max_iterations` or `rhat = NULL` as needed. Pass `checkpoint` and `resume` to `fit()` for continuation. |
| `prior(design, ...)`, `prior_help()`, `get_prior()` | Use `prior_template(model)` to list targets and assign the result of `prior(model, ...)`. Inspect the compiled prior in `model$graph$fixed` and `model$graph$random`. Use `sample_prior(model, ...)` for prior draws. |
| Coefficient priors | `make_emc(prior = list(mean = ..., covariance = ..., df = ..., scale = ...))` accepts a full mean vector and covariance matrix. Defaults are zero and identity. Huang–Wand defaults to `df = 2` and `scale = .3`. Use `covariance` for a BYOM covariance specification and `covariance_blocks` for independent blocks. |
| `group_design()`, `get_group_design()`, `make_random_effects()`, `group_design =` in `make_emc()` and `sampled_pars()` | Supply `mixed()` to `design(formula = ...)`. For example, `mixed(subjects = v ~ S, item = v ~ 1, fixed = list(~ ., effect(v, S) ~ age))`. Include age in the trial data. Inspect the blocks with `summary(model)` after `make_emc()`. |
| Grouping and covariance | Sections use one full covariance per grouping factor. Partition with `covariance_blocks = list(subjects = list(c("v", "v_SB"), "a"))`. Ordinary bar terms are separate. Repeat the same block label in `(1 \| p \| subjects)` to correlate parameters. `(1 + S \|\| subjects)` requests independent coefficients. |
| Crossed effects | Fitting, prediction, recovery and SBC share one learning history per participant across items. Item effects can change drift or the weight on the learned value. Learning parameters must be shared across items. Adaptive rules, lags, native feedback callbacks and ordered likelihoods require one likelihood group per participant. |
| Fit internals | A prepared `emc_model` is a BYOM model. An `emc` fit is a `byom_fit`. `fit1$model` is the compiled BYOM graph. Use `get_data()`, `get_design()` and `sampled_pars()` instead of nested fit or settings slots. Refit old objects. |

## Joint models

- Prepare each component with `make_emc()` and its own priors. Fit them together with `fit(joint_model(speed = first, questionnaire = second))`. Participants are matched by `subjects`. Joint components require participant effects on every sampled coefficient or fixed effects for a single participant.
- Fixed priors are independent across components. The joint Huang-Wand prior uses the original scales and a common df. Use `covariance` or `covariance_blocks` in `joint_model()` for another structure.
- Coefficient names use a dot, e.g. `speed.v` replaces `speed|v`. `draws(fit1)` reports all components together. `draws(fit1, "correlation")$subjects` includes cross-component correlations on the natural scale. Use `formula = ~ 1` to average conditions within each component first, or `scale = "coefficient"` for coefficient correlations.
- `get_data()`, `get_design()` and `predict()` return named lists. Each prediction table keeps its own trials and outcome columns. Match predictive draws by `postn`.
- On linear and natural scales, BYOM reports each distinct parameter design once for population summaries. For example, two drift rates and one shared threshold give a 3 by 3 covariance matrix. Parameters with different designs share a single named dimension. Combined draws keep the original rows.
- Select one component with `component = "speed"` in `draws()`, `predict()`, `get_data()`, `get_design()`, `sampled_pars()` or `trajectories()`. For example, `draws(fit1, "mean", "natural", ~ condition, component = "speed")` uses only the speed design.

## Shared and calculated parameters

Rebuild EMC2 after installing BYOM. The two packages share the native mapping interface.

- `design(parameter_design = ...)` and BYOM's `parameter_designs()` are removed. Put the relationships in `formula`. Ordinary parameter formulas keep their names.
- `cbind(v.alphaPos, v.alphaNeg) ~ 1` shares one intercept. Use `~ contrast(valence) * condition` for two rates with separate condition effects. Treatment coding takes the first rate as reference. Set `contrasts = list(valence = coding)` to supply other weights. The levels follow the order in `cbind()`.
- To retain an existing mean and positive-minus-negative difference, declare both inputs on the linear scale.

```r
formula = list(
  v ~ 1, a ~ 1, t0 ~ 1,
  alphaMean ~ 1, alphaDiff ~ 1,
  derive(v.alphaPos ~ alphaMean + alphaDiff / 2),
  derive(v.alphaNeg ~ alphaMean - alphaDiff / 2)
)
```

Use `get_trend_pnames(trend)` for the kernel names and `sampled_pars(des)` for the coefficients. Set priors on those inputs. For a joint regression, `prior_template(model)` groups the effects under the contrast name. Test the difference with `hypothesis(fit, cbind(v.alphaPos, v.alphaNeg) ~ contrast(valence))`.

## Draws, plots and comparisons

| Earlier use | Current use |
|------------------------------------|------------------------------------|
| `apply_kernel()`, `plot_trend()` | `trajectories(fit1, subjects = "1")` replays the recorded history. Use `plot()` on the result, `level = NULL` for raw draws or `trajectories(model, parameters = p)` for known coefficients. Select a joint component with `component = "speed"`. |
| `get_pars()`, `selection = "individual"` | `draws(fit1, "combined", "natural")` gives participant parameters. `"random"` gives deviations. `"fixed"` gives fixed effects. `"mean"` integrates over the population. For nonlinear coefficient pre-transforms, use coefficients or combined parameters. Population moments omit sequential trend updates. `coefficient_draws()` provides coefficients. |
| `parameters()`, `credible()` | `parameters()` converts BYOM draws to a `posterior::draws_array`. `summary()` defaults to fixed coefficients. `credint()` defaults to natural population means. |
| `check()`, `gd_summary()`, `ess_summary()` | `diagnostics(fit1)` or `diagnostics(draws(fit1, ...))`. For a named list of arrays, use `lapply(..., diagnostics)`. |
| `plot_pars()`, `plot_relations()`, `profile_plot()` | `plot_chains()`, `plot_posterior()` and `pairs_posterior()`. `plot(fit1)` calls `plot_posterior()`. `plot_design(des, ...)` becomes `plot(des, p_vector)`. |
| `get_BayesFactor()` | `hypothesis()` for a scalar equality. Use `bridge_sampling()` for model evidence. |
| `compare_subject()`, `add_ICs_MLL()`, `waic_warnings()`, `run_bridge_sampling()`, `model_averaging()` | `assess()`, `compare()`, `bridge_sampling()` and `model_average()` use BYOM arguments and return values. Choose `holdout = "observation"` for trials or `holdout = ~ subjects` for participants. Evidence uses `method = "evidence"`. |

## Simulation and calibration

- `design(data = ..., Rlevels = ...)` now honours explicit response order. Otherwise it uses the levels of `data$R`. A prebuilt AccumulatR model defines its own order. Labels are preserved when the trial data use a different factor order.
- `predict(model)` replaces `predict(fit1, prior = TRUE)`. `predict(fit1)` simulates posterior data. Use `n_post` for the number of data sets, `regenerate = "subjects"` for new participants and `cores` in place of `n_cores`. Trial labels and `postn` are retained. `attr(result, "draw_indices")` links simulations to draws. Direct prediction on `sample_prior()` returns BYOM's numeric response codes.
- Move `data`, `expand`, `functions` and `return_trialwise_parameters` from `predict()` to `make_data()`. In `design(functions = ...)`, use ordinary R functions for static columns, one-sided formulas such as `reward = ~ R == target` for feedback, and `adaptive()` for a state updated after each trial. `register_feedback()` remains available for custom C++ feedback.
- In `predict()` and `make_data()`, replace `conditional_on_data = TRUE` with `history = "observed"`. The default `history = "simulated"` regenerates responses, declared feedback and adaptive variables. Add `adaptive = FALSE` to keep recorded schedules while simulating learning. Both functions accept `cores`. Simulations use independent native random streams, so seeded results change from earlier releases and agree across worker counts.
- `recovery()` and `sbc()` use the prepared model. These replace `recover_sbc()` and `run_sbc()`. For recovery, pass `truth = sample_prior(model, 10)` or a coefficient vector with the names from `dimnames(sample_prior(model, 1)$draws$fixed)[[3]]`. Use `plot(result, type = "recovery")`, `"ecdf"` or `"histogram"` in place of `plot_sbc_ecdf()` and `plot_sbc_hist()`.
- `make_kernel()` defaults to `at = "trial"` for one update per trial. Use `at = "lR"` for the first response level, another factor name for its first level, or `at = NULL` for every row.
- `beta_binomial_window` measures the window in trials. Circular diffusion models learn from simulated angles and RTs by default. Use `history = "observed"` to replay recorded outcomes.
- Replace `register_kernel(kernel_parameters, file, transforms, sequential)` with `learner <- register_kernel(file, parameters, transforms)` and `make_kernel("reward", learner)`. The definition replaces both `type = "custom"` and `custom_kernel`. Inputs run independently by default. Use `joint = TRUE` for a kernel that combines them.
- Replace the full-matrix callback and `emc_kernel_pointer()` with `emc2::kernel_pointer<T>()`. Derive `T` from `emc2::RowwiseKernel` for `evaluate()` or `emc2::SequentialKernel` for `reset(Row p)`, `predict(Row p)` and `update(Row p, Row x)`. Move initialisation from `if (first_)` to `reset()`. See `?register_kernel` for both examples.
- Replace `kernel_args$q_reset_column` and `kernel_args$belief_reset_column` with `make_kernel(..., reset = "block_start")`. A true flag resets any built-in or custom learner once before predicting that trial, including in push mode. The first trial resets automatically.
- Declare pre-feedback outputs in `predictions` and learning-only parameters in `update`. `trend_help("delta")$update` now gives names instead of positions.
- Declare feedback with `functions = list(correct = ~ R == target)`. A learning rate such as `v.alpha ~ correct` can use the current outcome to update the next prediction. Parameters that predict the current response require information available before it.
- Use `make_emc(data, design, likelihood_trials = ~ !practice)` in place of `missingness = 0`. Learning and adaptive rules follow the full sequence. Fitting and model comparison score only the selected trials. `predict()` still simulates all trials.
- **SBC and recovery keep excluded responses fixed and refit selected trials at their exact RTs, without compression.** Ordinary fits default to `compress = TRUE` and `rt_resolution = 1/60` seconds. EMC2 rounds `rt` down before building the design, even with `compress = FALSE`. `get_data()` returns those same times. Use `rt_resolution = NULL` for exact times. The likelihood floor defaults to `log(1e-10)`.
- Supply `LT`, `UT`, `LC` and `UC` as trial columns for DDM and AccumulatR races. For censored RTs, use `rt = NA` and `missingness` codes 1 (lower), 2 (upper) or 3 (either tail). Use `NA` for recorded times. Simulation, recovery and SBC require an uncensored, untruncated design. Choose priors within the simulator bounds. Out-of-bounds draws stop simulation.

## Latent predictors

- `GaussianNoise()` comes from BYOM. Use `measurements = list(signal = GaussianNoise("EEG", .25))` and `v ~ signal`. The joint likelihood includes the recording once per trial.
- `design(hmm = hmm(c("engaged", "distracted")))` adds the factor `state`. Write `transition(engaged, distracted) ~ fatigue` to model one switch or `transition() ~ fatigue` for separate regressions on every switch. Staying is the reference. Omitted switches get intercepts.
- `draws()` reports parameters by state. `state_probabilities(fit)` gives smoothed probabilities by trial. `predict()` simulates new state paths. `likelihood_trials` skips the observation score while keeping the transition.
- Each HMM sequence stays in one likelihood group. A hidden value can affect the current response. A learner carrying that hidden value into later trials would need a different state model.

## Cognitive models

- Ordered probit and logit keep `cut ~ 1` and the sampled coefficient names. Mapped draws now have one row per trial and one column per finite threshold (`cut1`, `cut2`, …, or `cut` for binary responses). The linear scale gives the first threshold and log gaps. The natural scale gives cumulative thresholds. Use `coefficient()` for log-gap priors. Bounds on `cut` apply to the thresholds.

- `DDM()` uses rogR for likelihoods, gradients and simulation. Its parameterization is unchanged. Simulated data differ at the same seed.
- `DDM()` requires exactly two response levels, lower boundary first. For a recorded RT with `R = NA`, the likelihood sums the two boundary densities. For censored trials, it integrates over the specified interval for the known choice or both choices if unknown.
- DDM, LBA, LNR, RDM and SSRDEX fix omitted `t0` at 0.05 seconds. Include `t0 ~ 1` to estimate it.
- `LBA()`, `LNR()`, `RDM()`, `REXG()` and stop races use AccumulatR. `REXG()` uses positive ex-Gaussian times. `multinomial_probit()` is available. The circular diffusion density is normalized and MRI autoregression restarts at each run.
- `stop_signal_race()` is internal. Use `stop_signal(go = ..., stop = ..., signal = ...)` to combine ex-Gaussian or diffusion GO times with ex-Gaussian, lognormal or normal stopping. `SSEXG()` and `SSRDEX()` use ex-Gaussian stopping with ex-Gaussian and diffusion GO times respectively. **Weibull remains unsupported.**
- Supply `SSD` in seconds and `Inf` on go trials. A nonresponse has missing `R` and `rt`. Set `signal = "change"` for a response that starts at SSD, or supply `functions$lI` with level 1 for signal responses and level 2 for GO responses. `gf` and `tf` control GO and stop trigger failure. Lower bounds `exg_lb`, `exgS_lb` and `normS_lb` are nonnegative and default to zero. Negative and untruncated bounds from dev are unsupported.
- Use `design(functions = list(SSD = make_ssd(...)))` for participant-specific staircases. Predictions retain the recorded go and signal trials and regenerate delays. Use `adaptive = FALSE` to keep the original delays. A custom `adaptive()` rule can replace the staircase. Supply a finite delay predictor on go trials, e.g. `delay = ~ ifelse(is.finite(SSD), SSD, 0)`.
- `plot_ss_if()` and `plot_ss_srrt()` share observed SSD bins across participants and predictive draws. Use `probs = NULL` for fixed delays. Subset data frames before plotting to select participants or conditions.
- `ssrt_summary()` uses stop-predictor conditions. Choose `level = "combined"` for participants, `"fixed"` for fixed effects or `"population"` for a mixture over regenerated participants. The latter draws one new participant per observed participant and posterior draw.
- Replace `custom_model(likelihood_file, parameters, simulate, pointwise)` and the `dfun`, `pfun`, `rfun` and `Ttransform` hooks with `custom_model(file, parameters, outcomes, inputs, transforms)`. Both `log_likelihood` and `simulate` use C++ with mapped parameters. Supply one log density per trial, even for a sequence. Use `simulator = FALSE` for likelihood-only models. The usual EMC2 bounds, floor and RT resolution apply. Use `rt_resolution = NULL` for exact times. The final argument of `simulate` is `byom::RNG& rng`. Use `byom::uniform(rng)` or `byom::normal(rng)` for random draws. See `?custom_model` for the signatures.
- These dev helpers have no direct equivalent on this branch.
  - SEM and graphical models used `make_sem_structure()`, `make_SEM_diagram()`, `graphical_model()`, `align_loadings()` and `rotate_loadings()`.
  - Custom kernels reload from source without `fix_custom_kernel_pointers()`.
  - Data and version helpers were `cut_factors()`, `make_missing()` and `update2version()`.
