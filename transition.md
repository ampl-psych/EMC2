## Changed API

| Old function or argument (EMC2 `dev`) | New function or argument (EMC2 with BYOM) |
|---|---|
| `make_emc(data, design, n_chains = 4)` | `model <- make_emc(data, design)`, then `fit(model, chains = 4)` |
| `run_emc()`, `fit(iter = ...)` | `fit(model, warmup = ..., adapt = ..., iterations = ...)` |
| `stop_criteria` | `rhat`, `ess`, `max_iterations` |
| `cores_for_chains`, `cores_per_chain`, `n_cores` | `cores` in total |
| `fileName` for fitting | `checkpoint` to save, `resume = TRUE` to continue |
| `group_design()`, `group_design =` | `design(formula = mixed(subjects = v ~ condition, item = v ~ 1), ...)` |
| `get_group_design()` | `summary(model)` |
| `type = "blocked"`, `par_groups` | `make_emc(..., covariance_blocks = ...)` |
| `design(parameter_design = ...)` | `cbind()`, `contrast()` or `derive()` inside `formula` |
| Earlier BYOM `parameter_designs()` | `BYOM::design_matrices(formulas, data)` |
| `make_emc()` with lists of data and designs | `joint_model(speed = first, choice = second)` using prepared models |
| `prior_help()`, `prior(design, ...)` | `prior_template(model)`, then `model <- prior(model, ...)` |
| `prior_list` with `theta_mu_mean`, `theta_mu_var`, `v`, `A` | `make_emc(..., prior = list(mean = ..., covariance = ..., df = ..., scale = ...))` |
| `parameters(prior_object, N = n)` | `parameters(sample_prior(model, n), "fixed", "coefficient")` |
| `get_pars(fit, "mu")` | `draws(fit, "fixed", "coefficient")` |
| `get_pars(fit, "alpha")` | `coefficient_draws(fit)` for participant coefficients |
| `get_pars(fit, "alpha", map = TRUE)` for `v ~ condition` | `draws(fit, "combined", "natural", ~ condition)` |
| `"sigma2"`, `"Sigma"`, `"correlation"` with `map = FALSE` | `"variance"`, `"covariance"`, `"correlation"` with `scale = "coefficient"` |
| `get_pars(fit, "LL")` | `fit$draws$log_likelihood` by participant or observed grouping combination |
| `check()`, `gd_summary()`, `ess_summary()` | `diagnostics(fit)` |
| `credible()` | For contrast draws `x`, use `quantile(x, c(.025, .975))` or `mean(x > 0)` |
| `hypothesis(..., selection = "mu", N = n)` | `hypothesis(..., selection = "fixed", prior_draws = n)` |
| `plot_pars()` | `plot_chains(fit)` or `plot_posterior(fit, prior = TRUE)` |
| `plot_design()` | `plot(design, p_vector)` |
| `apply_kernel()`, `plot_trend()` | `x <- trajectories(fit)`, then `plot(x)` |
| `predict(prior_object)`, `predict(fit, hyper = TRUE)` | `predict(model)` for prior prediction, `predict(fit, regenerate = "subjects")` for new participants |
| `predict()` with `data`, `expand`, `functions` or `return_trialwise_parameters` | Pass these to `make_data()` |
| `conditional_on_data = TRUE` | `history = "observed"` |
| `missingness = 0` | `make_emc(..., likelihood_trials = ~ !practice)` excludes practice trials from scoring |
| `design(TC = ...)` | Supply truncation limits (`LT`, `UT`) and censoring limits (`LC`, `UC`) as trial columns in seconds |
| `kernel_args$q_reset_column`, `kernel_args$belief_reset_column` | `make_kernel(..., reset = "block_start")` |
| `register_kernel(kernel_parameters, file)`, `custom_kernel` | `k <- register_kernel(file, parameters)`, then `make_kernel("reward", k)` |
| `custom_model(likelihood_file, parameters, simulate, pointwise)` | `custom_model(file, parameters, outcomes, inputs, transforms)` |
| `recovery(fit, true_pars)` | `recovery(model, truth = true_pars)` |
| `run_sbc(replicates = n)`, `recover_sbc()` | `sbc(model, simulations = n, samples_folder = path)`. Reuse the folder to resume |
| `plot_sbc_ecdf()`, `plot_sbc_hist()` | `plot(result, type = "ecdf")` or `type = "histogram"` |
| `run_bridge_sampling(fit)`, `get_BayesFactor(m1, m2)` | `b <- bridge_sampling(fit)`. For two results use `exp(b1$logml - b2$logml)` |
| `add_ICs_MLL()`, `compare(sList, ...)` | `assess(fit, method = "waic")` or `compare(list(A = a, B = b), method = "waic")` |
| `waic_warnings()` | `assess(fit, method = "waic")$results$waic$pointwise[, "p_waic"]` |
| `compare_subject()` | `summary(comparison, by = ~ subjects)` for trial scores by participant |
| `model_averaging()` | `model_average(comparison, method = "stacking")` or `method = "bma"` |

## Changed functionality

| Old behavior | New behavior |
|---|---|
| `map = FALSE` returned coefficients. `map = TRUE` mapped them to design cells. | `scale = "coefficient"` gives the weights. `"linear"` applies the design. `"natural"` also transforms the result into model units. |
| `get_pars()` defaulted to population coefficients. | `draws(fit)` defaults to `"combined"` on the natural scale, one value per design row. `"fixed"` sets deviations to zero. `"random"` gives deviations alone on the coefficient or linear scale. |
| `map = TRUE` with `"mu"` averaged the fitted participants at each draw. | `draws(fit, "mean", "natural")` averages over new participants before learning updates. For the old target, average `"combined"` values across participants within each draw and condition. |
| Mapped variation described fitted participants. `"covariance"` returned off-diagonal entries. | Variance, covariance and correlation describe each population separately, averaging over the others. Two drift rates and one threshold give a 3 × 3 covariance matrix. |
| Mapping averaged trials within cells and split numeric predictors with more than six values at the median. | `~ condition` keeps conditions separate. `~ 1` averages all conditions. Distinct combinations of omitted predictors get equal weight. Numeric values stay intact. |
| `parameters()` pooled chains. `summary()` included participant coefficients. | `parameters()` preserves chains in a `posterior::draws_array`. `summary(fit)` defaults to fixed coefficients, `credint(fit)` to natural population means. |
| `hypothesis()` returned one Bayes factor. | `$BF10` gives the old ratio. `$BF01` measures support for equality. Tests default to fixed coefficients or, with a formula, fixed linear contrasts. |
| `type = "single"` was required for one participant. | Ordinary formulas give fixed effects for one participant and correlated participant effects for several. Explicit random terms or `mixed()` specify the entire structure. |
| Three chains by default, with separate stage criteria. | Four chains by default. `iterations` is the minimum per chain, including saved draws. Sampling continues until all monitored values pass split Rhat (default < 1.1) and optional bulk ESS targets, or `max_iterations` is reached. |
| Stop-signal fits kept exact reaction times. | `make_emc()` rounds times down to 1/60 s by default, even with `compress = FALSE`. Use `rt_resolution = NULL` for exact times. |
| Omitted `t0` was zero in DDM, LBA, LNR, RDM and SSRDEX. | The default is 0.05 s. Use `t0 ~ 1` to estimate it. |
| Data levels overrode `Rlevels`. | Declared response order takes precedence. DDM requires two levels, lower boundary first. |
| `REXG()` could simulate negative finishing times. | AccumulatR uses positive ex-Gaussian finishing times. |
| `at = "lR"` updated on the first response label. Learning windows counted expanded rows. | `at = "trial"` updates once per trial. `beta_binomial_window` counts trials. Resets precede prediction. |
| Simulation normally reused recorded feedback. | `history = "simulated"` updates learning and adaptive rules from simulated outcomes. `adaptive = FALSE` keeps the recorded schedule. |
| Excluded trials used a missingness code. | Learning and prediction use all trials. Fitting and comparison score selected trials. Recovery and SBC keep excluded responses fixed and refit uncompressed data at exact times. |
| Joint coefficients used names like `speed\|v`. | `speed.v` names the same coefficient. `draws()` reports components together. `predict()` returns tables matched by `postn`. Select one with `component = "speed"`. |
| `recovery()` checked an existing fit against known values. | `recovery()` simulates and refits datasets. Simulation-based calibration (SBC) draws the generating values from the joint prior. |
| `compare()` reported multiple criteria. DIC could use the best draw. | The default is leave-one-out prediction of a trial. DIC uses deviance at the posterior mean. `"bpic_approx"` doubles the DIC penalty. `"evidence"` reports −2 times log evidence. |
| `model_averaging()` compared two sets of models using information criteria. | Stacking uses held-out predictive performance. Bayesian model averaging (`"bma"`) uses posterior model probabilities. |
| Custom likelihoods handled mapping and could use R simulators. | C++ callbacks receive mapped parameters. Return one log density per trial and supply `simulate()` or set `simulator = FALSE`. |

## New functionality

- Fit crossed or nested effects with `mixed()`. In `fixed`, use `effect(v, condition) ~ age` to let age predict a condition effect.
- Share an intercept with `cbind(a, b) ~ 1`. Use `cbind(a, b) ~ contrast(rate)` to estimate the difference relative to `a`.
- Set priors on averages and differences in model units, or use `coefficient()` for fitted weights. Use `lkj()` to separate correlation and standard deviation priors.
- Test condition contrasts, population means, positive variances, nonzero covariances, correlations and SD ratios with `hypothesis()`.
- Regenerate selected effects in `draws()` or `predict()`, for example new participants with fitted items.
- Fit and simulate crossed learning models with a single learning history per participant. Item effects can change the weight on learning while the learning rate stays shared across items.
- Define feedback with `reward = ~ R == target` and staircases with `adaptive()`. Sequential kernels use `reset()`, `predict()` and `update()`.
- Evaluate new participants with `holdout = ~ subjects`. Use `"kfold"` for K-fold or `"lfo"` for leave-future-out validation.
- Fit `multinomial_probit()` or use a finalized race model via `AccumulatR_model()`.
- Use `stop_signal(signal = "change")` for a response starting at the signal. Summarize stop-signal reaction times with `ssrt_summary()`.
- Open saved replications with `BYOM::read_replication()`. Plot recovery from either study with `plot(result, type = "recovery")`.

## Still To Do/dropped

- Resuming old EMC2 fits, manual chain management and particle-sampler tuning. Refit from the original data.
- Fitting only the population model to participant estimates (`run_hyper()`).
- The `make_random_effects()` helper for simulating participant coefficients from supplied means and covariances.
- Structural equation, graphical and infinite-factor models, including loading rotation, alignment and path diagrams.
- Independent inverse-gamma variance priors (`diagonal-gamma`).
- Weibull stopping and negative or unbounded lower limits for stop races.
- `make_missing()` and simulation of censored or truncated data in prediction, recovery and SBC.
- Likelihood profiles (`profile_plot()`) and correlation or loading plots (`plot_relations()`).
