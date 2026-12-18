# BYOM alpha

## Checks before release

- [ ] Extend the crossed learning replay check to checkpoint continuation, replica exchange and parallel refits.
- [ ] Check saved recovery and SBC studies with custom providers. The study identifier includes the graph and function bodies. Native settings and captured values that change the model need a distinct `target_id`.
- [ ] Check which coefficients receive any likelihood information after trial selection. In a stop race a column can be nonzero only on trials where its accumulator is inactive. EMC2 knows which accumulators are active.
- [ ] Check prediction and SBC against the fitted likelihood at parameter bounds. EMC2 floors the likelihood outside the bounds, while simulation stops. Use priors and transformations that generate valid parameters.

## BYOM

- [ ] Align formula support across constructors. The native formula parser rejects some combinations of `*` and `:` that R accepts in `design_matrices()`.
- [ ] Allow `coefficient_model()` to combine `mixed()` with measured group variables (`observed`) and separate likelihood blocks. Population regressions already use `intercept()` and `effect()`.
- [ ] Keep population summaries available for unaffected parameters when one parameter uses nonlinear `derive()`. Decide which additional transformations can be integrated accurately. A custom mapping also needs to declare whether random contributions can be separated.
- [ ] Support calculated parameters in explicit `byom_graph()` designs.
- [ ] Extend `hypothesis()` beyond scalar equalities where the null prior is well defined. Covariance, correlation, variance and SD-ratio tests currently use coefficient-scale Huang–Wand or LKJ priors. Compare a zero-variance model by fitting the reduced model separately.
- [ ] Allow recovery from explicit generating values for custom covariance structures. Currently these require joint draws.
- [ ] Declare which factors share a learning history. The holdout check currently covers each factor separately. Holding out an item can still pass its response into later training trials for that participant. Use whole participant holdouts or leave-future-out by participant.

## EMC2 integration

- [ ] Extend `joint_model()` to crossed effects and partially shared participant effects. Currently each sampled coefficient needs a participant deviation in multi-participant models. Fixed priors are independent across components.
- [ ] Simulate crossed learning histories for prediction, recovery and SBC. Fitting can already share a history when the within-participant effects enter after learning.
- [ ] Handle item effects that change a shared learning state. Changing an early learning rate can affect every later trial. Adaptive rules, lags, feedback callbacks and ordered likelihoods also need the full participant sequence.
- [ ] Rebuild custom trend coding that depends on simulated outcomes. Currently the coding matrix is fixed. Use trial functions for changing inputs.
- [ ] Support population moments after nonlinear coefficient pre-transforms. Keep summaries of learning trajectories distinct from moments of the static design.
- [ ] Simulate the same truncation and censoring scheme used for fitting. Prediction, recovery and SBC currently need uncensored, untruncated designs.

## Remaining EMC2 dev functionality

- [ ] Support structural equation models and graphical models, including path diagrams.
- [ ] Support the infinite factor model, factor scores, rotation and alignment of loadings, and selection by credible loadings (`cut_factors()`).
- [ ] Decide whether to offer independent inverse-gamma variance priors as in `diagonal-gamma`. Independent covariance blocks alone give a different prior.
- [ ] Restore likelihood profiles (`profile_plot()`) and plots of population correlations or loadings with credible intervals (`plot_relations()`).
- [ ] Provide a way to apply censoring, truncation and contamination rules to existing data (`make_missing()`).
- [ ] Track Weibull stopping and negative or untruncated lower bounds for stop races in AccumulatR.

See EMC2’s `compatibility.MD` for renamed functions and changes to calling conventions.
