# BYOM integration record

Branch `codex/byom-integration`, based on EMC2 `AccumulatR` commit `7d31b163`.
BYOM source remains in `AmortizedHierarchical/LMM` on
`codex/byom-emc2-integration`. The original EMC2 checkout was not changed.

## Responsibility boundary

- EMC2: cognitive declarations, model-specific observation preparation, native
  likelihood kernels, simulators and domain graphics.
- BYOM: numerical design construction, Gaussian coefficient hierarchy and full
  Huang--Wand covariance, native row-wise mapping, sampler, analytic population
  moments, individual draws and conditional generation of new random levels.
  Likelihood evaluation and simulation use the same BYOM mapping interface.
- AccumulatR: race specification, accumulator expansion, prepared native race
  likelihoods and simulation.
- posterior: standard draw-array representation and generic posterior summaries.

The participant sampling design and observation reporting design use exactly the
same fixed and random coordinates. One native factor evaluates a participant's
complete observations. BYOM applies the observation design before links;
constants do not become random coefficients. Affine parameter-design compositions
are flattened by BYOM once during setup. Compression reuses the original designs.

The fit object is a named model/fit/data/design container. No PMwG chain-list or
proposal-state representation is reconstructed. Prior and posterior queries share
BYOM's `draws()` implementation. Simulation obtains complete participant
coefficients through the public `coefficient_draws()` provider interface.
Conditional new-individual simulation retains
one joint population draw across the whole replicated dataset.

## Numerical and end-to-end evidence

September 30, 2026, before the final legacy-code cleanup (`43aed9da`).
These measurements are the integration baseline, not new cleanup benchmarks.
One seed, 729. Each case used the first 24 observations of the
first three Forstmann participants, with the original factor levels retained.
DDM formulas: `v ~ S`, `a ~ E`, `t0 ~ 1`; other parameters fixed at model defaults.
AccumulatR two-choice lognormal race: `m ~ lM`, `s ~ 1`, `t0 ~ 1`, where
`lM = S == lR`. Gaussian population prior covariance `.3 I`; Huang--Wand df 2,
scale .15. Means were zero except `t0=log(.15)`; LNR additionally used
`m=m_lMTRUE=-1`, `s=log(.3)`. No RT rounding.

Each run used four chains, 384 warm-up and 4,096 retained iterations. Runs started
with a 1,024-iteration retained horizon and resumed to 4,096 with the same
checkpoint and seed. Original draw prefixes were identical after continuation.
All construction, warm-up and rejected proposal costs are included below.

| Case | Maximum rank Rhat | Minimum rank bulk ESS | Participant likelihood rows | Compact trial evaluations | Mean candidates/callback | Rows in batches >1 |
|---|---:|---:|---:|---:|---:|---:|
| DDM | 1.018615 | 146.080 | 278,201 | 6,676,824 | 3.796981 | 94.07% |
| AccumulatR LNR | 1.028119 | 131.973 | 268,371 | 6,440,904 | 3.957866 | 95.86% |

Diagnostics cover every stored fixed coefficient, random coefficient, covariance
coordinate and participant log likelihood. These tiny examples establish an
operational integration, not improved ESS efficiency or scalability to hundreds
of participants. The sampler algorithm is unchanged. Compact trial counts do not
measure internal density/CDF or solver calls.

Original installed EMC2 likelihoods were captured before replacing any native
code. Prepared DDM and AccumulatR LNR callbacks matched them within `1e-9` over
three candidate vectors at each of three sites. Batched, permuted and single-row
calls agreed; duplicated-trial compressed and uncompressed totals agreed. The
legacy LNR constructor also matched its existing native endpoint. The invalid
three-component mixture case with two sampled weights `.8,.8` now reaches the
likelihood floor before calling AccumulatR with a negative reference weight.

The baseline mapping probes covered affine compositions, coefficient
pretransforms, constants and validity flags against the original implementation.

Prior/individual mapping, analytic population means/variances/covariances,
posterior draw conversion, trace plots, fitted and new-individual predictions,
serialization and resumed sampling were exercised. Focused BYOM tests cover
full prior covariance, group-specific means, exact fixed constants including
`log(0)`, affine design composition and shared sampling/reporting coordinates.

Reproduce the from-scratch model configurations with
`Rscript examples/byom_integration.R`. Local logs, original likelihood references,
fit files and checkpoints are in `build/integration/`; the build directory is
excluded from package builds and version control.

## Deliberate API changes and remaining work

`make_emc(..., chains, prior, group_design, blocks)` and
`fit(..., iterations, warmup, seed, checkpoint, resume)` replace sampler types and
four PMwG stages. `draws()` is structured BYOM output; `parameters()` returns a
standard posterior draw array. Old `mu`/`alpha`/`sigma2` selectors and mapping
switches become explicit selections and scales. RT rounding is opt-in. Population
moments refer to a new population unit, rather than empirical fitted participants.

The front end takes one dataset and one participant grouping. Both the fit
container and native provider use that single supported structure. Joint-dataset
branches were removed. Crossed models remain available directly in BYOM. The old factor/SEM/diagonal-gamma
priors, R likelihood callbacks, stage-based diagnostics, automatic thinning,
bridge evidence and saved PMwG objects are not supported.

The old EMC2 sampler, design-matrix builder, parameter mapper and trend engine
are removed. Formula construction, parameter mapping, hierarchy sampling and
population moments belong to BYOM. The front end rejects nonlinear coefficient
pretransforms until population reporting supports them. Future trend support
must use BYOM's mapping stages.

The baseline two-subject MRI probe matched an independent normal GLM likelihood
and mapped parameter contributions; event contrast matrices agreed with R.
Intrinsic likelihood kernels and simulators remain. They have not all received
end-to-end fitting comparisons.

The package retains focused tests for joint posterior selection, BYOM design and
mapping integration, and numerical domain behavior. Legacy sampler snapshots,
trend tests, tutorials, bundled fitted objects and the generated old website are
removed. This cleanup's build and focused-test results are recorded separately
from the baseline sampling measurements above.

## Baseline cleanup verification

The final cleanup was built from clean native objects on September 30, 2026.
All seven retained test files passed (47 assertions). They cover joint draw
alignment, analytic BYOM population mapping and retained model simulations.

The DDM and AccumulatR LNR provider probe used the original integration data and
three coefficient vectors per participant. Native likelihoods agreed with the
captured original values within `1e-9`; individual natural-scale reporting agreed
within `1e-13`. Batched, permuted and individual calls, plus compressed and
uncompressed duplicates, agreed. This probe used 90 participant likelihood rows.

A separate seed-729 smoke run used the same three-participant configurations and
priors as above, two chains, 32 warm-up iterations and 16 retained iterations,
then resumed to 24 retained iterations. Earlier draws remained identical after
save/read and native checkpoint continuation. Fitted and new-individual
predictions, standard posterior arrays and trace/correlation plots passed.
These short runs check API execution, not convergence or efficiency.

| Case | Total participant likelihood rows | Compact trial evaluations | Callbacks | Mean rows/callback | Grouped rows |
|---|---:|---:|---:|---:|---:|
| DDM | 62,721 | 1,505,304 | 5,405 | 11.6043 | 98.70% |
| AccumulatR LNR | 57,383 | 1,377,192 | 5,053 | 11.3562 | 98.78% |

One-regressor MRI simulation also preserves and replaces the original response
column. Logs and scripts are in `build/cleanup/`. The native BYOM sampler itself
was not changed.

Removed functionality includes standalone trend kernels/simulation, likelihood
profiles, legacy random-effect generation, R-only go/no-go diffusion, multinomial
probit and stop-signal model paths, and their dedicated plots. SEM and independent
participant fitting have no retained EMC2 implementation. Models without a native
provider are outside this baseline. Old tutorials, generated website, stored fits
and deployment/check workflows depending on the previous package distribution
were removed. Local installation and the current example remain the supported
development entry points.
