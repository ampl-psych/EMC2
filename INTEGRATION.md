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
  Ordinary simulation mapping also calls BYOM; only standalone trends retain
  EMC2's previous mapping pipeline.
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

September 30, 2026. One seed, 729. Each case used the first 24 observations of the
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

Ordinary simulation and likelihood evaluation use the same native mapper.
Affine compositions, coefficient pretransforms, constants and validity flags
matched the original mapping reference. Unconditional simulation previously
applied pretransforms and constants twice; it now applies them once. Conditional
and unconditional simulation probes passed, including standalone trends.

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

The front end currently takes one dataset and one participant grouping. Native
likelihood composition is prepared for multiple dataset components, but joint
reporting semantics and a joint-dataset front end are not connected. Crossed
models remain available directly in BYOM. The old factor/SEM/diagonal-gamma
priors, R likelihood callbacks, stage-based diagnostics, automatic thinning,
bridge evidence and saved PMwG objects are not supported.

Trends and nonlinear coefficient pretransforms are not silently approximated:
fitting rejects them until their reporting semantics are integrated. Mapping
stages remain available in BYOM's native plan. Standalone trend simulation
remains in EMC2. The two-subject MRI probe matched an independent normal GLM
likelihood and its mapped parameter contributions; event contrast matrices agreed
with R. Other native endpoints retain their numerical kernels; they have not all
received end-to-end fitting comparisons in this integration.
