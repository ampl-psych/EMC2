# Summarize posterior SSRT moments for stop-signal models

Computes posterior summaries of the stop-time distribution mean and
standard deviation for EMC2 stop-signal models. For individual-level
summaries, SSRT moments are computed from each subject's posterior
`alpha` draws. For population-level summaries, implied individuals are
sampled from each posterior draw of the hierarchical multivariate normal
distribution before transforming to seconds. Trends on stop-distribution
parameters are not currently supported.

## Usage

``` r
ssrt_summary(
  emc,
  level = c("population", "individual", "condition"),
  probs = c(0.025, 0.5, 0.975),
  details = FALSE,
  stage = get_last_stage(emc),
  n_population = 1000,
  seed = NULL,
  data = NULL,
  condition_vars = NULL,
  condition_level = c("population", "individual"),
  thin = 1,
  filter = 0,
  length.out = NULL,
  subject = NULL,
  ...
)
```

## Arguments

- emc:

  A fitted EMC2 object using a stop-signal model.

- level:

  Character. `"population"` summarizes the marginal population
  distribution implied by the hierarchical mean and covariance draws.
  `"individual"` summarizes each subject's posterior `alpha` draws.
  `"condition"` maps stop parameters to design cells before computing
  SSRT moments. For `type = "single"` fits, the default is resolved to
  `"individual"` because no population distribution is sampled.

- probs:

  Numeric vector of quantiles to return.

- details:

  Logical. If `FALSE`, return a compact summary with only the SSRT mean
  and standard deviation rows, requested posterior summary columns,
  necessary subject/condition identifiers, and `n_population` where
  relevant. The full detailed summary is retained in the
  `"ssrt_details"` attribute. If `TRUE`, return the detailed summary
  directly, including technical metadata and population
  variance-decomposition rows.

- stage:

  Sampling stage passed to
  [`get_pars()`](https://ampl-psych.github.io/EMC2/reference/get_pars.md).

- n_population:

  Number of simulated population members per posterior draw. Used when
  `level = "population"`, and when `level = "condition"` with
  `condition_level = "population"`. Within each posterior draw, the same
  simulated members are evaluated in every condition. Controls the Monte
  Carlo approximation of population summaries; ignored for individual
  summaries.

- seed:

  Optional random seed used for population sampling.

- data:

  Optional data frame used to define condition cells when
  `level = "condition"`. Defaults to the fitted data.

- condition_vars:

  Optional character vector of columns defining condition cells. By
  default, variables appearing in stop-parameter formulas are used.

- condition_level:

  Character. Only used when `level = "condition"`. `"population"`
  samples implied individuals from each hierarchical population draw and
  summarizes each condition. `"individual"` maps each observed subject's
  `alpha` draws and returns subject-by-condition summaries.

- thin, filter, length.out:

  Passed to
  [`get_pars()`](https://ampl-psych.github.io/EMC2/reference/get_pars.md).

- subject:

  Select observed participants for `level = "individual"` or
  `level = "condition"` with `condition_level = "individual"`. Passed to
  [`get_pars()`](https://ampl-psych.github.io/EMC2/reference/get_pars.md)
  in those cases. Ignored for population summaries, which describe the
  population implied by the fitted hierarchical distribution.

- ...:

  Additional arguments passed to
  [`get_pars()`](https://ampl-psych.github.io/EMC2/reference/get_pars.md).

## Value

By default (`details = FALSE`), a compact data frame with one row for
each requested SSRT quantity:

- `ssrt_mean`:

  The mean stop finishing time on the seconds scale.

- `ssrt_sd`:

  The total standard deviation of stop finishing times on the seconds
  scale. For population summaries this combines the average
  within-person stop-time variance and the between-person variance in
  SSRT means.

The default output includes the `parameter`, posterior `mean`, posterior
`sd`, requested quantile columns, necessary subject/condition
identifiers, and `n_population` for population summaries.

The full detailed summary is stored in `attr(x, "ssrt_details")` when
`details = FALSE`, where `x` is the returned object. Calling
`ssrt_summary(..., details = TRUE)` returns this detailed data frame
directly. The detailed output also includes technical metadata columns
(`level`, `stop_family`, and `method`) and, for population summaries,
the additional rows:

- `between_subject_sd`:

  Returned for population summaries when `details = TRUE`. The standard
  deviation of individual SSRT means implied by the hierarchical
  population distribution.

- `mean_within_subject_sd`:

  Returned for population summaries when `details = TRUE`. The average
  individual stop-time standard deviation.

In all outputs, quantile columns are named by their percentages, for
example `2.5%`, `50%`, and `97.5%`.

Population summaries warn about non-finite calculations. The detailed
output reports `population_evaluations` and
`invalid_population_evaluations` for the individual moments required by
each quantity, across all posterior draws. It also reports
`posterior_draws`, `omitted_draws` (NA/NaN), `infinite_draws`
(retained), and `partial_draws` (finite population quantities computed
despite non-finite individual moments). Counts are separate for each
quantity and, where applicable, condition. These diagnostics do not
change missing-value handling or the summaries. A separate message flags
when the posterior mean of population mean SSRT exceeds its 97.5%
quantile, comparing finite draws only. This is an upper-tail sensitivity
flag, not a numerical-error test. The detailed `tail_dominated` column
records the flag for `ssrt_mean`; it is NA for other quantities or when
no finite draws are available.

## Details

Population summaries are not currently supported for models using
[`group_design()`](https://ampl-psych.github.io/EMC2/reference/group_design.md)
to include participant-level predictors. This applies to
`level = "population"` and to `level = "condition"` with
`condition_level = "population"`. Such summaries would require
specifying predictor values or their distribution in the target
population. Individual summaries remain supported, including
condition-specific summaries with `condition_level = "individual"`.
