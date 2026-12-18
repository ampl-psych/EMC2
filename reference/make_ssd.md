# Create a stop-signal delay generator

`make_ssd()` returns a function that can be supplied to the `functions`
argument of
[`make_data()`](https://ampl-psych.github.io/EMC2/reference/make_data.md)
to generate the `SSD` column for stop-signal simulations. It supports
both fixed SSD values and staircase procedures. Staircases can be
configured globally or separately for any combination of grouping
factors (e.g., subjects, stimulus categories). By default, a separate
staircase is maintained for each subject (using the `subjects` column in
the data) so that every participant starts at `SSD0`.

## Usage

``` r
make_ssd(
  values = NULL,
  p = NULL,
  staircase = TRUE,
  SSD0 = 0.25,
  stairstep = 0.05,
  stairmin = 0,
  stairmax = Inf,
  p_stop = 0.25,
  factors = NULL,
  formula = NULL,
  staircase_up = NA,
  staircase_down = NULL,
  UC = NULL
)
```

## Arguments

- values:

  Numeric vector of fixed SSD values. Supply this when
  `staircase = FALSE`. If `NULL` (the default) the generator will create
  staircase trials.

- p:

  Numeric vector of probabilities corresponding to `values`. When its
  length equals `length(values)` the entries are interpreted as the
  proportion of trials allocated to each SSD level (they need not sum to
  1, the remainder is treated as go trials). If `length(p) == 1` the
  value specifies the overall stop-trial probability and SSD levels are
  sampled uniformly. When `NULL`, the default overall stop probability
  is taken from `p_stop`.

- staircase:

  Either a logical flag (default `TRUE`) indicating whether to use a
  staircase, or a list describing staircase settings. A single staircase
  specification is a list with elements `SSD0`, `stairstep`, `stairmin`,
  `stairmax`, and `p`. A list of such lists can be supplied to configure
  multiple staircases.

- SSD0, stairstep, stairmin, stairmax:

  Default staircase parameters used when `staircase = TRUE` or when a
  group-specific specification omits the corresponding field.

- p_stop:

  Default probability of a stop trial for staircase modes (and for fixed
  SSDs when `p` is omitted). Must lie between 0 and 1.

- factors:

  Character vector of additional column names defining separate
  staircases within each participant. Participants are always separated
  when a `subjects` column is present. `NULL` adds no grouping
  variables.

- formula:

  Optional formula specifying the grouping structure, e.g.
  `SSD ~ S | subjects`. The right-hand side (and, if present, the
  conditioning part beyond the `|`) are converted into grouping factor
  names. The `factors` argument and the variables implied by the formula
  are combined.

- staircase_up:

  Character vector listing the response labels (or `NA`) that should
  increase the staircase on the next stop trial. Defaults to `NA`,
  matching the classic rule where successful inhibition yields an `NA`
  response.

- staircase_down:

  Character vector listing response labels that should decrease the
  staircase. If `NULL` (the default), any stop-trial outcome not matched
  by `staircase_up` will decrease the staircase.

- UC:

  Optional response deadline (seconds) used by the trial-by-trial
  staircase (see Details): a response slower than `UC` is unobserved in
  the experiment, so the staircase treats it as a non-response. Ignored
  when `NULL`; when the data carry a `UC` column that is used instead.

## Value

A function of a data frame that returns a numeric vector of SSDs. The
function carries class `emc_ssd_function` (and the `pretrial` attribute)
so that
[`make_data()`](https://ampl-psych.github.io/EMC2/reference/make_data.md)
can attach the generated staircase specifications to the simulated data
or run the staircase trial by trial.

## Details

The generator can be used in two places:

- `make_data(functions = list(SSD = make_ssd(...)))`: SSDs are assigned
  once for the whole data set and a staircase is run inside the model's
  random function. This is the vectorised path and requires that no
  parameter depends on SSD.

- `design(functions = list(SSD = make_ssd(...)))`: the generator is a
  pre-trial design function.
  [`make_data()`](https://ampl-psych.github.io/EMC2/reference/make_data.md)
  then simulates trial by trial (the `conditional_on_data = FALSE`
  path): on each trial the generator steps the staircase from the
  previous stop trial's outcome and assigns the current trial's SSD
  before the parameters for that trial are computed. This is required
  when a trend makes a parameter depend on SSD (e.g. a `slin_incr`
  kernel of `SSD` on `muS`). With fitted data the default (conditional)
  simulation keeps the observed SSDs, e.g.
  `predict(emc, conditional_on_data = TRUE)`; the unconditional
  simulation (the default of
  [`predict()`](https://rdrr.io/r/stats/predict.html) when the design
  holds the generator) re-runs the staircase.

## Examples

``` r
# Fixed SSDs sampled on 25% of trials
ssd_fixed <- make_ssd(values = c(.26, .35, .46), p = rep(.25 / 3, 3), staircase = FALSE)

# Staircase with default parameters operating per subject and stimulus
ssd_stair <- make_ssd(factors = c("subjects", "S"))

# Different starting SSDs for participants with IDs "a" and "b".
# Names must match participant IDs; other settings retain their defaults.
ssd_by_subject <- make_ssd(
  factors = "subjects",
  staircase = list(
    a = list(SSD0 = .15),
    b = list(SSD0 = .30)
  )
)
```
