# Create a kernel specification

Create a kernel specification

## Usage

``` r
make_kernel(
  cov_names,
  type,
  par_input = NULL,
  kernel_args = NULL,
  custom_kernel = NULL,
  at = "lR",
  at_mode = "filter"
)
```

## Arguments

- cov_names:

  Character vector of covariate column names to apply the kernel to.

- type:

  Character string specifying the kernel type (e.g. `"delta"`,
  `"exp_incr"`). See
  [`trend_help()`](https://ampl-psych.github.io/EMC2/reference/trend_help.md)
  for all options.

- par_input:

  Optional character vector of parameter names to use as additional
  inputs to the kernel.

- kernel_args:

  Optional named list of kernel-specific arguments. Currently supported:

  `q_reset_column`

  :   For delta-family kernels (`"delta"`, `"delta2kernel"`,
      `"delta2lr"`) only. Name of a logical or integer column in `data`
      indicating trials on which the Q-value should be reset to `q0`
      before the prediction error is computed. `TRUE`/`1` triggers a
      reset; `FALSE`/`0` does not.

  `belief_reset_column`

  :   For DBM-family kernels (`"beta_binomial"`,
      `"beta_binomial_decay"`, `"beta_binomial_window"`, `"dbm"`,
      `"tpm"`) only. Name of a logical or integer column in `data`
      indicating trials on which the predictive distribution should be
      re-initialised, that is, all preceding observations should be
      forgotten. `TRUE`/`1` triggers a reset; `FALSE`/`0` does not.

- custom_kernel:

  A custom kernel registered with
  [`register_kernel()`](https://ampl-psych.github.io/EMC2/reference/register_kernel.md).
  Required when `type = "custom"`.

- at:

  If `NULL`, the kernel is applied to every row in `dadm`. If a factor
  column name (e.g. `"lR"`), the kernel is applied only to entries
  corresponding to the first level of that factor and fed forward to the
  other levels. Defaults to `"lR"`. For DDMs, `at` should be set to
  `NULL`.

- at_mode:

  Controls how the `at` factor is used during kernel computation.

  `"filter"` (default)

  :   Only rows corresponding to the first level of `at` are passed to
      the kernel. The resulting Q-value is then broadcast to all other
      rows within the same trial. Use this when all accumulators share
      the same covariate value on a given trial.

  `"push"`

  :   All rows are passed to the kernel, allowing each accumulator row
      to carry a different covariate value. Q-value updates are computed
      per row but only take effect at the start of the *next* trial
      (i.e. the next first-level row of `at`), ensuring that
      within-trial updates do not contaminate Q-values on other rows of
      the same trial. Use this when covariate values differ across
      accumulators within a trial (e.g. per-symbol feedback in RL models
      with multiple accumulators).

## Value

An object of class `emc2_kernel`.

## See also

[`make_base()`](https://ampl-psych.github.io/EMC2/reference/make_base.md),
[`make_trend()`](https://ampl-psych.github.io/EMC2/reference/make_trend.md),
[`trend_help()`](https://ampl-psych.github.io/EMC2/reference/trend_help.md)
