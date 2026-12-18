# Define a Custom C++ Likelihood

Compile a likelihood for use with
[`design()`](https://ampl-psych.github.io/EMC2/reference/design.md),
[`make_emc()`](https://ampl-psych.github.io/EMC2/reference/make_emc.md)
and [`fit()`](https://ampl-psych.github.io/EMC2/reference/fit.md),
including joint models and parallel sampling.

## Usage

``` r
custom_model(likelihood_file, parameters, simulate = NULL, pointwise = FALSE)
```

## Arguments

- likelihood_file:

  Path to a self-contained C++ source file defining
  `double log_likelihood(emc2::Parameters pars, emc2::Data data, double* pointwise)`.

- parameters:

  Character vector of unique parameter names, in the order used by the
  likelihood. Parameters are supplied on the sampled scale.

- simulate:

  Optional R function `function(pars, data)` returning a data frame with
  simulated outcomes for one participant. `pars` is a named vector;
  `data` is the supplied trial template. Participant IDs are retained.

- pointwise:

  Logical. Whether the likelihood can also supply one log likelihood
  contribution per data row. Required for WAIC.

## Value

A model function to pass to `design(model = ...)`.

## Details

All input columns except `subjects` must be ordinary numeric or integer
vectors. They reach C++ in their supplied order, with row order
preserved within participants. Categorical coding, missing values,
transformations, bounds and any likelihood floor are the responsibility
of the likelihood. Custom data are not compressed or rounded. Formulae,
trends and automatic parameter mapping are not applied to custom models.

The header `EMC2/custom_model.hpp` is included automatically. Its
read-only views provide `pars[i]`, `pars.size`, `data(row, column)`,
`data.column(column)`, `data.nrow` and `data.ncol`, with zero-based
indexing. Evaluation must be deterministic and safe to call
concurrently: use no R/Rcpp API, R random numbers or shared mutable
state inside `log_likelihood`. Ordinary C++ local variables and
standard-library mathematics can be used. `EMC2/wald.hpp` provides
`emc2::Wald` with native `log_density(t, boundary, drift)` and
`log_survival(t, boundary, drift)` functions for a fixed starting point
and unit diffusion. Construct it at file scope so its function pointers
are resolved on the R thread when the compiled likelihood is loaded.

Always return the total log likelihood, allowing negative infinity for
impossible parameters. When `pointwise` is non-null, fill its
`data.nrow` entries with contributions summing to that total. Use zero
for rows that do not contribute. The pointer is null during ordinary
sampling. With `pointwise = FALSE`, it is always null and WAIC is
unavailable. Observation units and conditioning must be appropriate for
the intended WAIC comparison.

Simulation uses the optional R function, outside the threaded sampler.
[`make_data()`](https://ampl-psych.github.io/EMC2/reference/make_data.md)
accepts `data` as a template; without it, `n_trials` creates a template
containing only `subjects`. Prediction supplies the original data. The
simulator controls which outcomes and histories are regenerated and must
preserve the template's rows and column order.

Compilation requires a C++17 compiler and uses
[`Rcpp::sourceCpp()`](https://rdrr.io/pkg/Rcpp/man/sourceCpp.html).
Source is retained in the model and recompiled on first use in a new R
session; no compilation occurs in the sampling loop. External includes
must be available through installed packages (use `Rcpp::depends` as
needed).

## Examples

``` r
if (FALSE) { # \dontrun{
model <- custom_model(
  system.file("examples", "normal_likelihood.cpp", package = "EMC2"),
  parameters = c("mu", "log_sd"), pointwise = TRUE,
  simulate = function(pars, data) {
    data$y <- rnorm(nrow(data), pars["mu"], exp(pars["log_sd"]))
    data
  })
dat <- data.frame(subjects = rep(1:4, each = 20), y = rnorm(80))
des <- design(model = model)
samples <- make_emc(dat, des)
# samples <- fit(samples, cores_per_chain = 4)
} # }
```
