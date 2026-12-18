# Gelman-Rubin Statistic

Returns the Gelman-Rubin diagnostics (otherwise known as the R-hat) of
the selected parameter type; i.e. the ratio of between to within MCMC
chain variance.

## Usage

``` r
# S3 method for class 'emc'
gd_summary(
  emc,
  selection = "mu",
  omit_mpsrf = TRUE,
  stat = "max",
  stat_only = FALSE,
  digits = 3,
  ...
)

gd_summary(emc, ...)
```

## Arguments

- emc:

  An emc object

- selection:

  A Character vector. Indicates which parameter types to check (e.g.,
  `alpha`, `mu`, `sigma2`, `correlation`).

- omit_mpsrf:

  Boolean. If `FALSE` also returns the multivariate point scale
  reduction factor (see
  [`?coda::gelman.diag`](https://rdrr.io/pkg/coda/man/gelman.diag.html))
  of the halved chains.

- stat:

  A string. Should correspond to a function that can be applied to a
  vector, which will be performed on the vector/rows or columns of the
  matrix of the parameters

- stat_only:

  Boolean. If `TRUE` will only return the result of the applied stat
  function, otherwise returns both the stat result and the result of the
  function on all parameters.

- digits:

  Integer. How many digits to round the output to

- ...:

  Optional additional arguments that can be passed to `get_pars`

## Value

A matrix or vector of R-hat values for the selected parameter type.

## Details

Uses split-Rhat: halve each chain and compute
`sqrt(((n - 1) / n * W + B / n) / W)`, where `n` is the half-chain
length, `W` the mean within-half-chain variance and `B / n` the variance
of the half-chain means. The same statistic drives
[`fit()`](https://ampl-psych.github.io/EMC2/reference/fit.md)'s stop
rules. It omits the degrees-of-freedom correction and log transform used
by
[`coda::gelman.diag()`](https://rdrr.io/pkg/coda/man/gelman.diag.html)
in EMC2 up to version 3.4.1, so values may be lower.

See: Gelman, A and Rubin, DB (1992) Inference from iterative simulation
using multiple sequences, *Statistical Science*, 7, 457-511.

Full range of possible samples manipulations described in `get_pars`.

## Examples

``` r
gd_summary(samples_LNR, selection = "correlation", stat = "mean", flatten = TRUE)
#>             m_lMd.m   s.m  t0.m s.m_lMd t0.m_lMd  t0.s  mean
#> correlation   1.006 1.005 0.991   1.016    1.014 1.001 1.005
```
