# Get parameter names from a trend object

Get parameter names from a trend object

## Usage

``` r
get_trend_pnames(trend)
```

## Arguments

- trend:

  An `emc2_trend` object created by
  [`make_trend()`](https://ampl-psych.github.io/EMC2/reference/make_trend.md).

## Value

A character vector of unique parameter names used in the trend, covering
both kernel parameters (e.g. `v.q0`, `v.alpha`) and base parameters
(e.g. `v.w`). Shared parameter renaming is already baked into the names
at
[`make_trend()`](https://ampl-psych.github.io/EMC2/reference/make_trend.md)
time, so no post-hoc substitution is needed.

## Examples

``` r
k <- make_kernel("trial", "exp_incr")
b <- make_base("v", "lin", k)
trend <- make_trend(b)
get_trend_pnames(trend)
#> [1] "v.d_ei" "v.w"   
```
