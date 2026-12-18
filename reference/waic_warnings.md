# Retrieve loo WAIC Warnings

Returns any p_waic warnings issued by the loo package during the most
recent call to
[`compare`](https://ampl-psych.github.io/EMC2/reference/compare.md) or
[`compare_subject`](https://ampl-psych.github.io/EMC2/reference/compare_subject.md).
Warnings are cleared at the start of each such call.

## Usage

``` r
waic_warnings()
```

## Value

A character vector of warning messages, or `character(0)` if none
occurred.
