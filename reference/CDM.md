# The Circular Diffusion Model (CDM)

Model file to estimate the Circular Diffusion Model (CDM) in EMC2.

## Usage

``` r
CDM()
```

## Value

A model list with all the necessary functions for EMC2 to sample.

## Details

Parameters and defaults are on the transformed scale. All parameters not
specified in the `formula` of
[`design()`](https://ampl-psych.github.io/EMC2/reference/design.md) are
assumed constant with the defaults in `p_types`.

|  |  |  |  |  |
|----|----|----|----|----|
| Parameter | Transform | Natural scale | Default | Interpretation |
| v | log | \[0, Inf) | log(1) | Drift magnitude |
| theta | pnorm | \[0, 1) | qnorm(.5) | Drift direction, mapped to -pi, pi |
| a | log | \[0, Inf) | log(1) | Boundary radius |
| t0 | log | \[0, Inf) | log(0) | Non-decision time |
| s | log | \[0, Inf) | log(1) | Diffusion scale |
| sv | log | \[0, Inf) | log(0) | Drift SD across trials |
