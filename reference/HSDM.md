# The Hyper-Spherical Diffusion Model (HSDM)

Model file to estimate the Hyper-Spherical Diffusion Model (HSDM) in
EMC2.

## Usage

``` r
HSDM()
```

## Value

A model list with all the necessary functions for EMC2 to sample.

## Details

Parameters and defaults are on the transformed scale. All parameters not
specified in the `formula` of
[`design()`](https://ampl-psych.github.io/EMC2/reference/design.md) are
assumed constant with the defaults in `p_types`.

|           |           |               |           |                                |
|-----------|-----------|---------------|-----------|--------------------------------|
| Parameter | Transform | Natural scale | Default   | Interpretation                 |
| v         | log       | \[0, Inf)     | log(1)    | Drift magnitude                |
| theta1    | pnorm     | \[0, 1)       | qnorm(.5) | Drift angle, mapped to 0..pi   |
| theta2    | pnorm     | \[0, 1)       | qnorm(.5) | Drift angle, mapped to 0..pi   |
| theta3    | pnorm     | \[0, 1)       | qnorm(.5) | Drift angle, mapped to -pi..pi |
| a         | log       | \[0, Inf)     | log(1)    | Boundary radius                |
| t0        | log       | \[0, Inf)     | log(0)    | Non-decision time              |
| s         | log       | \[0, Inf)     | log(1)    | Diffusion scale                |
| sv        | log       | \[0, Inf)     | log(0)    | Drift SD across trials         |

The response variables are `rt`, `R`, `R2`, and `R3`. This
implementation assumes fixed boundaries (no decay/collapsing boundary
parameter).
