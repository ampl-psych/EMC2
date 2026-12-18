# Stop-signal race model

Creates a stop-signal race model by combining a go runner with a stop
runner.

## Usage

``` r
stop_signal(
  go = "exgaussian",
  stop = c("exgaussian", "lognormal", "weibull", "normal")
)
```

## Arguments

- go:

  Character string. Go-runner family. Currently only `"exgaussian"` is
  supported.

- stop:

  Character string. Stop-runner family: `"exgaussian"`, `"lognormal"`,
  `"weibull"`, or `"normal"`. The default is `"exgaussian"`.

## Value

A model list with all the necessary functions to sample.

## Details

The default model is
`stop_signal(go = "exgaussian", stop = "exgaussian")`, which is
equivalent to
[`SSEXG()`](https://ampl-psych.github.io/EMC2/reference/SSEXG.md).

A stop-signal model is represented as a race between stochastic
finishing times. On go trials, only the go runner is triggered. On stop
trials, the go runner is triggered by the choice stimulus and the stop
runner is triggered after the stop-signal delay. If the stop runner
finishes before the go runner, the response is inhibited; otherwise a
response is observed. The go runner family controls the finish-time
distribution for response execution. The stop runner family controls the
finish-time distribution for response inhibition.

The go runner can be:

|  |  |  |
|----|----|----|
| **Family** | **Parameters** | **Interpretation** |
| `"exgaussian"` | `mu`, `sigma`, `tau`, `exg_lb` | Descriptive ex-Gaussian go finish-time distribution. `mu` is the mean of the Gaussian component, `sigma` is the standard deviation of the Gaussian component, `tau` is the mean of the exponential component, and `exg_lb` is the lower bound used for truncation. See [`SSEXG()`](https://ampl-psych.github.io/EMC2/reference/SSEXG.md) for the full parameter description. |

The stop runner can be:

In the mean formulas below, parameters refer to their mapped values,
after applying the model transformations. For example, `sdlogS` denotes
the standard deviation of log finishing times, rather than the logarithm
of that standard deviation.

|  |  |  |
|----|----|----|
| **Family** | **Parameters** | **Interpretation** |
| `"exgaussian"` | `muS`, `sigmaS`, `tauS`, `exgS_lb` | Descriptive ex-Gaussian stop finish-time distribution. `muS` is the mean of the Gaussian component, `sigmaS` is the standard deviation of the Gaussian component, `tauS` is the mean of the exponential component, and `exgS_lb` is the lower bound used for truncation. See [`SSEXG()`](https://ampl-psych.github.io/EMC2/reference/SSEXG.md) and [`SSRDEX()`](https://ampl-psych.github.io/EMC2/reference/SSRDEX.md) for the ex-Gaussian stop-parameter description. |
| `"lognormal"` | `meanlogS`, `sdlogS` | Lognormal stop finish-time distribution. `meanlogS` is the mean of the associated normal distribution on the log-seconds scale. `sdlogS` is the standard deviation of the associated normal distribution on the log-seconds scale. It is estimated on the log scale and mapped with `exp`. The mapped lognormal standard deviation is bounded above at `3` as a numerical guardrail. The stop mean is `exp(meanlogS + sdlogS^2 / 2)`. |
| `"weibull"` | `shapeS`, `scaleS` | Weibull stop finish-time distribution. `shapeS` and `scaleS` are estimated on the log scale and mapped with `exp`. `shapeS` controls the shape of the hazard and distribution skew; `scaleS` controls the time scale. The stop mean is `scaleS * gamma(1 + 1 / shapeS)`. |
| `"normal"` | `muS`, `sigmaS`, `normS_lb` | Lower-truncated normal stop finish-time distribution. `muS` and `sigmaS` are estimated on the log scale and mapped with `exp`. `muS` is the location of the underlying normal distribution, `sigmaS` is its standard deviation, and `normS_lb` is the lower truncation point. The default lower bound is `0`, so generated stop finishing times are non-negative. |

For an untruncated ex-Gaussian stop distribution, the mean is
`muS + tauS`, using parameters on their natural scale. By default, the
distribution is truncated below zero (`exgS_lb = 0`), so its mean
generally differs from this sum. Use
[`ssrt_summary()`](https://ampl-psych.github.io/EMC2/reference/ssrt_summary.md)
for posterior SSRT summaries that account for truncation.

All stop-signal models include `tf` and `gf`. `tf` is the attentional
lapse rate for the stop process ("trigger failure") and `gf` is the
attentional lapse rate for the go process ("go failure"). Both are
estimated on the probit scale and transformed to probabilities.

Default values are used for parameters that are not explicitly listed in
the `formula` argument of
[`design()`](https://ampl-psych.github.io/EMC2/reference/design.md).
They can be inspected with, for example, `stop_signal()$p_types`,
`stop_signal(stop = "lognormal")$p_types`, or
`stop_signal(stop = "weibull")$p_types`.
