# The hybrid Wald / ex-Gaussian race model of the stop signal task

Model file to estimate the hybrid Wald / ex-Gaussian race model of stop
signal task data in EMC2.

## Usage

``` r
SSRDEX()
```

## Value

A model list with all the necessary functions to sample

## Details

Model files are almost exclusively used in
[`design()`](https://ampl-psych.github.io/EMC2/reference/design.md).

Default values are used for all parameters that are not explicitly
listed in the `formula` argument of
[`design()`](https://ampl-psych.github.io/EMC2/reference/design.md).They
can also be accessed with `SSRDEX()$p_types`.

|  |  |  |  |  |  |
|----|----|----|----|----|----|
| **Parameter** | **Transform** | **Natural scale** | **Default** | **Mapping** | **Interpretation** |
| *v* | log | \[0, Inf\] | log(1) |  | Evidence-accumulation rate (drift rate) of the go process |
| *A* | log | \[0, Inf\] | log(0) |  | Between-trial variation (range) in start point of the go process |
| *B* | log | \[0, Inf\] | log(1) | *b* = *B* + *A* | Distance from *A* to *b* (response threshold) of the go process |
| *t0* | log | \[0, Inf\] | log(0) |  | Non-decision time of the go process |
| *s* | log | \[0, Inf\] | log(1) |  | Within-trial standard deviation of drift rate of the go process |
| *muS* | log | \[0, Inf\] | log(.3) |  | Mean of Gaussian component of ex-Gaussian stop finish time distribution |
| *sigmaS* | log | \[0, Inf\] | log(.025) |  | Standard deviation of Gaussian component of ex-Gaussian stop finish time distribution |
| *tauS* | log | \[0, Inf\] | log(.05) |  | Mean (inverse rate) of exponential component of ex-Gaussian stop finish time distribution |
| *tf* | probit | \[0, 1\] | qnorm(0) |  | Attentional lapse rate for stop process ("trigger failure") |
| *gf* | probit | \[0, 1\] | qnorm(0) |  | Attentional lapse rate for go process ("go failure") |
| *exgS_lb* | \- | \[-Inf, Inf\] | 0 |  | Lower bound of ex-Gaussian stop finish time distribution |

All parameters are estimated on the log scale, with the exception of
`tf` and `gf` which are estimated on the probit scale, and `exgS_lb`
which is estimated on the natural scale.

The parameterization *b* = *B* + *A* ensures that the response threshold
*b* is always higher than the between trial variation in start point.

Conventionally, `s` is fixed to 1 to satisfy scaling constraints.

Because the ex-Gaussian stop signal model is a race model, it has one
accumulator per response option. EMC2 automatically constructs a factor
representing the accumulators `lR` (i.e., the latent response) with
level names taken from the `R` column in the data.

For race models, the
[`design()`](https://ampl-psych.github.io/EMC2/reference/design.md)
argument `matchfun` can be provided, a function that takes the `lR`
factor (defined in the augmented data (d) in the following function) and
returns a logical defining the correct response. In the example below,
the match is simply such that the `S` factor equals the latent response
factor: `matchfun=function(d)d$S==d$lR`. Then `matchfun` is used to
automatically create a latent match (`lM`) factor with levels `FALSE`
(i.e., the stimulus does not match the accumulator) and `TRUE` (i.e.,
the stimulus does match the accumulator). This is added internally and
can also be used in model formula.

This hybrid race model of the stop signal task was introduced in Tanis
et al. (2024).

Note that, in contrast to the parameters of the go process, the
ex-Gaussian stop process parameters `muS`, `sigmaS`, and `tauS` do not
have clear psychological interpretations (Matzke & Wagenmakers, 2009).
Matzke et al. (2020) showed that evidence accumulation models of the
stop process have poor psychometric properties. Thus, this hybrid race
model - with an evidence accumulation account of *going* and a
descriptive account of *stopping* - represents a compromise between
process realism and practically useful measurement properties (Tanis et
al., 2024).

The mean of the stop distribution is taken as the stop signal reaction
time (SSRT).

For an untruncated ex-Gaussian stop distribution, the mean is
`muS + tauS`, using parameters on their natural scale. By default, the
distribution is truncated below zero (`exgS_lb = 0`), so its mean
generally differs from this sum. Use
[`ssrt_summary()`](https://ampl-psych.github.io/EMC2/reference/ssrt_summary.md)
for posterior SSRT summaries that account for truncation.

The ex-Gaussian distribution has support on the real line
\\\left(-\infty, \infty\right)\\. To prevent evaluation of impossible
(i.e., negative) or implausibly fast stop finish times, lower truncation
is applied to the stop finish time distribution using the parameter
`exgS_lb`.

## References

Matzke, D., & Wagenmakers, E. J. (2009). Psychological interpretation of
the ex-Gaussian and shifted Wald parameters: A diffusion model analysis.
*Psychonomic Bulletin & Review*, *16*, 798-817.
[doi:10.3758/PBR.16.5.798](https://doi.org/10.3758/PBR.16.5.798)

Matzke, D., Logan, G. D., & Heathcote, A. (2020). A cautionary note on
evidence-accumulation models of response inhibition in the stop-signal
paradigm. *Computational Brain & Behavior*, *3*(3), 269-288.
[doi:10.1007/s42113-020-00075-x](https://doi.org/10.1007/s42113-020-00075-x)

Tanis, C. C., Heathcote, A., Zrubka, M., & Matzke, D. (2024). A hybrid
approach to dynamic cognitive psychometrics: Dynamic cognitive
psychometrics. *Behavior Research Methods*, *56*(6), 5647-5666.
[doi:10.3758/s13428-023-02295-y](https://doi.org/10.3758/s13428-023-02295-y)
