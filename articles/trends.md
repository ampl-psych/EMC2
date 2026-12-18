# Trends

## Introduction

Trends in EMC2 allow you to model how parameters change as a function of
covariates or other parameters. They provide a flexible way to capture
systematic changes in model parameters across conditions or over time.
This vignette shows:

- How to specify trends with kernels and bases
- How to attach trends to models via
  [`design()`](https://ampl-psych.github.io/EMC2/reference/design.md)
  and run via
  [`make_emc()`](https://ampl-psych.github.io/EMC2/reference/make_emc.md)
  and [`fit()`](https://ampl-psych.github.io/EMC2/reference/fit.md)
- How to control when a trend is applied (premap, pretransform,
  posttransform)
- How to share trend parameters
- How to use other parameters as trend inputs (`par_input`)
- How to register and use a custom C++ trend kernel

## Trend Composition

A trend is composed of a kernel and a base. The kernel maps inputs to a
per‑trial value `k`; the base then maps `k` into the parameter scale.
Use
[`trend_help()`](https://ampl-psych.github.io/EMC2/reference/trend_help.md)
to list kernels and bases. The timing of when a trend is applied is
controlled by `phase` (see [Phases](#phases) below).

``` r

trend_help()
```

    ## Available kernels:
    ##   custom: Custom C++ kernel registered with register_kernel().
    ##   lin_decr: Decreasing linear kernel: k = -c
    ##   lin_incr: Increasing linear kernel: k = c
    ##   exp_decr: Decreasing exponential kernel: k = exp(-d_ed * c)
    ##   exp_incr: Increasing exponential kernel: k = 1 - exp(-d_ei * c)
    ##   slin_incr: Increasing saturating linear kernel: k = min(1, k_sat * c)
    ##   slin_decr: Decreasing saturating linear kernel: k = -min(1, k_sat * c)
    ##   pow_decr: Decreasing power kernel: k = (1 + c)^(-d_pd)
    ##   pow_incr: Increasing power kernel: k = 1 - (1 + c)^(-d_pi)
    ##   poly2: Quadratic polynomial: k = d1 * c + d2 * c^2
    ##   poly3: Cubic polynomial: k = d1 * c + d2 * c^2 + d3 * c^3
    ##   poly4: Quartic polynomial: k = d1 * c + d2 * c^2 + d3 * c^3 + d4 * c^4
    ##   delta: Standard delta rule kernel: k = q[i].
    ##          Updates q[i] = q[i-1] + alpha * (c[i-1] - q[i-1]).
    ##          Parameters: q0 (initial value), alpha (learning rate).
    ##   delta2lr: Dual learning rate delta rule: k = q[i].
    ##           Like the standard delta rule, but with separate
    ##           learning rates for positive and negative prediction errors.
    ##           Parameters: q0 (initial value), alphaPos (learning rate for positive PEs),
    ##           alphaNeg (learning rate for negative PEs).
    ## 
    ## Available base types:
    ##   lin: Linear base: parameter + w * k
    ##   centered: Centered mapping: parameter + w*(k - 0.5)
    ##   add: Additive base: parameter + k
    ##   identity: Identity base: k
    ## 
    ## Phase options:
    ##   premap: Trend is applied before parameter mapping. This means the trend parameters
    ##           are mapped first, then used to transform cognitive model parameters before 
    ##           their mapping.
    ##   pretransform: Trend is applied after parameter mapping but before transformations.
    ##                 Cognitive model parameters are mapped first, then trend is applied, 
    ##                 followed by transformations.
    ##   posttransform: Trend is applied after both mapping and transformations.
    ##                  Cognitive model parameters are mapped and transformed first, 
    ##                  then trend is applied.

## Quick Start: From trend to model

Below is a minimal pipeline using the data in `samples_LNR` (three
subjects from Forstmann 2008) to demonstrate where a trend fits in. We
create a trend, attach it in the design, and show how it plugs into
[`make_emc()`](https://ampl-psych.github.io/EMC2/reference/make_emc.md)
and [`fit()`](https://ampl-psych.github.io/EMC2/reference/fit.md) (calls
not evaluated here).

``` r

# Example trend: log-mean increases linearly with trial. First make the kernel
kernel_quick <- make_kernel(cov_names="trial_nr", type="lin_incr")
base_quick <- make_base(target_parameter="m", type="lin", kernel=kernel_quick, phase="pretransform")
trend_quick <- make_trend(base_quick)

data <- get_data(samples_LNR)
# This does not take subject id into account
data$trial_nr <- 1:nrow(data)
data$covariate1 <- rnorm(nrow(data))
data$covariate2 <- rnorm(nrow(data))


# Build a design with the trend
design_trend <- design(
  data     = data,
  trend    = trend_quick,
  matchfun = function(d) d$S == d$lR,
  formula  = list(m ~ lM, s ~ 1, t0 ~ 1),
  contrasts = list(lM = matrix(c(-1/2, 1/2), ncol = 1, dimnames = list(NULL, "d"))),
  model    = LNR
)
```

    ## Intercept formula added for trend_pars: m.w

    ## 
    ##  Sampled Parameters: 
    ## [1] "m"     "m_lMd" "s"     "t0"    "m.w"  
    ## 
    ##  Design Matrices: 
    ## $m
    ##     lM m m_lMd
    ##   TRUE 1   0.5
    ##  FALSE 1  -0.5
    ## 
    ## $s
    ##  s
    ##  1
    ## 
    ## $t0
    ##  t0
    ##   1
    ## 
    ## $m.w
    ##  m.w
    ##    1

``` r

# How you would run (not executed here)
# emc <- make_emc(data, design_trend, type = "single")
# fit <- fit(emc)
```

## Defining a Trend

A kernel is defined using the
[`make_kernel()`](https://ampl-psych.github.io/EMC2/reference/make_kernel.md)
function which takes the main arguments `cov_names` (which covariates
the kernel should be applied to) and `type` (which type of kernel). A
base is defined with the
[`make_base()`](https://ampl-psych.github.io/EMC2/reference/make_base.md)
function, which takes as main arguments the `target_parameter` (which
cognitive model parameter it needs to be applied to), `type` (the base
function type), and the kernel created by
[`make_kernel()`](https://ampl-psych.github.io/EMC2/reference/make_kernel.md).
Finally,
[`make_trend()`](https://ampl-psych.github.io/EMC2/reference/make_trend.md)
creates a trend object, and takes all bases created.

Let’s take the following example:

``` r

lin_incr_kernel <- make_kernel(cov_names = "trial_nr", type = "lin_incr")
lin_base <- make_base(target_parameter = "v", type = "lin", kernel = lin_incr_kernel)
trend_lin_incr <- make_trend(lin_base)
```

This trend applies a linear increasing kernel to `v` using `trial_nr` as
input. This captures a hypothesis that the drift rate (`v`) increases
over trials. To see how the trend is formulated use
[`trend_help()`](https://ampl-psych.github.io/EMC2/reference/trend_help.md).

``` r

trend_help(kernel = "lin_incr")
```

    ## Description: 
    ## Increasing linear kernel: k = c 
    ##  
    ## Output streams: 1 
    ## Suggested bases: 
    ## lin, centered 
    ## 

The function tells us how the kernel maps the covariate to the kernel
`k`. In this case the kernel `k` is just the covariate `c`. The kernel
is then used in the base function. The
[`trend_help()`](https://ampl-psych.github.io/EMC2/reference/trend_help.md)
function also shows us the available base functions for this kernel. In
this case we will use the `lin` base function. To see how this base
function is formulated we can use the
[`trend_help()`](https://ampl-psych.github.io/EMC2/reference/trend_help.md)
function again.

``` r

trend_help(base = "lin")
```

    ## Description: 
    ## Linear base: parameter + w * k 
    ##  
    ## Default transformations: 
    ## list(w = "identity")
    ## 

Together these specify how the trend affects the model parameter. With
base `lin`, the mapping is `v <- v + w * k`, where `v.w` is the base
parameter and `k` comes from the kernel (here `k = c`, the covariate).
Although this separation may seem verbose for simple cases, it makes
more complex specifications clear and composable.

EMC2 automatically creates parameter names for the trend, which can be
accessed using the
[`get_trend_pnames()`](https://ampl-psych.github.io/EMC2/reference/get_trend_pnames.md)
function.

``` r

get_trend_pnames(trend_lin_incr)
```

    ## [1] "v.w"

These parameter names are now included in the parameter types of the
model.

## Available Kernel Types

EMC2 provides several kernel functions for modeling how cognitive model
parameters change as a function of covariates.

### Linear Trends

``` r

# Linear decreasing kernel
kernel_decr <- make_kernel(cov_names = "trial_nr", type = "lin_decr")

# Linear increasing kernel
kernel_incr <- make_kernel(cov_names = "trial_nr", type = "lin_incr")
```

Linear trends model straight‑line relationships between parameters and
covariates. They are often a good starting point. You could encode
linear effects via
[`design()`](https://ampl-psych.github.io/EMC2/reference/design.md)
covariates, but bundling them into a trend enables shared control via
bases and phases and keeps specifications local to parameters.

### Exponential Trends

``` r

# Exponential decreasing trend
kernel_exp_decr <- make_kernel(cov_names = "trial_nr", type = "exp_decr")

# Exponential increasing trend
kernel_exp_incr <- make_kernel(cov_names = "trial_nr", type = "exp_incr")
```

Exponential trends are useful for rapid initial changes that level off.
`exp_decr` captures decay; `exp_incr` captures learning.

### Power Trends

``` r

# Power decreasing trend
kernel_pow_decr <- make_kernel(cov_names = "trial_nr", type = "pow_decr")

# Power increasing trend
kernel_pow_incr <- make_kernel(cov_names = "trial_nr", type = "pow_incr")
```

Power trends provide another way to model non‑linear relationships,
often used for practice effects.

### Saturating Linear Trends

``` r

# Linear rise that saturates: k = min(1, k_sat * c)
kernel_slin_incr <- make_kernel(cov_names = "trial_nr", type = "slin_incr")
# and its mirror image: k = -min(1, k_sat * c)
kernel_slin_decr <- make_kernel(cov_names = "trial_nr", type = "slin_decr")
```

`slin_incr` rises linearly at rate `k_sat` (log-scaled) and is flat at 1
once the covariate exceeds `1/k_sat`; `slin_decr` is its negative. A
non-finite covariate (`NA`, `Inf`) gives 0, so rows on which the
covariate is undefined keep the untrended parameter value. This is the
ramp of the dEXG3 stop-signal model, in which the stop runner’s mean
rises with the stop-signal delay (`SSD = Inf` on go trials):
`make_base("muS", "lin", make_kernel("SSD", "slin_incr"), phase = "posttransform")`
with `design(transform = list(func = c(muS.w = "exp")))` for a positive
rise; the `slin_decr` version with the same transform gives a shift that
is always negative (e.g. a trigger-failure probability that falls with
SSD on the probit scale, `phase = "pretransform"`).

### Polynomial Trends

``` r

# Quadratic trend
kernel_poly2 <- make_kernel(cov_names = "trial_nr", type = "poly2")

# Cubic trend
kernel_poly3 <- make_kernel(cov_names = "trial_nr", type = "poly3")

# Quartic trend
kernel_poly4 <- make_kernel(cov_names = "trial_nr", type = "poly4")
```

Polynomial trends allow for complex relationships, including multiple
turning points. Use higher orders cautiously to avoid overfitting.

### Learning Rule Trends

``` r

# Standard delta learning rule
kernel_delta <- make_kernel(cov_names = "trial_nr", type = "delta")

# Dual learning rate delta rule
kernel_delta2lr <- make_kernel(cov_names = "trial_nr", type = "delta2lr")
```

Delta rules are useful for modelling learning processes. The standard
delta rule updates each trial based on prediction error. The `delta2lr`
kernel uses separate learning rates for positive and negative prediction
errors.

Each kernel has supported bases. Changing bases can reflect different
interpretations of how `k` enters the parameter.

## Multiple Trends

Some models have multiple parameters that are affected by the same
covariate. In this case, we can specify multiple trends for the same
covariate.

``` r

# Applying different trends to multiple parameters
kernel1 <- make_kernel("trial_nr", "exp_incr")
kernel2 <- make_kernel("trial_nr", "poly2")
base1 <- make_base("v", type="lin", kernel=kernel1)
base2 <- make_base("t0", type="lin", kernel=kernel2)
trend_multi <- make_trend(base1, base2)
```

Alternatively, different parameters may be affected by different
covariates:

``` r

# Specifying different covariates for each trend
kernel1 <- make_kernel("trial_nr", "exp_incr")
kernel2 <- make_kernel("covariate1", "poly2")
base1 <- make_base("v", type="lin", kernel=kernel1)
base2 <- make_base("t0", type="lin", kernel=kernel2)
trend_multi <- make_trend(base1, base2)
```

Lastly, a single parameter may be affected by multiple covariates:

``` r

# Specifying multiple covariates for a trend
kernel1 <- make_kernel(c("trial_nr", "covariate1"), "exp_incr")
kernel2 <- make_kernel("covariate1", "poly2")
base1 <- make_base("v", type="lin", kernel=kernel1)
base2 <- make_base("t0", type="lin", kernel=kernel2)
trend_multi <- make_trend(base1, base2)
```

### Sharing Parameters

Sometimes multiple trend entries should use the same parameter(s). For
example, share a base parameter across different target parameters:

``` r

# Sharing parameters between trends
kernel1 <- make_kernel("trial_nr", "exp_incr")
base1 <- make_base("v", type="lin", kernel=kernel1)
base2 <- make_base("a", type="lin", kernel=kernel1)
trend_shared <- make_trend(base1, base2, shared = list(weight = c("v.w", "a.w")))
```

    ## Warning in make_trend(base1, base2, shared = list(weight = c("v.w", "a.w"))): A
    ## kernel is referenced by bases targeting 'v' and 'a'. Its parameter names will
    ## be prefixed with 'v'. Consider using `shared` to give them a meaningful shared
    ## name.

Both bases use the same `weight`. Reusing `kernel1` also gives them a
single rate parameter, `v.d_ei`, named after the first target.

``` r

get_trend_pnames(trend_shared)
```

    ## [1] "v.d_ei" "weight"

## Phases

Control when a base is applied via the `phase` argument:

- `premap`: before parameter mapping (i.e., modifies raw parameter
  vectors)
- `pretransform`: after mapping but before transforms
- `posttransform`: after transforms

``` r

example_kernel <- make_kernel("trial_nr", "exp_incr")

# Pre-mapping base
base_premap <- make_base(target_parameter = "v",
                         type = "lin",
                         kernel = example_kernel,
                         phase="premap")
trend_premap <- make_trend(base_premap)

# Pre-transform base
base_pretrans <- make_base(target_parameter = "v",
                         type = "lin",
                         kernel = example_kernel,
                         phase = "pretransform")

trend_pretrans <- make_trend(base_pretrans)

# Post-transform base
base_posttrans <- make_base(target_parameter = "v",
                         type = "lin",
                         kernel = example_kernel,
                         phase = "posttransform")

trend_posttrans <- make_trend(base_posttrans)
```

Phases change how trends interact with mapping and transformations. For
example, a `premap` trend can feed transformed outputs into parameter
mapping, while `posttransform` trends act on the final, transformed
parameter scale.

## Parameter Inputs (`par_input`)

Trends can also depend on other parameters via `par_input`. For example,
use `t0` as an input to a trend on `v`:

``` r

kernel_par_input <- make_kernel(cov_names=NULL, type="lin_incr", par_input="t0")
trend_par_input <- make_trend(make_base("v", "lin", kernel=kernel_par_input, phase="pretransform"))
```

The input matrix provided to the kernel will contain the covariate
columns (none here) followed by the `par_input` columns (here `t0`).

### Apply a kernel only at a factor level (`at`)

Use `at` to apply a kernel only for rows at a specific factor level
(e.g., first level of `lR`) and expand its contribution to the other
levels within the same subject.

``` r

kernel_at <- make_kernel("covariate1", type="exp_incr", at="lR")
trend_at <- make_trend(make_base(target_parameter = "m",
                                 type = "lin",
                                 kernel = kernel_at))
```

This is useful when a covariate (or its effect) should only be applied
to a specific level of a factor (most commonly lR), so that if the
design is replicated across levels of the factor, the trend is only
applied to the first level of the factor.

### Multiple contributions to the same parameter

You can place multiple bases, each with their own kernel, on the same
target parameter. You can mix up phases and additional kernel arguments
like `at`:

``` r

kernel1 <- make_kernel("covariate1", "exp_incr", at="lR")
kernel2 <- make_kernel("covariate2", "delta")
base1 <- make_base(target_parameter = "m", type = "lin", kernel = kernel1, phase="pretransform")
base2 <- make_base(target_parameter = "m", type = "lin", kernel = kernel2)
trend_multi_same_par <- make_trend(base1, base2)
```

In the internal input matrix, covariate columns come first, followed by
any `par_input` columns.

### Sharing kernel parameters (not only base weights)

Sharing can also target kernel parameters, not just the base weight. For
example, share `d1` across two parameters:

``` r

kernel1 <- make_kernel("covariate1", "poly3")
kernel2 <- make_kernel("covariate2", "poly4")
base1 <- make_base("m", "lin", kernel=kernel1)
base2 <- make_base("s", "lin", kernel=kernel2)

trend_shared_kernel <- make_trend(base1, base2, 
                                  shared = list(shrd = c("m.d1", "s.d1"))
)
```

After sharing,
[`get_trend_pnames()`](https://ampl-psych.github.io/EMC2/reference/get_trend_pnames.md)
will include the shared name once (here `shrd`) and remove duplicates.

### Missing input values (NA handling)

For sequential kernels (learning rules), when a covariate value is `NA`
on trial t, the last-known updated covariate value is carried over (in
delta rules, this may be the `q0` value if no update has taken place
yet). Non-sequential kernels (`lin`, `exp`, `pow`, `poly`) do not allow
`NA`-values - we cannot know whether they should contribute 0 or some
other value (e.g., the mean of the covariate?).

In custom kernels, the user needs to handle `NA` values (e.g., it is
good practice to check for `ISNAN()` on each trial) themselves. EMC2
cannot know whether the last-known value should be carried forward, or
whether the covariate should be set to 0 or some other value.

### Trial‑wise evaluation and conditional covariates

- Delta‑rule kernels (`delta`, `delta2lr`) are sequential by
  construction; they update across trials within a subject.
- Using behavioral covariates (e.g., `rt`, response `R`, or outputs of
  functions in the design) can force a trial‑wise evaluation path so
  that data generation is not conditional on the observed data, but
  rather on the simulated outcomes.

``` r

# Example delta trend, capturing trial-wise dynamics
kernel_delta <- make_kernel("trial_nr", "delta")
trend_delta <- make_trend(make_base("m", "lin", kernel=kernel_delta, phase="pretransform"))

design_delta <- design(
  factors    = list(subjects = 1, S = 1:2),
  Rlevels    = 1:2,
  covariates = "trial_nr",
  matchfun   = function(d) d$S == d$lR,
  trend      = trend_delta,
  formula    = list(m ~ lM, s ~ 1, t0 ~ 1),
  contrasts  = list(lM = matrix(c(-1/2, 1/2), ncol = 1, dimnames = list(NULL, "d"))),
  model      = LNR
)
```

    ## Intercept formula added for trend_pars: m.q0, m.alpha, m.w

    ## 
    ##  Sampled Parameters: 
    ## [1] "m"       "m_lMd"   "s"       "t0"      "m.q0"    "m.alpha" "m.w"    
    ## 
    ##  Design Matrices: 
    ## $m
    ##     lM m m_lMd
    ##   TRUE 1   0.5
    ##  FALSE 1  -0.5
    ## 
    ## $s
    ##  s
    ##  1
    ## 
    ## $t0
    ##  t0
    ##   1
    ## 
    ## $m.q0
    ##  m.q0
    ##     1
    ## 
    ## $m.alpha
    ##  m.alpha
    ##        1
    ## 
    ## $m.w
    ##  m.w
    ##    1

``` r

# Retrieve trial-wise parameters alongside generated data
# (not executed here)
# res <- make_data(p_vector, design_delta, n_trials = 10,
#                  conditional_on_data = FALSE,
#                  return_trialwise_parameters = TRUE)
# str(attr(res, "trialwise_parameters"))
```

### Vary trend parameters via the design formula

Trend parameters (base and kernel parameters) can vary by experimental
factors using the `formula` argument of
[`design()`](https://ampl-psych.github.io/EMC2/reference/design.md). Use
`get_trend_pnames(trend)` to get the full names to place on the
left-hand side of a formula. Names follow:

- Base parameter: `<targetParam>.w` (for bases like `lin`, `centered`)
- Kernel parameters: `<targetParam>.<default_par_name>` (e.g., `d1`,
  `d2`, … for `poly*`; `q0`, `alpha` for `delta`)

Premap example: vary a kernel parameter (`d1`) by `lR`

``` r

kernel1 <- make_kernel("covariate1", "exp_incr")
kernel2 <- make_kernel("covariate2", "poly2")
trend_premap <- make_trend(make_base("m", "lin", kernel1),
                           make_base("s", "add", kernel2))

design_premap <- design(
  data     = data,                   
  trend    = trend_premap,
  formula  = list(m ~ 1, s ~ 1, t0 ~ 1, s.d1 ~ lR),
  model    = LNR
)
```

    ## Intercept formula added for trend_pars: m.d_ei, s.d2, m.w

    ## 
    ##  Sampled Parameters: 
    ## [1] "m"            "s"            "t0"           "s.d1"         "s.d1_lRright"
    ## [6] "m.d_ei"       "s.d2"         "m.w"         
    ## 
    ##  Design Matrices: 
    ## $m
    ##  m
    ##  1
    ## 
    ## $s
    ##  s
    ##  1
    ## 
    ## $t0
    ##  t0
    ##   1
    ## 
    ## $s.d1
    ##     lR s.d1 s.d1_lRright
    ##   left    1            0
    ##  right    1            1
    ## 
    ## $m.d_ei
    ##  m.d_ei
    ##       1
    ## 
    ## $s.d2
    ##  s.d2
    ##     1
    ## 
    ## $m.w
    ##  m.w
    ##    1

``` r

# mapped_pars(design_premap)  # inspect mapped parameter structure
```

Pretransform example: vary the base weight (`w`) for `s` by `lR`

``` r

kernel1 <- make_kernel("covariate1", "delta")
kernel2 <- make_kernel("covariate2", "exp_decr")
trend_pretrans <- make_trend(make_base("m", "lin", kernel1, phase="pretransform"),
                             make_base("s", "lin", kernel2, phase="pretransform"))

design_pretrans <- design(
  data     = data,
  trend    = trend_pretrans,
  formula  = list(m ~ 1, s ~ 1, t0 ~ 1, s.w ~ lR),
  model    = LNR
)
```

    ## Intercept formula added for trend_pars: m.q0, m.alpha, s.d_ed, m.w

    ## 
    ##  Sampled Parameters: 
    ## [1] "m"           "s"           "t0"          "s.w"         "s.w_lRright"
    ## [6] "m.q0"        "m.alpha"     "s.d_ed"      "m.w"        
    ## 
    ##  Design Matrices: 
    ## $m
    ##  m
    ##  1
    ## 
    ## $s
    ##  s
    ##  1
    ## 
    ## $t0
    ##  t0
    ##   1
    ## 
    ## $s.w
    ##     lR s.w s.w_lRright
    ##   left   1           0
    ##  right   1           1
    ## 
    ## $m.q0
    ##  m.q0
    ##     1
    ## 
    ## $m.alpha
    ##  m.alpha
    ##        1
    ## 
    ## $s.d_ed
    ##  s.d_ed
    ##       1
    ## 
    ## $m.w
    ##  m.w
    ##    1

``` r

# mapped_pars(design_pretrans)
```

Posttransform example: again vary `s.w` by `lR`

``` r

kernel1 <- make_kernel("covariate1", "pow_decr")
kernel2 <- make_kernel("covariate2", "pow_incr")
trend_posttrans <- make_trend(make_base("m", "lin", kernel1, phase="posttransform"),
                              make_base("s", "lin", kernel2, phase="posttransform"))

design_posttrans <- design(
  data     = data,
  trend    = trend_posttrans,
  formula  = list(m ~ 1, s ~ 1, t0 ~ 1, s.w ~ lR),
  model    = LNR
)
```

    ## Intercept formula added for trend_pars: m.d_pd, s.d_pi, m.w

    ## 
    ##  Sampled Parameters: 
    ## [1] "m"           "s"           "t0"          "s.w"         "s.w_lRright"
    ## [6] "m.d_pd"      "s.d_pi"      "m.w"        
    ## 
    ##  Design Matrices: 
    ## $m
    ##  m
    ##  1
    ## 
    ## $s
    ##  s
    ##  1
    ## 
    ## $t0
    ##  t0
    ##   1
    ## 
    ## $s.w
    ##     lR s.w s.w_lRright
    ##   left   1           0
    ##  right   1           1
    ## 
    ## $m.d_pd
    ##  m.d_pd
    ##       1
    ## 
    ## $s.d_pi
    ##  s.d_pi
    ##       1
    ## 
    ## $m.w
    ##  m.w
    ##    1

``` r

# mapped_pars(design_posttrans)
```

Notes: - If a trend parameter is not listed in `formula`, an
intercept-only formula is added automatically so it can still be
estimated. - For non-`premap` phases, the target parameter names must
exist in the cognitive model (e.g., `m`, `s`, `t0` for LNR).

## Custom C++ Trends

You can register your own C++ kernel function. The function takes
per‑trial kernel parameters `trend_pars` (base params excluded) and an
input matrix, and returns a vector of outputs. To keep this vignette
fast and portable, we show the code and how to register it but do not
actually compile or run it here.

``` r

library(EMC2)

# Write a custom kernel to a separate file
tf <- tempfile(fileext = ".cpp")
writeLines(c(
  "// [[Rcpp::depends(EMC2)]]",
  "#include <Rcpp.h>",
  "#include \"EMC2/userfun.hpp\"",
  "",
  "// Example: two params (a, b) and two inputs (covariate1, t0)",
  "Rcpp::NumericVector custom_kernel(Rcpp::NumericMatrix trend_pars, Rcpp::NumericMatrix input) {",
  "  int n = input.nrow();",
  "  Rcpp::NumericVector out(n, 0.0);",
  "  for (int i = 0; i < n; ++i) {",
  "    double a = (trend_pars.ncol() > 0) ? trend_pars(i, 0) : 0.0;",
  "    double b = (trend_pars.ncol() > 1) ? trend_pars(i, 1) : 0.0;",
  "    double in1 = input(i, 0);  // covariate1",
  "    double in2 = input(i, 1);  // t0",
  "    if ((i % 2) == 0) out[i] = (Rcpp::NumericVector::is_na(in1) ? 0.0 : in1) + a;",
  "    else             out[i] = (Rcpp::NumericVector::is_na(in2) ? 0.0 : in2) * b;",
  "  }",
  "  return out;",
  "}",
  "",
  "// Export pointer maker for registration",
  "// [[Rcpp::export]]",
  "SEXP EMC2_make_custom_kernel_ptr();",
  "EMC2_MAKE_PTR(custom_kernel)"
), tf)

# Register with parameter names, transforms
ck <- register_kernel(
  kernel_parameters = c("a", "b"),
  file = tf,
  transforms = c(a = "identity", b = "pnorm")
)

# Use in a kernel (note par_input to add t0 as an input column)
kernel_custom <- make_kernel(cov_names="covariate1", 
                             type="custom",
                             par_input="t0",
                             custom_kernel=ck)
trend_custom <- make_trend(make_base(
  target_parameter = "m",
  type="add",
  kernel=kernel_custom,
  phase="pretransform"
))

design_custom_trend <- design(
  data = data,
  trend = trend_custom,
  formula = list(m ~ 1, s ~ 1, t0 ~ 1, m.a ~ lR),
  model = LNR
)
```

Note that, when loading an emc object from disk, the pointers to the
custom kernels need to be re-added before the emc object can be used for
sampling or posterior data generation, which can be done as follows:

``` r

load('./emc_samples_with_custom_trend.RData')
emc <- fix_custom_kernel_pointers(emc, trend_custom)
```

Here
[`register_kernel()`](https://ampl-psych.github.io/EMC2/reference/register_kernel.md)
assigns the `pnorm` transform to `b`. The `add` base adds the kernel
output to `m` before the model transforms `m`.

## Tips for Choosing Trends

1.  Start simple: Begin with linear trends before moving to more complex
    options
2.  Match theory: Choose trends that align with theoretical expectations
3.  Consider interpretability: Simpler trends are often easier to
    interpret
4.  Watch for overfitting: More complex trends (like high-order
    polynomials) may overfit
5.  Use shared parameters when you expect related processes
6.  Choose `phase` based on how the trend should interact with mapping
    and transformations

## Interpreting Bases and Transforms

- `lin`: additive on the parameter scale (`θ <- θ + w * k`)
- `centered`: centers `k` at 0.5 before scaling (`θ <- θ + w*(k - 0.5)`)
- `add`: parameter is `θ <- θ + k` (no base parameter)
- `identity`: parameter is `θ <- k` (no base parameter)

Trend parameters can have default transforms (from
[`trend_help()`](https://ampl-psych.github.io/EMC2/reference/trend_help.md)),
and custom kernels can declare their own transforms via
[`register_kernel()`](https://ampl-psych.github.io/EMC2/reference/register_kernel.md).
These transforms feed into the model’s transform pipeline, ensuring
parameters respect intended bounds.
