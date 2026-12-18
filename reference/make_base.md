# Create a base specification linking a kernel output to a model parameter

Create a base specification linking a kernel output to a model parameter

## Usage

``` r
make_base(
  target_parameter,
  type,
  kernel,
  kernel_output = 1L,
  coding = NULL,
  phase = "premap"
)
```

## Arguments

- target_parameter:

  Character string naming the model parameter to which the trend is
  applied (e.g. `"v"`, `"B"`).

- type:

  Character string specifying the base function. One of `"lin"`,
  `"centered"`, `"add"`, `"identity"`. See
  [`trend_help()`](https://ampl-psych.github.io/EMC2/reference/trend_help.md)
  for details.

- kernel:

  An `emc2_kernel` object created by
  [`make_kernel()`](https://ampl-psych.github.io/EMC2/reference/make_kernel.md).

- kernel_output:

  Integer selecting which output of the kernel to use. Non-sequential
  kernels always have one output (`1L`). Sequential kernels (delta
  family) may have more; use
  [`trend_help()`](https://ampl-psych.github.io/EMC2/reference/trend_help.md)
  to see available outputs. Defaults to `1L`.

- coding:

  Optional named list of functions that translate trial-level covariates
  into accumulator-specific predictors. Each function must accept
  `(dadm, cov_names)` and return a matrix of size
  `(nrow(dadm), length(cov_names))`, coding how each covariate
  contributes to each accumulator on each trial.

- phase:

  Character string; one of `"premap"`, `"pretransform"`,
  `"posttransform"`. Controls when the trend is applied in the parameter
  computation pipeline. Defaults to `"premap"`.

## Value

An object of class `emc2_base`.

## Details

### Coding

The `coding` argument allows you to specify how trial-by-trial
covariates influence model parameters for each accumulator. This is
useful when the same covariate enters different accumulators with
different signs or weights (e.g. an advantage coding for RL-DDM or
RL-ARD models).

A coding function must have the signature `function(dadm, cov_names)`
and return a numeric matrix with `nrow(dadm)` rows and
`length(cov_names)` columns. The matrix codes how each covariate
contributes to the current accumulator on each trial.

A minimal example — an *advantage* map that codes the chosen accumulator
as +1 and the unchosen accumulator as -1:

    advantage_map <- function(dadm, cov_names) {
      lS      <- paste0("cov", ifelse(dadm$lR == "left",  dadm$cov_left,  dadm$cov_right))
      lSother <- paste0("cov", ifelse(dadm$lR == "right", dadm$cov_left,  dadm$cov_right))
      plus  <- sapply(cov_names, function(x) ifelse(lS      == x,  1, 0))
      minus <- sapply(cov_names, function(x) ifelse(lSother == x, -1, 0))
      plus + minus
    }

## See also

[`make_kernel()`](https://ampl-psych.github.io/EMC2/reference/make_kernel.md),
[`make_trend()`](https://ampl-psych.github.io/EMC2/reference/make_trend.md),
[`trend_help()`](https://ampl-psych.github.io/EMC2/reference/trend_help.md)

## Examples

``` r
# --- Single covariate map (advantage coding) ---

data <- data.frame(
  subjects  = rep(1, 2),
  S         = c("left", "right"),
  cov_left  = c("1", "4"),
  cov_right = c("3", "2"),
  rt        = c(1.2, 0.8),
  R         = factor(c("left", "right")),
  cov1 = c(1, NA), cov2 = c(NA, 1),
  cov3 = c(NA, 1), cov4 = c(1,  1)
)

advantage_map <- function(dadm, cov_names) {
  lS      <- paste0("cov", ifelse(dadm$lR == "left",  dadm$cov_left,  dadm$cov_right))
  lSother <- paste0("cov", ifelse(dadm$lR == "right", dadm$cov_left,  dadm$cov_right))
  map_plus  <- sapply(cov_names, function(col) ifelse(lS      == col,  1, 0))
  map_minus <- sapply(cov_names, function(col) ifelse(lSother == col, -1, 0))
  map_plus + map_minus
}

k <- make_kernel(cov_names=c("cov1", "cov2", "cov3", "cov4"), type="delta", at="lR")
b <- make_base(target_parameter="v", type="lin", kernel=k,
               coding = list(differences = advantage_map))
trend <- make_trend(b)

design_RDM <- design(
  model   = RDM,
  data    = data,
  formula = list(B ~ 1, v ~ 1, t0 ~ 1),
  trend   = trend
)
#> Intercept formula added for trend_pars: v.q0, v.alpha, v.w_differences
#> Parameter(s) A, s not specified in formula and assumed constant.
#> 
#>  Sampled Parameters: 
#> [1] "B"               "v"               "t0"              "v.q0"           
#> [5] "v.alpha"         "v.w_differences"
#> 
#>  Design Matrices: 
#> $B
#>  B
#>  1
#> 
#> $v
#>  v
#>  1
#> 
#> $t0
#>  t0
#>   1
#> 
#> $v.q0
#>  v.q0
#>     1
#> 
#> $v.alpha
#>  v.alpha
#>        1
#> 
#> $v.w_differences
#>  v.w_differences
#>                1
#> 
#> $A
#>  A
#>  1
#> 
#> $s
#>  s
#>  1
#> 

emc <- make_emc(data, design_RDM, type = "single")
#> Disabling compression for models with sequential kernels: 1
#> Processing data set 1
attr(emc[[1]]$data[[1]], "covariate_coding")
#> $differences
#>      cov1 cov2 cov3 cov4
#> [1,]    1    0   -1    0
#> [2,]   -1    0    1    0
#> [3,]    0   -1    0    1
#> [4,]    0    1    0   -1
#> 


# --- Multiple covariate coding (advantage + sum, for RL-ARD models) ---

sum_map <- function(dadm, cov_names) {
  lS      <- paste0("cov", ifelse(dadm$lR == "left",  dadm$cov_left,  dadm$cov_right))
  lSother <- paste0("cov", ifelse(dadm$lR == "right", dadm$cov_left,  dadm$cov_right))
  map_this  <- sapply(cov_names, function(col) ifelse(lS      == col, 1, 0))
  map_other <- sapply(cov_names, function(col) ifelse(lSother == col, 1, 0))
  map_this + map_other
}

b2 <- make_base(target_parameter = "v", type="lin", kernel = k,
                coding = list(sums = sum_map))
trend2 <- make_trend(b, b2)

# The model now includes two base parameters (e.g. v.w_differences, v.w_sums)
get_trend_pnames(trend2)
#> [1] "v.q0"            "v.alpha"         "v.w_differences" "v.w_sums"       

design_RDM2 <- design(
  model   = RDM,
  data    = data,
  formula = list(B ~ 1, v ~ 1, t0 ~ 1),
  trend   = trend2
)
#> Intercept formula added for trend_pars: v.q0, v.alpha, v.w_differences, v.w_sums
#> Parameter(s) A, s not specified in formula and assumed constant.
#> 
#>  Sampled Parameters: 
#> [1] "B"               "v"               "t0"              "v.q0"           
#> [5] "v.alpha"         "v.w_differences" "v.w_sums"       
#> 
#>  Design Matrices: 
#> $B
#>  B
#>  1
#> 
#> $v
#>  v
#>  1
#> 
#> $t0
#>  t0
#>   1
#> 
#> $v.q0
#>  v.q0
#>     1
#> 
#> $v.alpha
#>  v.alpha
#>        1
#> 
#> $v.w_differences
#>  v.w_differences
#>                1
#> 
#> $v.w_sums
#>  v.w_sums
#>         1
#> 
#> $A
#>  A
#>  1
#> 
#> $s
#>  s
#>  1
#> 

emc2 <- make_emc(data, design_RDM2, type = "single")
#> Disabling compression for models with sequential kernels: 1
#> Processing data set 1
attr(emc2[[1]]$data[[1]], "covariate_coding")
#> $differences
#>      cov1 cov2 cov3 cov4
#> [1,]    1    0   -1    0
#> [2,]   -1    0    1    0
#> [3,]    0   -1    0    1
#> [4,]    0    1    0   -1
#> 
#> $sums
#>      cov1 cov2 cov3 cov4
#> [1,]    1    0    1    0
#> [2,]    1    0    1    0
#> [3,]    0    1    0    1
#> [4,]    0    1    0    1
#> 
```
