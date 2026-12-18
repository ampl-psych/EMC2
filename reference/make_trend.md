# Create a trend specification

Combines one or more
[`make_base()`](https://ampl-psych.github.io/EMC2/reference/make_base.md)
specifications (each of which references a
[`make_kernel()`](https://ampl-psych.github.io/EMC2/reference/make_kernel.md))
into a complete trend object ready for use in
[`design()`](https://ampl-psych.github.io/EMC2/reference/design.md).

## Usage

``` r
make_trend(..., shared = NULL)
```

## Arguments

- ...:

  One or more `emc2_base` objects created by
  [`make_base()`](https://ampl-psych.github.io/EMC2/reference/make_base.md).

- shared:

  Optional named list for parameter sharing across bases or kernels.
  Each entry maps a new shared name to a character vector of existing
  prefixed parameter names that should all resolve to that single name.
  Example: `list(alpha = c("v.alpha", "B.alpha"))`. Validation is
  performed: all referenced names must exist in the assembled parameter
  set.

## Value

An object of class `emc2_trend` with components:

- `kernels`:

  Named list of `emc2_kernel` objects keyed by `kernel_id`. Each has
  finalised `pnames` (prefixed parameter names) and `transforms` slots.

- `bases`:

  List of `emc2_base` objects, each with finalised `pnames` and
  `transforms` slots.

## Details

### Parameter naming

Parameter names are assembled in `make_trend()` by combining the
`target_parameter` of the first base that references a given kernel with
the kernel's generic parameter names (e.g. `q0`, `alpha` → `v.q0`,
`v.alpha`). Base parameters are prefixed with their own
`target_parameter` (e.g. `v.w`).

## See also

[`make_kernel()`](https://ampl-psych.github.io/EMC2/reference/make_kernel.md),
[`make_base()`](https://ampl-psych.github.io/EMC2/reference/make_base.md),
[`trend_help()`](https://ampl-psych.github.io/EMC2/reference/trend_help.md)

## Examples

``` r
# Simple trend on v with a delta kernel
k <- make_kernel(cov_names = "reward", type = "delta")
b <- make_base(target_parameter = "v", type="lin", kernel = k)
trend <- make_trend(b)
get_trend_pnames(trend)
#> [1] "v.q0"    "v.alpha" "v.w"    

# Reusing one kernel for two parameters
k    <- make_kernel(cov_names = "reward", type="delta")
b_v  <- make_base(target_parameter = "v", type="lin", kernel = k, kernel_output = 1L)
b_B  <- make_base(target_parameter = "B", type="add", kernel = k, kernel_output = 2L)
trend <- make_trend(b_v, b_B)
#> Warning: A kernel is referenced by bases targeting 'v' and 'B'. Its parameter names will be prefixed with 'v'. Consider using `shared` to give them a meaningful shared name.
get_trend_pnames(trend)
#> [1] "v.q0"    "v.alpha" "v.w"    
```
