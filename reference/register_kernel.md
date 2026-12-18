# Register a custom C++ trend kernel

Compiles and registers a user-provided C++ function that maps per-trial
kernel parameters and inputs to a numeric vector. The C++ function must
have signature: NumericVector f(NumericMatrix trend_pars, NumericMatrix
input) and provide an exported pointer creator using EMC2_MAKE_PTR.

## Usage

``` r
register_kernel(kernel_parameters, file, transforms = NULL)
```

## Arguments

- kernel_parameters:

  Character vector of kernel parameter names (in order).

- file:

  Path to the C++ file implementing the custom kernel. The file should
  include EMC2/userfun.hpp and define a pointer creator (via
  EMC2_MAKE_PTR) that is exported to R.

- transforms:

  Optional named character vector or list mapping each custom kernel
  parameter name to a transform name (e.g., "identity", "exp", "pnorm").
  Length must match `kernel_parameters`. If unnamed but the correct
  length, the order is assumed to match `kernel_parameters`.

## Value

An `emc2_custom_kernel` object. Pass it to
[`make_kernel()`](https://ampl-psych.github.io/EMC2/reference/make_kernel.md)
as `custom_kernel` with `type = "custom"`. Choose the base with
[`make_base()`](https://ampl-psych.github.io/EMC2/reference/make_base.md).
