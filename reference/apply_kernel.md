# Apply a single kernel to one subject's data

Apply a single kernel to one subject's data

## Usage

``` r
apply_kernel(kernel_pars, emc, subject = 1, input_pars = NULL)
```

## Arguments

- kernel_pars:

  A named vector of kernel parameters on the sampled scale. Use `NULL`
  for kernels that do not require parameters.

- emc:

  An `emc`.

- subject:

  Subject index for which to apply the kernel. Defaults to `1`.

- input_pars:

  Optional matrix with named columns for parameters used as kernel
  inputs. Values are taken from the first row on the sampled scale.

## Value

A matrix containing the first output stream of the kernel.
