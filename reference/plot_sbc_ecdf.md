# Plot the ECDF Difference in SBC Ranks

Plots F_hat(z) - z where F_hat is the empirical CDF of the (normalized)
ranks and z is the Uniform(0,1) CDF. The shaded band is the simultaneous
(1 - gamma) envelope for F_hat(z) - z.

## Usage

``` r
plot_sbc_ecdf(
  ranks,
  layout = NA,
  add_stats = TRUE,
  main = NULL,
  add_to_main = NULL,
  K = 500
)
```

## Arguments

- ranks:

  A list of named dataframes of the rank statistic (raw or normalized)

- layout:

  Optional. A numeric vector specifying the layout using
  `par(mfrow = layout)`. `NA` (the default) auto-computes a grid. `NULL`
  leaves the current device layout (`mfrow`/`mfcol`) untouched, drawing
  the panels into the existing grid with no new page between them.

- add_stats:

  Controls the statistics overlaid on each panel: the three recovery
  statistics (coverage, bias, precision) and `pvalue`, a
  Kolmogorov-Smirnov p-value for uniformity of the ranks (the test
  matching the ECDF-difference curve; high p = consistent with
  calibration). `TRUE` (the default) shows all four at default legend
  positions (coverage `"topleft"`, bias `"topright"`, precision
  `"bottomleft"`, pvalue `"bottomright"`); `FALSE` shows none.
  Alternatively a named list keyed by a subset of `"coverage"`,
  `"bias"`, `"precision"`, `"pvalue"` may be given: each value is a
  [`legend()`](https://rdrr.io/r/graphics/legend.html) position keyword
  (e.g. `"topright"`, `"bottomleft"`, `"center"`) placing that
  statistic, an entry of `FALSE` or `NA` suppresses it, and omitted
  names keep their default position. A statistic's value may instead be
  a named list/vector keyed by parameter (a subset; parameters not named
  use that statistic's default position) to set its position per panel,
  with `FALSE`/`NA` suppressing it on a given panel. The three recovery
  statistics are only available for single-subject SBC (omitted, with a
  warning, for hierarchical SBC output); `pvalue` is computed from the
  ranks and is always shown.

- main:

  Optional. `NULL` (the default) uses the auto-generated per-panel
  title. A single string is used as the title on every panel. A
  character vector sets one title per panel and must have the same
  length as the number of panels being plotted.

- add_to_main:

  Optional. `NULL` (the default) does nothing. A single string is
  prepended to the start of the (auto-generated or `main`) title of
  every panel. A character vector is prepended panel-by-panel and must
  have the same length as the number of panels being plotted (no
  separator is inserted).

- K:

  Optional. Effective sample size of the MCMC that produced the ranks.

## Value

No returns
