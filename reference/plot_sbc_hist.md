# Plot the Histogram of the Observed Rank Statistics of SBC

Note that this plot is dependent on the number of bins, and a more
general visualization is to use `plot_sbc_ecdf`

## Usage

``` r
plot_sbc_hist(
  ranks,
  bins = 10,
  layout = NA,
  add_stats = TRUE,
  main = NULL,
  add_to_main = NULL
)
```

## Arguments

- ranks:

  A list of named dataframes of the rank statistic

- bins:

  An integer specifying the number of bins to use when plotting the
  histogram

- layout:

  Optional. A numeric vector specifying the layout using
  `par(mfrow = layout)`. `NA` (the default) auto-computes a grid. `NULL`
  leaves the current device layout (`mfrow`/`mfcol`) untouched, drawing
  the panels into the existing grid with no new page between them.

- add_stats:

  Logical. `TRUE` (the default) appends a chi-square
  goodness-of-fit-to-uniform p-value, computed over the displayed bins
  (the exact test of the bars drawn; high p = consistent with
  calibration), as a second row of each panel's title. `FALSE` omits it.

- main:

  Optional. `NULL` (the default) uses the auto-generated per-panel title
  (the first title row). A single string is used as the title on every
  panel. A character vector sets one title per panel and must have the
  same length as the number of panels being plotted. The `add_stats`
  p-value, when shown, is always added as a second title row beneath
  this.

- add_to_main:

  Optional. `NULL` (the default) does nothing. A single string is
  prepended to the start of the (auto-generated or `main`) title of
  every panel. A character vector is prepended panel-by-panel and must
  have the same length as the number of panels being plotted (no
  separator is inserted).

## Value

No returns
