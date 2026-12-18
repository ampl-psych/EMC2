# Plot Mean SRRT

Plots panels of the mean signal-respond response time (SRRT) as a
function of user-defined SSD bins/categories for each level of specified
factors of stop-signal data. Optionally, posterior and/or prior
predictive SRRT summaries can be overlaid.

## Usage

``` r
plot_ss_srrt(
  input,
  post_predict = NULL,
  prior_predict = NULL,
  probs = seq(0, 1, length.out = 5),
  factors = NULL,
  within_plot = NULL,
  use_global_quantiles = TRUE,
  ssd_binning = c("quantile", "value"),
  ssd_round = NULL,
  on_duplicate_quantiles = c("reduce", "value", "error"),
  subject = NULL,
  quants = c(0.025, 0.975),
  functions = NULL,
  n_cores = 1,
  n_post = 50,
  layout = NA,
  to_plot = c("data", "posterior", "prior")[1:2],
  use_lim = c("data", "posterior", "prior")[1:2],
  legendpos = c("topleft", "bottomright"),
  posterior_args = list(),
  prior_args = list(),
  predictive_points = FALSE,
  predictive_point_args = list(),
  print_plot_data = FALSE,
  ...
)
```

## Arguments

- input:

  An emc object, a stop-signal data frame, or a named list of objects of
  the same type. See Data format for required columns.

- post_predict:

  Optional posterior predictive data frame, or a corresponding named
  list when `input` is a list. Include `postn` to identify predictive
  draws; see Data format.

- prior_predict:

  Optional prior predictive data frame, or a corresponding named list
  when `input` is a list. Include `postn` to identify predictive draws;
  see Data format.

- probs:

  Strictly increasing numeric vector from 0 to 1 that defines SSD
  quantile bins/categories.

- factors:

  Character vector of factor names to aggregate over; defaults to
  plotting full data set ungrouped by factors if NULL.

- within_plot:

  Character indicating factor for which SRRT summaries are plotted in
  the same panel

- use_global_quantiles:

  If set to FALSE, the SSD-categories are defined in terms of the
  quantiles of the SSD distribution for each participant, and then
  averaged over participants.

- ssd_binning:

  Character. `"quantile"` uses SSD quantile bins; `"value"` groups by
  SSD values.

- ssd_round:

  Optional numeric bin width for rounding SSD values before stop-signal
  binning.

- on_duplicate_quantiles:

  Character. What to do when quantile breaks are duplicated: `"reduce"`
  (the default) uses the largest evenly spaced quantile grid with
  distinct breaks and at least two bins, or falls back to value-based
  SSD bins; `"value"` switches directly to value bins for all plotted
  sources; `"error"` stops. Reductions and switches are reported with a
  message.

- subject:

  Subset the data to a single subject (by index or name).

- quants:

  Numeric vector of exactly two predictive interval quantile bounds that
  bracket 0.5 (e.g. c(0.025, 0.975)).

- functions:

  A named list of functions that create columns in the data and
  predictives. Each function receives a data frame and returns a column;
  the list name specifies the column name. See Examples for combining
  difficulty and age group into one plotting factor.

- n_cores:

  Number of CPU cores to use if generating predictives from an emc
  object.

- n_post:

  Number of posterior draws to simulate if needed for predictives.

- layout:

  Numeric vector used in par(mfrow=...); use NA for auto-layout.

- to_plot:

  Character vector containing any of "data", "posterior", or "prior".
  Controls observed-data display and generation of missing predictives.
  Explicitly supplied `post_predict` and `prior_predict` are plotted
  even when their source is omitted from `to_plot`.

- use_lim:

  Character vector controlling which source(s) define axis limits

- legendpos:

  Character vector controlling the positions of the legends

- posterior_args:

  Optional list of graphical parameters for posterior lines/ribbons.

- prior_args:

  Optional list of graphical parameters for prior lines/ribbons.

- predictive_points:

  Logical. If `TRUE`, plot the draw-level posterior/prior predictive
  summaries as points.

- predictive_point_args:

  Optional list of graphical parameters for predictive points. Supports
  `jitter` for deterministic horizontal jitter.

- print_plot_data:

  Logical. If `TRUE`, print the plotted summary data and count columns
  used to form each plotted point/bin.

- ...:

  Other graphical parameters for the real data lines.

## Value

Invisibly returns the plotted summary data.

## Details

Per default, SSDs are pooled over participants before calculating
quantiles, so the same absolute SSD range is used to get mean SRRT for
each participant, and then these mean SRRTs are averaged over
participants (see `use_global_quantiles`).

Posterior/prior predictive intervals are quantile intervals of the
plotted summary across predictive draws. Observed data are plotted with
error bars (plus/minus the standard error per SSD bin/category).

For SRRT summaries, the number of signal-respond RTs contributing to a
predictive draw can vary across SSD bins because response occurrence is
itself simulated. Sparse high-SSD bins can therefore produce predictive
intervals based on fewer contributing draw-level summaries.

## Data format

Data frames must contain `subjects`, `SSD`, `R`, and `rt`. Columns named
in `factors` or `within_plot` must be present or created using
`functions`. `subjects` identifies participants; `SSD` and `rt` are in
seconds. Use `SSD = Inf` for go trials and `NA` in both `R` and `rt` for
non-responses. Only trials with finite SSDs contribute to the
stop-signal summaries.

Supplied posterior/prior predictive data should contain the same trial
columns and a `postn` column identifying the predictive draw. All trials
and participants belonging to one draw share its `postn` value.
Summaries are calculated separately for each draw before taking
predictive quantiles. Without `postn`, supplied predictions are pooled
into one data set and summarized like observed data, without intervals
across predictive draws. Predictives generated from an emc object
already contain `postn`.

## SSD binning

Quantile bins need distinct breakpoints. With fixed or staircase SSDs,
repeated values can make two or more requested quantiles identical, even
when several distinct SSD values are present.

Global quantile binning (`use_global_quantiles = TRUE`) requires
matching sets of distinct finite SSD values across plotted sources
containing stop trials. Matching is checked after any rounding specified
by `ssd_round`. If the sets differ, `on_duplicate_quantiles = "reduce"`
or `"value"` switches to SSD-value bins, while `"error"` stops, even
when the quantile breakpoints are distinct. Differences can occur when
predictive simulations rerun an adaptive staircase.

For discrete SSD designs, use `ssd_binning = "value"` to plot each SSD
value separately. Set `ssd_round` if small numerical differences should
be treated as the same delay. In this mode, `probs`,
`use_global_quantiles`, and `on_duplicate_quantiles` are ignored.

By default, `on_duplicate_quantiles = "reduce"` tries fewer quantile
bins when quantile breaks coincide. If no shared grid with at least two
bins is available, all plotted sources switch to SSD-value bins. Both
changes are reported with a message. `on_duplicate_quantiles = "value"`
switches directly to value bins. Set `on_duplicate_quantiles = "error"`
to stop instead.

## Examples

``` r
# Repeated fixed SSDs can give identical quantile breakpoints.
dat <- data.frame(
  subjects = factor(rep(1:2, each = 8)),
  SSD = rep(c(.1, .1, .1, .1, .1, .2, .3, .4), 2),
  R = factor(rep(c("go", NA, "go", NA, "go", "go", "go", "go"), 2)),
  rt = rep(c(.40, NA, .45, NA, .50, .55, .60, .65), 2)
)
plot_ss_srrt(dat, ssd_binning = "value",
                    to_plot = "data", use_lim = "data")
#> `probs`, `use_global_quantiles`, and `on_duplicate_quantiles` are ignored when `ssd_binning = "value"`.

plot_ss_srrt(dat, on_duplicate_quantiles = "value",
                    to_plot = "data", use_lim = "data")
#> Duplicate quantile values detected; switching to SSD value bins.
plot_ss_srrt(dat, on_duplicate_quantiles = "reduce",
                    to_plot = "data", use_lim = "data")
#> No shared quantile grid with at least two bins is available; switching to SSD value bins.

# Overlay each combination of difficulty and age group.
dat$difficulty <- factor(rep(c("easy", "difficult"), length.out = nrow(dat)))
dat$age_group <- factor(ifelse(dat$subjects == "1", "younger", "older"))
plot_ss_srrt(
  dat,
  functions = list(
    condition = function(d) interaction(
      d$difficulty, d$age_group, sep = "_", drop = TRUE
    )
  ),
  within_plot = "condition",
  ssd_binning = "value",
  to_plot = "data",
  use_lim = "data"
)
#> `probs`, `use_global_quantiles`, and `on_duplicate_quantiles` are ignored when `ssd_binning = "value"`.
```
