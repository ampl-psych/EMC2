# Recover Partial or Interrupted SBC Results

Reassembles the object normally returned by
[`run_sbc()`](https://ampl-psych.github.io/EMC2/reference/run_sbc.md)
from the intermediate per-replicate files it writes, without running any
further replicates. Use this when a run was interrupted (e.g. a node
reboot) or deliberately aborted and you want to inspect the replicates
completed so far (for example with
[`plot_sbc_ecdf()`](https://ampl-psych.github.io/EMC2/reference/plot_sbc_ecdf.md)
or
[`plot_sbc_hist()`](https://ampl-psych.github.io/EMC2/reference/plot_sbc_hist.md)).

## Usage

``` r
recover_sbc(
  tempdir,
  design,
  fileName = NULL,
  prior_in = NULL,
  type = c("auto", "single", "hierarchical"),
  verbose = TRUE
)
```

## Arguments

- tempdir:

  Character. The directory containing the SBC replicate files to
  recover. Either the `_temp` directory
  [`run_sbc()`](https://ampl-psych.github.io/EMC2/reference/run_sbc.md)
  writes (`rep_<i>.rds`, plus `prior_samples.rds`), or a directory
  holding the persistent `<base>_rep_<i>.rds` files; the run's base name
  is auto-detected in the latter case. Must be supplied.

- design:

  The emc design used for the run. Used to name the recovered parameters
  (and, for hierarchical recovery, the group-mean `mu` columns). Must be
  supplied. May alternatively be a character vector of the parameter
  names directly.

- fileName:

  Character or NULL. Optional save location, behaving as in
  [`run_sbc()`](https://ampl-psych.github.io/EMC2/reference/run_sbc.md):
  the recovered object is written there in
  [`run_sbc()`](https://ampl-psych.github.io/EMC2/reference/run_sbc.md)'s
  format (so the file is indistinguishable from a normal run that
  finished at the recovered number of replicates). When `NULL` (the
  default) nothing is written to disk; the result is only returned, so
  the recovered object is never placed in `tempdir` unless you
  explicitly point `fileName` there.

- prior_in:

  Optional emc prior list. Currently only used for validation; the prior
  draws are read from disk, not redrawn.

- type:

  Character. `"auto"` (default) detects single vs hierarchical from the
  rep files; otherwise force `"single"` or `"hierarchical"`.

- verbose:

  Logical. Whether to print progress/recovery messages.

## Value

Invisibly, the same structure
[`run_sbc()`](https://ampl-psych.github.io/EMC2/reference/run_sbc.md)
returns (for single fits an SBC list of rank/med/bias/coverage; for
hierarchical fits a list with `rank`, `prior` and `rand_effects`), as if
the run had finished at the recovered number of replicates. The integer
replicate indices included are stored in the `"recovered_reps"`
attribute. For hierarchical recovery when the prior draws are
unavailable, `$prior` is `NULL` (ranks are still fully recovered). When
`fileName` is supplied the object is also saved there: for single fits
as `SBC` (plus `prior_alpha` when available), for hierarchical fits as
`SBC_temp`, matching
[`run_sbc()`](https://ampl-psych.github.io/EMC2/reference/run_sbc.md).

## Details

[`run_sbc()`](https://ampl-psych.github.io/EMC2/reference/run_sbc.md)
writes one file per completed replicate (in
`<fileName-without-extension>_temp/rep_<i>.rds`, and persistent
`<base>_rep_<i>.rds` files next to `fileName`) plus the prior draws
(`prior_samples.rds` in the temp directory, or `prior_mu`/`prior_var` /
`prior_alpha` in `fileName`). This function gathers whichever replicate
files survive and assembles them exactly as a completed run would.

To instead *continue* an interrupted run to the target number of
replicates, simply re-issue the original
[`run_sbc()`](https://ampl-psych.github.io/EMC2/reference/run_sbc.md)
call with the same `fileName`: it resumes from the completed replicates
and runs only the missing ones. Note that faithful resumption requires
the original prior draws (`prior_samples.rds` or the prior saved in
`fileName`); if only the `rep_<i>.rds` files survive, the results can
still be inspected here but the run cannot be resumed (a new run would
re-pair replicate indices with different true parameters).
