# Add information about missing values to data and modify/filter accordingly.

Columns corresponding to LC, UT, LC, UC, and pContaminant arguments are
added to the return, specifying, respectively, if a row is subject to
lower or upper truncation, lower or upper censoring, or contamination
with the given probability. Truncation removes rows. Contamination makes
R = NA and the rt = Inf, and is applied after truncation but before
censoring. Lower/upper censoring sets R = NA unless
LCresponse/UCresponse = TRUE and rt = NA if LCdireciton/UCdireciton =
TRUE (else NA). All of these arguments can be: 1) NULL, in which case if
the data frame has a column of that name it is used, or if not the
default is used (see argument definition), 2) a scalar/logical (same
value for every data row), 3) a subject-named vector (same value for
each subject), 4) a vector with length matching data rows, or 5) a
function taking data as it argument that creates a column of appropriate
values. Note that if this function returns a subject named vector it
will be expanded as in case (3). For rows with response (column R)
"nogo" the following are enforced: UC=LC=LT=0, UT=Inf,
UCdirection=UCresponse=TRUE

## Usage

``` r
make_missing(
  data,
  LT = NULL,
  UT = NULL,
  LC = NULL,
  UC = NULL,
  LCresponse = NULL,
  UCresponse = NULL,
  LCdirection = NULL,
  UCdirection = NULL,
  no_truncate = FALSE,
  no_censor = FALSE,
  pContaminant = NULL,
  verbose = FALSE,
  rt_resolution = 1/60,
  digits = 2
)
```

## Arguments

- data:

  Data frame to be modified

- LT:

  Lower truncation bound below which data are removed, default 0.

- UT:

  Upper truncation bound above which data are removed, default Inf.

- LC:

  Lower censoring bound, default 0.

- UC:

  Upper censoring bound, default Inf.

- LCresponse:

  Logical. Default FALSE; if TRUE, retain responses on lower-censored
  trials.

- UCresponse:

  Logical. Default FALSE; if TRUE, retain responses on upper-censored
  trials.

- LCdirection:

  Logical. Default TRUE, lower-censored RTs are coded as -Inf; if FALSE,
  as NA.

- UCdirection:

  Logical. Default TRUE, upper-censored RTs are coded as Inf; if FALSE,
  as NA.

- no_truncate:

  Logical, default FALSE, for TRUE don't apply truncation to row (except
  if GO/NOGO).

- no_censor:

  Logical, default FALSE, for TRUE don't apply censor to row (except if
  GO/NOGO).

- pContaminant:

  Probability of contamination, default 0.

- verbose:

  Logical. Default FALSE, if TRUE report effects of filtering.

- rt_resolution:

  A double, see make_emc, specified here so binning of rt and
  LC/UC/LT/UT is consistent. The default is 1/60 as in make_emc, but
  when make_missing is called by make_data the default is to do nothing
  unless an explicit is value passed in the missing list.

- digits:

  Integer, number of decimal places used when rounding the percentage
  summaries reported when `verbose = TRUE`. Default 2.

## Value

A filtered and modified data frame with added/updated LC, UC, LT and UT
columns

## Details

The added `missingness` column codes each row as NA (observed), 1 (lower
censored), 2 (upper censored) or 3 (both). For stop-signal data (an SSD
column is present) an intrinsic no-response (successful stop or go
failure) is coded 2: under a finite UC it cannot be distinguished from a
too-slow response, and with UC = Inf the code-2 likelihood is the
no-response probability. Codes 0 (accumulator not participating) and 4
(silent accumulator) are set by the user through design functions, not
here.

## Examples

``` r
# First make some data
  designRDM <- design(model = RDM,
  factors = list(subjects = 1:2, S = c("left", "right")),Rlevels = c("left", "right"),
  matchfun = function(d) as.numeric(d$S) == as.numeric(d$lR),
  formula = list(B ~ 1, v ~ lM, A ~ 1, t0 ~ 1, s ~ lM),
  constants = c(s = log(1)))
#> 
#>  Sampled Parameters: 
#> [1] "B"        "v"        "v_lMTRUE" "A"        "t0"       "s_lMTRUE"
#> 
#>  Design Matrices: 
#> $B
#>  B
#>  1
#> 
#> $v
#>     lM v v_lMTRUE
#>   TRUE 1        1
#>  FALSE 1        0
#> 
#> $A
#>  A
#>  1
#> 
#> $t0
#>  t0
#>   1
#> 
#> $s
#>     lM s s_lMTRUE
#>   TRUE 1        1
#>  FALSE 1        0
#> 
p_vector <- log(c(B=2,A=.5,t0=0.2,v=1,v_lMTRUE=2,s_lMTRUE=.8))
dat <- make_data(p_vector, designRDM, n_trials = 10)

# Filter data frame without LT/UC/LT/UT columns (as in most real data files)
data <- dat
mdata <- make_missing(dat,LT=.7,LC=.75,UC=1.5,UT=1.6,verbose=TRUE)
#> % lower truncation
#> [1] 0
#> % upper truncation
#> [1] 7.5
#> % lower censoring (after truncation)
#> [1] 5.41
#> % upper censoring (after truncation)
#> [1] 5.41
```
