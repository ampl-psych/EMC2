#' Specify a Design and Model
#'
#' This function combines information regarding the data, type of model, and
#' the model specification.
#'
#' @param formula A list. Contains the design formulae in the
#' format `list(y ~ x, a ~ z)`.
#' @param factors A named list containing all the factor variables that span
#' the design cells and that should be taken into account by the model.
#' The name `subjects` must be used to indicate the participant factor variable,
#' also in the data.
#'
#' Example: `list(subjects=levels(dat$subjects), condition=levels(dat$condition))`
#'
#' @param Rlevels A character vector. Contains the response factor levels.
#' Example: `c("right", "left")`
#' @param model A function, specifies the model type.
#' Choose from the drift diffusion model`DDM()`,
#' the log-normal race model (`LNR()`), the linear ballistic model (`LBA()`),
#' the racing diffusion model `RDM()`, or define your own
#' model functions.
#' @param data A data frame. `data` can be used to automatically detect
#'  `factors`, `Rlevels` and `covariates` in a dataset. The variable `R` needs
#'  to be a factor variable indicating the response variable. Any numeric column
#'  except `trials` and `rt` are treated as covariates, and all remaining factor
#'  variables are internally used in `factors`.
#' @param contrasts Optional. A named list specifying a design matrix.
#' Example for supplying a customized design matrix:
#' `list(lM = matrix(c(-1/2,1/2),ncol=1,dimnames=list(NULL,"diff"))))`
#' @param matchfun A function. Only needed for race models. Specifies whether a
#' response was correct or not. Example: `function(d)d$S==d$lR` where lR refers
#' to the latent response factor.
#' @param constants A named vector that sets constants. Any parameter in
#' `sampled_pars` can be set constant.
#' @param covariates Names of numeric covariates.
#' @param functions List of functions to create new factors based on those in
#' the factors argument. These new factors can then be used in `formula`.
#' @param report_p_vector Boolean. If TRUE (default), it returns the vector of
#' parameters to be estimated.
#' @param pre_transform Optional coefficient link declarations before design mapping.
#' @param transform A list with custom transformations to be applied to the parameters of the model,
#' if the conventional transformations aren't desired.
#' See `DDM()` for an example of such transformations
#' @param bound A list with custom bounds to be applied to the parameters of the model,
#' if the conventional bound aren't desired.
#' see `DDM()` for an example of such bounds. Bounds are used to set limits to
#' the likelihood landscape that cannot reasonable be achieved with `transform`
#' @param parameter_design A list specifying linear reparameterisations of model
#'   parameters in terms of sampled parameters. It must contain:
#'   \describe{
#'     \item{`weights`}{A named numeric matrix where each row defines one
#'       reparameterised model parameter and each column is either a sampled
#'       parameter name or the name of a function in `functions`. The row names
#'       become the names of the reparameterised model parameters. The value in
#'       each cell is the weight applied to that column's contribution.}
#'   }
#'
#'   Example — a static reparameterisation of `alphaPos` and `alphaNeg` into mean and difference
#'   components:
#'   \preformatted{
#'   parameter_design = list(
#'     weights = matrix(
#'       c(1,  0.5,
#'         1, -0.5),
#'       nrow = 2, byrow = TRUE,
#'       dimnames = list(c("alphaPos", "alphaNeg"),
#'                       c("alphaMean", "alphaDiff"))
#'     )
#'   )
#'   }
#' @param ... Additional, optional arguments
#'
#' @return A design list.
#' @examples
#'
#' # load example dataset
#' dat <- forstmann
#'
#' # create a function that takes the latent response (lR) factor (d) and returns a logical
#' # defining the correct response for each stimulus. Here the match is simply
#' # such that the S factor equals the latent response factor
#' matchfun <- function(d)d$S==d$lR
#'
#' # When working with lM and lR, it can be useful to design  an
#' # "average and difference" contrast matrix. For binary responses, it has a
#' # simple canonical form
#' ADmat <- matrix(c(-1/2,1/2),ncol=1,dimnames=list(NULL,"diff"))
#'
#' # Create a design for a linear ballistic accumulator model (LBA) that allows
#' # thresholds to be a function of E and lR. The final result is a 9 parameter model.
#' design_LBABE <- design(data = dat,model=LBA,matchfun=matchfun,
#'                             formula=list(v~lM,sv~lM,B~E+lR,A~1,t0~1),
#'                             contrasts=list(v=list(lM=ADmat)),
#'                             constants=c(sv=log(1)))
#' @export
#'
#'
design <- function(formula = NULL,factors = NULL,Rlevels = NULL,model,data=NULL,
                   contrasts=NULL,matchfun=NULL,constants=NULL,covariates=NULL,
                   functions=NULL,report_p_vector=TRUE,
                   transform = NULL, bound = NULL, parameter_design=NULL,
                   pre_transform=NULL){

  if(any(names(factors) %in% c("trial", "R", "rt", "lR", "lM"))){
    stop("Please do not use any of the following names within factors argument: trial, R, rt, lR, lM")
  }

  if(any(grepl("_", names(factors)))){
    stop("_ in variable names detected. Please refrain from using any underscores.")
  }

  if (!is.null(data)) {
    if(!"subjects" %in% colnames(data)) stop("make sure subjects identifier is present in data")
    data$subjects <- factor(data$subjects)
    facs <- lapply(data,levels)
    nfacs <- facs[unlist(lapply(facs,is.null))]
    facs <- facs[!unlist(lapply(facs,is.null))]
    Rlevels <- facs[["R"]]
    factors <- facs[names(facs)!="R"]
    nfacs <- nfacs[!(names(nfacs) %in% c("trials","rt"))]
    all_preds <- unlist(lapply(lapply(formula, `[[`, 3L), all.vars))
    if (length(nfacs)>0){
      covariates <- names(nfacs)
      if(length(covariates) == 0) covariates <- NULL
    }
  }

  if(!is.null(parameter_design)) {
    parameter_design <- parse_parameter_design(parameter_design)  # translate once here
    formula <- check_parameter_design(parameter_design, formula, constants)
  }
  # Check if all parameters in the model are specified in the formula
  nams <- unlist(lapply(formula,function(x) as.character(stats::terms(x)[[2]])))
  if (!all(sort(names(model()$p_types)) %in% sort(nams))){
    p_types <- model()$p_types
    not_specified <- sort(names(p_types))[!sort(names(p_types)) %in% sort(nams)]

    # parameter_design output parameters don't need to be in formula
    if (!is.null(parameter_design)) {
      pd_targets <- rownames(parameter_design$weights)
      not_specified <- not_specified[!not_specified %in% pd_targets]
    }
    sampled_by_default <- intersect(not_specified, model_sampled_by_default(model()))
    assumed_constant <- setdiff(not_specified, sampled_by_default)
    if (length(assumed_constant) > 0) {
      message(
        paste0(
          "Parameter(s) ",
          paste0(assumed_constant, collapse = ", "),
          " not specified in formula and assumed constant."
        )
      )
    }
    additional_constants <- p_types[assumed_constant]
    names(additional_constants) <- assumed_constant
    constants <- c(constants, additional_constants[!names(additional_constants) %in% names(constants)])
    for(add_constant in not_specified) formula[[length(formula)+ 1]] <- as.formula(paste0(add_constant, "~ 1"))
  }
  prepared_design <- model_prepare_design(
    model(),
    formula = formula,
    constants = constants,
    factors = factors,
    Rlevels = Rlevels,
    covariates = covariates,
    functions = functions
  )
  formula <- prepared_design$formula
  constants <- prepared_design$constants

  design <- list(Flist=formula,Ffactors=factors,Rlevels=Rlevels,
                 Clist=contrasts,matchfun=matchfun,constants=constants,
                 Fcovariates=covariates,Ffunctions=functions,model=model,
                 parameter_design=parameter_design)
  class(design) <- "emc.design"

  p_vector <- sampled_pars(design)
  lhs_terms <- unlist(lapply(formula, function(x) as.character(stats::terms(x)[[2]])))

  # Check that all formula LHS terms are valid model p_types or parameter_design sources
  if (!is.null(formula) && !all(lhs_terms %in% names(model()$p_types))) {
    if(!is.null(parameter_design)) {
      pd_sources <- colnames(parameter_design$weights)
    } else {
      pd_sources <- character(0)
    }
    invalid_terms <- lhs_terms[!lhs_terms %in% c(names(model()$p_types), pd_sources)]
    if (length(invalid_terms) > 0) {
      stop(paste0("Parameter(s) ", paste0(invalid_terms, collapse = ", "),
                  " in formula not found in model p_types"))
    }
  }
  model_list <- model()
  model_list$transform <- fill_transform(transform,model)
  model_list$bound <- fill_bound(bound,model)
  model_list$pre_transform <- fill_transform(pre_transform, model = model, p_vector = p_vector, is_pre = TRUE)
  model <- function(){return(model_list)}
  design$model <- model
  attr(design,"p_vector") <- p_vector
  if (report_p_vector) {
    summary(design, data = data)
  }
  return(design)
}

#' Contrast Enforcing Equal Prior Variance on each Level
#'
#' Typical contrasts impose different levels of marginal prior variance for the different levels.
#' This contrast can be used to ensure that each level has equal marginal priors (Rouder, Morey, Speckman, & Province; 2012).
#'
#' @param n An integer. The number of items for which to create the contrast
#'
#' @return A contrast matrix.
#' @export
#' @examples{
#' design_DDMaE <- design(data = forstmann,model=DDM, contrasts = list(E = contr.bayes),
#' formula =list(v~S,a~E, t0~1, s~1, Z~1, sv~1, SZ~1),
#' constants=c(s=log(1)))
#' }
contr.bayes <- function(n) {
  if (length(n) <= 1L) {
    if (is.numeric(n) && length(n) == 1L && n > 1L)
      levels <- seq_len(n)
    else stop("not enough degrees of freedom to define contrasts")
  }
  else levels <- n
  levels <- as.character(levels)
  n <- length(levels)
  cont <- diag(n)
  a <- n
  I_a <- diag(a)
  J_a <- matrix(1, nrow = a, ncol = a)
  Sigma_a <- I_a - J_a/a
  cont <- eigen(Sigma_a)$vectors[,seq_len(a-1), drop = FALSE]
  return(cont)
}


#' Contrast Enforcing Increasing Estimates
#'
#' Each level will be estimated additively from the previous level
#'
#' @param n an integer. The number of items for which to create the contrast.
#'
#' @return a contrast matrix.
#' @export
#' @examples{
#' design_DDMaE <- design(data = forstmann,model=DDM, contrasts = list(E = contr.increasing),
#' formula =list(v~S,a~E, t0~1, s~1, Z~1, sv~1, SZ~1),
#' constants=c(s=log(1)))
#' }
contr.increasing <- function(n)
{
  if (length(n) <= 1L) {
    if (is.numeric(n) && length(n) == 1L && n > 1L)
      levels <- seq_len(n)
    else stop("not enough degrees of freedom to define contrasts")
  }
  else levels <- n
  levels <- as.character(levels)
  n <- length(levels)
  contr <- matrix(0,nrow=n,ncol=n-1,dimnames=list(NULL,2:n))
  contr[lower.tri(contr)] <- 1
  contr
}

#' Contrast Enforcing Decreasing Estimates
#'
#' Each level will be estimated as a reduction from the previous level
#'
#' @param n an integer. The number of items for which to create the contrast.
#'
#' @return a contrast matrix.
#' @export
#' @examples{
#' design_DDMaE <- design(data = forstmann,model=DDM, contrasts = list(E = contr.decreasing),
#' formula =list(v~S,a~E, t0~1, s~1, Z~1, sv~1, SZ~1),
#' constants=c(s=log(1)))
#' }
contr.decreasing <- function(n) {
  out <- contr.increasing(n)
  out[dim(out)[1]:1,]
}

#' Anova Style Contrast Matrix
#'
#' Similar to `contr.helmert`, but then scaled to estimate differences between conditions. Use in `design()`.
#'
#' @param n An integer. The number of items for which to create the contrast
#'
#' @return A contrast matrix.
#' @export
#' @examples{
#' design_DDMaE <- design(data = forstmann,model=DDM, contrasts = list(E = contr.anova),
#' formula =list(v~S,a~E, t0~1, s~1, Z~1, sv~1, SZ~1),
#' constants=c(s=log(1)))
#' }

contr.anova <- function(n) {
  if (length(n) <= 1L) {
    if (is.numeric(n) && length(n) == 1L && n > 1L)
       levels <- seq_len(n) else
         stop("not enough degrees of freedom to define contrasts")
  } else levels <- n
  levels <- as.character(levels)
  n <- length(levels)
  contr <- stats::contr.helmert(n)
  contr/rep(2*apply(abs(contr),2,max),each=dim(contr)[1])
}

add_accumulators <- function(data,matchfun=NULL,simulate=FALSE, type = "RACE", Fcovariates=NULL) {
  if (!is_choice_accumulator_type(type)) return(data)
  if (!is.factor(data$R)) stop("data must have a factor R")
  factors <- names(data)[!names(data) %in% c("R","rt","trials",Fcovariates)]
  if (type == "RACE" || is_choice_only_model_type(type)) {
    nacc <- length(levels(data$R))
    datar <- cbind(do.call(rbind,lapply(1:nacc,function(x){data})),
                   lR=factor(rep(levels(data$R),each=dim(data)[1]),levels=levels(data$R)))
    datar <- datar[order(rep(1:dim(data)[1],nacc),datar$lR),]
    if (!is.null(matchfun)) {
      lM <- matchfun(datar)
      if (!is.factor(lM)){
        datar$lM <- factor(lM)
      } else{
        datar$lM <- factor(lM,levels=levels(lM))
      }
    }
    # Advantage NAFC
    nam <- unlist(lapply(strsplit(dimnames(datar)[[2]],"lS"),function(x)x[[1]]))
    islS <- nam ==""
    if (any(islS)) {
      if (sum(islS) != length(levels(data$R)))
        stop("The number of lS columns in the data must equal the length of Rlevels")
      lR <- unlist(lapply(strsplit(dimnames(datar)[[2]],"lS"),function(x){
        if (length(x)==2) x[[2]] else NULL}))
      if (!all(lR %in% levels(data$R)))
        stop("x  in lSx must be in Rlevels")
      if (any(names(datar=="lSmagnitude")))
        stop("Do not use lSmagnitude as a factor name")
      lSmagnitude <- as.character(datar$lR)
      for (i in levels(datar$lR)) {
        isin <- datar$lR==i
        lSmagnitude[isin] <- as.character(datar[isin,paste0("lS",i)])
      }
      factors <- factors[!(factors %in% dimnames(datar)[[2]][islS])]
      # datar <- datar[,!islS]
      datar$lSmagnitude <- as.numeric(lSmagnitude)
    }
  }
  row.names(datar) <- NULL
  if (is_choice_only_model_type(type) && !"rt" %in% names(datar)) {
    datar$rt <- NA_real_
  }
  if (simulate) {
    if(!'rt' %in% Fcovariates && !"rt" %in% names(datar)) {
      datar$rt <- NA
    }
  } else {
    R <- datar$R
    R[is.na(R)] <- levels(datar$lR)[1]

    datar$winner <- datar$lR==R
  }
  datar
}

compress_dadm <- function(da,designs,Fcov,Ffun)
  {
    nacc <- length(unique(da$lR))
    design_expands <- lapply(designs, function(x) attr(x, "expand"))
    cells_design <- do.call(paste, c(design_expands, list(sep = "+")))
    cells <- paste(cells_design, da$subjects, da$R, da$lR, da$rt, sep = "+")
    if (!is.null(Fcov)) {
      if (is.null(names(Fcov))) nFcov <- Fcov else nFcov <- names(Fcov)
      cov_cells <- do.call(paste, c(da[, nFcov, drop = FALSE], list(sep = "+")))
      cells <- paste(cells, cov_cells, sep = "+")
    }
    if (!is.null(Ffun))
      cells <- paste(cells, do.call(paste, c(da[, Ffun, drop = FALSE], list(sep = "+"))), sep = "+")

    if (nacc>1) cells <- paste0(rep(apply(matrix(cells,nrow=nacc),2,paste0,collapse="_"),
                                    each=nacc),rep(1:nacc,times=length(cells)/nacc),sep="_")

    contract <- !duplicated(cells)
    out <- da[contract,,drop=FALSE]
    attr(out,"contract") <- contract
    attr(out,"expand") <- as.integer(factor(cells,levels=unique(cells)))
    lR1 <- da$lR==levels(da$lR)[[1]]
    attr(out,"expand_winner") <- as.integer(factor(cells[lR1],levels=unique(cells[lR1])))
    attr(out,"s_expand") <- da$subjects
    attr(out,"designs") <- lapply(designs,function(x){
      attr(x,"expand") <- attr(x,"expand")[contract]; x})

    out
}

check_rt <- function(b,d,upper=TRUE)
  # Check bounds respected if present
{
  if (!all(sort(levels(d$subjects))==sort(names(b))))
    stop("Bound vector must have same names as subjects")
  d <- d[!is.na(d$rt),]
  d <- d[is.finite(d$rt),]
  bound <- d$subjects
  levels(bound) <- unlist(b)[levels(bound)]
  if (upper)
    ok <- all(d$rt < as.numeric(as.character(bound))) else
      ok <- all(d$rt > as.numeric(as.character(bound)))
  if (!all(ok)) stop("Bound not respected in data")
}

rt_check_function <- function(data){
  # Truncation
  if (!is.null(attr(data,"UT"))) {
    if (length(attr(data,"UT"))==1 && is.null(names(attr(data,"UT"))))
      attr(data,"UT") <- stats::setNames(rep(attr(data,"UT"),length(levels(data$subjects))),
                                         levels(data$subjects))
    check_rt(attr(data,"UT"),data)
  }
  if (!is.null(attr(data,"LT"))) {
    if (length(attr(data,"LT"))==1 && is.null(names(attr(data,"LT"))))
      attr(data,"LT") <- stats::setNames(rep(attr(data,"LT"),length(levels(data$subjects))),
                                         levels(data$subjects))
    if (any(attr(data,"LT")<0)) stop("Lower truncation cannot be negative")
    check_rt(attr(data,"LT"),data,upper=FALSE)
  }
  if (!is.null(attr(data,"UT")) & !is.null(attr(data,"LT"))) {
    DT <- attr(data,"UT") - attr(data,"LT")
    if (!is.null(DT) && any(DT<0)) stop("UT must be greater than LT")
  }

  # Censoring
  if (!is.null(attr(data,"UC"))) {
    if (length(attr(data,"UC"))==1 && is.null(names(attr(data,"UC"))))
      attr(data,"UC") <- stats::setNames(rep(attr(data,"UC"),length(levels(data$subjects))),
                                         levels(data$subjects))
    check_rt(attr(data,"UC"),data)
    if (!is.null(attr(data,"UT")) && attr(data,"UT") < attr(data,"UC"))
      stop("Upper censor must be less than upper truncation")
  }
  if (!is.null(attr(data,"LC"))) {
    if (length(attr(data,"LC"))==1 && is.null(names(attr(data,"LC"))))
      attr(data,"LC") <- stats::setNames(rep(attr(data,"LC"),length(levels(data$subjects))),
                                         levels(data$subjects))
    if (any(attr(data,"LC")<0)) stop("Lower censor cannot be negative")
    check_rt(attr(data,"LC"),data,upper=FALSE)
    if (!is.null(attr(data,"LT")) && attr(data,"LT") > attr(data,"LC"))
      stop("Lower censor must be greater than lower truncation")
  }
  if (any(data$rt[!is.na(data$rt)]==-Inf) & is.null(attr(data,"LC")))
    stop("Data must have an LC attribute if any rt = -Inf")
  if (any(data$rt[!is.na(data$rt)]==Inf) & is.null(attr(data,"UC")))
    stop("Data must have an UC attribute if any rt = Inf")
  if (!is.null(attr(data,"UC"))) check_rt(attr(data,"UC"),data)
  if (!is.null(attr(data,"LC"))) check_rt(attr(data,"LC"),data,upper=FALSE)
  if (!is.null(attr(data,"UC")) & !is.null(attr(data,"LC"))) {
    DC <- attr(data,"UC") - attr(data,"LC")
    if (!is.null(DC) && any(DC<0)) stop("UC must be greater than LC")
  }
}


uses_accumulator <- function(f) {
  grepl("\\b(lR|lM)\\b", paste(deparse(body(f)), collapse = " "), perl = TRUE)
}


design_model <- function(data,design,model=NULL,
                         add_acc=TRUE,rt_resolution=1/60,verbose=TRUE,
                         compress=TRUE,rt_check=TRUE, add_da = FALSE, all_cells_dm = FALSE,
                         compress_dms=TRUE)
{
  if (is.null(model)) {
    if (is.null(design$model))
      stop("Model must be supplied if it has not been added to design")
    model <- design$model
  }
  model_info <- model()
  if (is_choice_only_model_type(model_info)) rt_check <- FALSE
  if(grepl("MRI", model_type(model_info))){
    dadm <- data
    attr(dadm, "design_matrix") <- attr(design, "design_matrix")
    p_names <- names(model_info$p_types)
    attr(dadm,"p_names") <- p_names
    sampled_p_names <- p_names[!(p_names %in% names(design$constants))]
    attr(dadm,"sampled_p_names") <- sampled_p_names
    return(dadm)
  }
  if (any(names(model()$p_types) %in% names(data)))
    stop("Data cannot have columns with the same names as model parameters")
  if (!is.factor(data$subjects)) {
    data$subjects <- factor(data$subjects)
    warning("subjects column was converted to a factor")
  }

  if (!any(names(data)=="trials")) data$trials <- 1:dim(data)[1]
  if(rt_check){rt_check_function(data)}
  if (!add_acc) {
    da <- data
  } else {
    da <- model_expand_rows(
      data, model_info, design$matchfun, covariates = design$Fcovariates
    )
  }
  order_idx <- order(da$subjects)
  da <- da[order_idx,] # fixes different sort in add_accumulators depending on subject type

  if (!is.null(design$Ffunctions)) for (i in names(design$Ffunctions)) {
    if(i %in% names(da)) next  # SM don't overwrite existing columns
    newF <- stats::setNames(data.frame(design$Ffunctions[[i]](da)),i)
    da[,i] <- newF
  }

  if (is.null(model_info$p_types)) stop("p_types must be supplied")
  if (!all(unlist(lapply(design$Flist,class))=="formula"))
    stop("Flist must contain formulas")
  nams <- unlist(lapply(design$Flist,function(x)as.character(stats::terms(x)[[2]])))
  names(design$Flist) <- nams
  if (is.null(design$Clist)) design$Clist=list(stats::contr.treatment)
  if (!is.list(design$Clist)) stop("Clist must be a list")
  pnames <- names(model_info$p_types)

  if (!is.list(design$Clist[[1]])[1]){
    design$Clist <- stats::setNames(lapply(1:length(nams),
                                           function(x)design$Clist),nams)
  } else {
   missing_p_types <- nams[!(nams %in% names(design$Clist))]
   if (length(missing_p_types)>0) {
     nok <- length(design$Clist)
      for (i in 1:length(missing_p_types)) {
        design$Clist[[missing_p_types[i]]] <- list(stats::contr.treatment)
        names(design$Clist)[nok+i] <- missing_p_types[i]
      }
    }
  }
  for (i in nams) attr(design$Flist[[i]],"Clist") <- design$Clist[[i]]

  out <- mapply(
    function(form, p_name) {
      prepared_dm <- model_prepare_dm(model_info, p_name = p_name, form = form, da = da)
      make_dm(
        prepared_dm$form,
        da = prepared_dm$da,
        Fcovariates = design$Fcovariates,
        add_da = add_da,
        all_cells_dm = all_cells_dm,
        compress_dms = compress_dms
      )
    },
    design$Flist,
    names(design$Flist),
    SIMPLIFY = FALSE
  )
  names(out) <- names(design$Flist)
  if (!is.null(design$parameter_design)) {
    design$parameter_design <- parse_parameter_design(design$parameter_design)
    pd_dms <- expand_parameter_design(design$parameter_design, da, compress_dms = compress_dms)
    out <- c(out, pd_dms)
  }
  if (!is.null(rt_resolution) & !is.null(da$rt)) da$rt <- floor(da$rt/rt_resolution)*rt_resolution
  if (compress){
    compression_columns <- unique(c(
      names(design$Ffunctions),
      intersect(model_info$compression_columns, names(da))
    ))
    dadm <- compress_dadm(da, designs = out, Fcov = design$Fcovariates,
                          Ffun = compression_columns)
    # Change expansion names
    if(!is.null(dadm$lR)){
      attr(dadm,"expand") <- attr(dadm,"expand_winner")
      attr(dadm,"expand_winner") <- NULL
    }
  }  else {
    dadm <- da
    attr(dadm,"designs") <- out
    attr(dadm,"s_expand") <- da$subjects
    if(is.null(dadm$lR)){
      attr(dadm,"expand") <- seq_len(nrow(dadm))
    } else{
      attr(dadm,"expand") <- seq_len(nrow(dadm)/length(unique(dadm$lR)))
    }
  }

  #
  p_names_raw <- unlist(lapply(out, function(x) {
    ass <- attr(x, "assign")  # use assign to filter out factor columns
    dimnames(x)[[2]][!is.na(ass)] }), use.names = FALSE)

  # Duplicates are only allowed if they involve parameter_design columns
  is_pd <- vapply(out, function(x) isTRUE(attr(x, "parameter_design")), logical(1))
  regular_p_names <- unlist(lapply(out[!is_pd], function(x) {
    ass <- attr(x, "assign")  # use assign to filter out factor columns
    dimnames(x)[[2]][!is.na(ass)]}), use.names = FALSE)

  bad_dups <- regular_p_names[duplicated(regular_p_names)]
  if (length(bad_dups) > 0) {
    stop("Duplicated parameter names in design matrices: ",
         paste(bad_dups, collapse = ", "))
  }

  p_names <- unique(p_names_raw)
  sampled_p_names <- p_names[!(p_names %in% names(design$constants))]
  attr(dadm,"p_names") <- p_names
  attr(dadm,"sampled_p_names") <- sampled_p_names

  if(is.null(dadm$lR)){
    nunique <- dim(dadm)[1]
  } else{
    nunique <- dim(dadm)[1]/length(levels(dadm$lR))
  }
  if (verbose & compress) message("Likelihood speedup factor: ",
  round(dim(da)[1]/dim(dadm)[1],1)," (",nunique," unique trials)")

  attr(dadm,"model") <- model
  attr(dadm,"constants") <- design$constants
  attr(dadm,"ok_trials") <- if (!is.null(data$rt)) is.finite(data$rt) else rep(TRUE, nrow(data))
  attr(dadm,"s_data") <- data$subjects
  dadm
}



# Parse parameter_design: now only accepts weights matrix format
parse_parameter_design <- function(parameter_design) {
  if (!is.matrix(parameter_design$weights))
    stop("parameter_design must contain a 'weights' matrix")
  parameter_design
}


# Check and update formula list for parameter_design
check_parameter_design <- function(parameter_design, formula, constants = NULL) {
  if (is.null(parameter_design)) return(formula)

  weights     <- parameter_design$weights
  source_pars <- colnames(weights)
  target_pars <- rownames(weights)

  # --- 1. Error if any target parameter is in constants ----------------------
  if (!is.null(constants)) {
    bad_constants <- target_pars[target_pars %in% names(constants)]
    if (length(bad_constants) > 0)
      stop(paste0(
        "Parameter(s) ", paste(bad_constants, collapse = ", "),
        " appear in both `parameter_design` targets and `constants`. ",
        "parameter_design output parameters cannot be constants."
      ))
  }

  # --- 2. Extract current LHS terms from formula -----------------------------
  lhs_terms <- unlist(lapply(formula, function(x) as.character(stats::terms(x)[[2]])))

  # --- 3. Error if any target parameter appears as a formula LHS -------------
  bad_formula <- target_pars[target_pars %in% lhs_terms]
  if (length(bad_formula) > 0)
    stop(paste0(
      "Parameter(s) ", paste(bad_formula, collapse = ", "),
      " appear in both `parameter_design` targets and `formula`. ",
      "parameter_design output parameters should not have their own formula."
    ))

  # --- 4. Auto-add intercept formulas for source parameters not yet in formula
  missing_sources <- source_pars[!source_pars %in% lhs_terms]

  # Don't add intercept if source will already be generated as a column
  # of an existing formula (e.g. "B_lRd.alpha_errorFALSE" from "B_lRd.alpha")
  missing_sources <- missing_sources[!vapply(missing_sources, function(src) {
    any(vapply(lhs_terms, function(lhs) {
      startsWith(src, paste0(lhs, "_"))
    }, logical(1)))
  }, logical(1))]

  if (length(missing_sources) > 0) {
    message(paste0(
      "Intercept formula added for parameter_design source parameter(s): ",
      paste(missing_sources, collapse = ", ")
    ))
    new_formulas <- lapply(missing_sources, function(p) stats::as.formula(paste0(p, " ~ 1")))
    formula <- c(formula, new_formulas)
  }

  return(formula)
}


# Expand a parameter_design weights matrix into a named list of design matrices,
# one per output parameter (row of weights)
expand_parameter_design <- function(parameter_design, da, compress_dms = TRUE) {
  weights  <- parameter_design$weights
  n_trials <- nrow(da)
  out      <- list()

  for (par in rownames(weights)) {
    # Each output parameter gets a constant design matrix (one unique row)
    dm <- matrix(
      weights[par, ],
      nrow = 1L,
      ncol = ncol(weights),
      dimnames = list(NULL, colnames(weights))
    )

    if (compress_dms) {
      attr(dm, "expand")           <- rep(1L, n_trials)
      attr(dm, "parameter_design") <- TRUE
      attr(dm, "assign")           <- rep(0L, ncol(dm))
    } else {
      dm <- dm[rep(1L, n_trials), , drop = FALSE]
      attr(dm, "expand")           <- seq_len(n_trials)
      attr(dm, "parameter_design") <- TRUE
      attr(dm, "assign")           <- rep(0L, ncol(dm))
    }

    out[[par]] <- dm
  }

  return(out)
}




make_full_dm <- function(form, Clist, da) {
  if (is.null(Clist)) Clist <- attr(form, "Clist")
  parameter <- as.character(form[[2L]])
  if (!is.null(Clist[[parameter]])) {
    Clist <- utils::modifyList(Clist[names(Clist) != parameter], Clist[[parameter]])
  }
  variables <- all.vars(form[[3L]])
  contrasts <- list()
  for (name in intersect(variables, names(da))) {
    if (!is.factor(da[[name]])) next
    contrast <- Clist[[name]]
    if (is.null(contrast) && length(Clist) && is.null(names(Clist))) contrast <- Clist[[1L]]
    if (is.null(contrast)) next
    if (is.function(contrast)) contrast <- contrast(levels(da[[name]]))
    if (!is.null(rownames(contrast))) contrast <- contrast[levels(da[[name]]), , drop = FALSE]
    contrasts[[name]] <- contrast
  }
  out <- BYOM::design_matrix(form, da[, variables, drop = FALSE], contrasts)$matrix
  columns <- gsub("\\[(T\\.)?([^]]+)\\]", "\\2", colnames(out))
  colnames(out) <- if (ncol(out) == 1L) parameter else ifelse(
    columns == "(Intercept)", parameter, paste(parameter, columns, sep = "_"))
  attr(out, "assign") <- seq_len(ncol(out))
  out
}

make_dm <- function(form,da,Clist=NULL,Fcovariates=NULL, add_da = FALSE, all_cells_dm = FALSE, compress_dms=TRUE)
  # Makes a design matrix based on formula form from augmented data frame da
{

  compress_dm <- function(dm, da = NULL, all_cells_dm = FALSE) {
    # vectorized row key for dm
    dm_df  <- as.data.frame(dm, stringsAsFactors = FALSE)
    cells  <- do.call(paste, c(dm_df, sep = "_"))

    ass    <- attr(dm, "assign")
    contr  <- attr(dm, "contrasts")

    if (!is.null(da)) {
      da_df   <- as.data.frame(da, stringsAsFactors = FALSE)
      da_key  <- do.call(paste0, da_df)  # vectorized row key for da
      dups    <- duplicated(paste0(cells, da_key))
    } else {
      dups    <- duplicated(cells)
    }

    out_dm <- dm[!dups, , drop = FALSE]

    if (!is.null(da) && !all_cells_dm && nrow(da) != 0) {
      da_cols <- da[!dups, colnames(da) != "subjects", drop = FALSE]
      out <- cbind(da_cols, out_dm)
      # Prepend NA to assign for each prepended da column
      attr(out, "assign") <- c(rep(NA_integer_, ncol(da_cols)), ass)
    } else {
      out <- out_dm
      attr(out, "assign") <- ass
    }
    attr(out,"expand") <- as.integer(factor(cells,levels=unique(cells)))
    attr(out,"contrasts") <- contr
    out
  }
  out <- make_full_dm(form, Clist, da)
  if(!compress_dms) {
    return(out)
  }

  if(add_da){
    da <- da[,all.vars(form)[-1], drop = F]
    out <- compress_dm(out, da, all_cells_dm)
  } else{
    out <- compress_dm(out)
  }
  return(out)
}

# data generation

# Used in make_data and make_emc
add_trials <- function(dat)
  # Add trials column, 1:n for each subject
{
  n <- table(dat$subjects)
  if (!any(names(dat)=="trials")) dat <- cbind.data.frame(dat,trials=NA)
  for (i in names(n)) dat$trials[dat$subjects==i] <- 1:n[i]
  dat
}

dm_list <- function(dadm) {
  model <- attr(dadm, "model")()
  designs <- attr(dadm, "designs")
  subjects <- levels(droplevels(dadm$subjects))
  out <- setNames(vector("list", length(subjects)), subjects)
  for (subject in subjects) {
    rows <- dadm$subjects == subject
    data <- dadm[rows, , drop = FALSE]
    data$subjects <- droplevels(data$subjects)
    if (identical(model_type(model), "AccumulatR"))
      data <- .accumulatr_prepare_subject(data, model$spec, model$accumulatr_bridge)
    for (name in c("p_names", "sampled_p_names", "constants"))
      attr(data, name) <- attr(dadm, name)
    expansion <- attr(dadm, "expand")[attr(dadm, "s_data") == subject]
    attr(data, "expand") <- as.integer(expansion - min(expansion) + 1L)
    attr(data, "designs") <- lapply(designs, function(x) {
      expansion <- attr(x, "expand")
      if (is.null(expansion)) x <- x[rows, , drop = FALSE]
      else attr(x, "expand") <- expansion[rows]
      x
    })
    if (identical(model_type(model), "AccumulatR")) {
      context <- attr(data, "AccumulatR_bridge")
      context$trial_counts <- tabulate(attr(data, "expand"),
        nbins = nrow(data) / length(model$spec$prep$accumulators))
      attr(data, "AccumulatR_bridge") <- context
    }
    for (name in c("model", "contract", "expand_winner", "ok_trials", "s_data", "s_expand"))
      attr(data, name) <- NULL
    for (name in c("LT", "UT", "LC", "UC")) {
      bound <- attr(dadm, name)
      if (!is.null(bound)) attr(data, name) <- if (is.null(names(bound))) bound else bound[subject]
    }
    out[[subject]] <- data
  }
  out
}

#' Inspect a cognitive model's mapped parameter specification
#' @param x An emc.design object.
#' @param p_vector Named coefficients, or NULL to print design equations.
#' @param digits Decimal places for displayed mapped values.
#' @param remove_subjects Use the first participant in the design grid.
#' @param covariates Optional numerical covariate values for the grid.
#' @export
mapped_pars <- function(x, p_vector = NULL, digits = 3L,
                        remove_subjects = TRUE, covariates = NULL) {
  UseMethod("mapped_pars")
}

#' @rdname mapped_pars
#' @export
mapped_pars.emc.design <- function(x, p_vector = NULL, digits = 3L,
                                   remove_subjects = TRUE, covariates = NULL) {
  if (is.null(p_vector)) return(verbal_dm(x))
  if (remove_subjects) x$Ffactors$subjects <- x$Ffactors$subjects[1L]
  grid_design <- x
  grid_design$Ffunctions <- Filter(function(f) !uses_accumulator(f), grid_design$Ffunctions)
  grid <- minimal_design(grid_design, covariates, verbose = FALSE,
                         drop_R = FALSE, add_acc = FALSE, drop_subjects = FALSE)
  data <- design_model(grid, x, rt_check = FALSE, compress = FALSE, verbose = FALSE)
  metadata <- !names(data) %in% c("subjects", "trials", "R", "rt", "winner")
  model <- x$model()
  out <- cbind(data[, metadata, drop = FALSE],
               round(mapped_parameters(p_vector, data, model)[[1L]], digits))
  if (is_ordered_response_type(model))
    out <- out[data$lR != tail(levels(data$lR), 1L), , drop = FALSE]
  if (model$type == "DDM") out <- out[, !names(out) %in% c("lR", "lM"), drop = FALSE]
  if ("RACE" %in% names(out))
    out <- out[as.numeric(out$lR) <= as.numeric(as.character(out$RACE)), , drop = FALSE]
  out
}

#' Get Model Parameters from a Design
#'
#' Makes a vector with zeroes, with names and length corresponding to the
#' model parameters of the design.
#'
#' @param x an `emc.design` object made with `design()` or an `emc` object.
#' @param group_design an `emc.group_design` object made with `group_design()`
#' @param doMap logical. If `TRUE` will also include an attribute `map`
#' with the design matrices that perform the mapping back to the design
#' @param add_da Boolean. Whether to include the relevant data columns in the map attribute
#' @param all_cells_dm Boolean. Whether to include all levels of a factor in the mapping attribute,
#' even when one is dropped in the design
#' @param data A data frame to be included for accurate covariate mapping in summary.design
#'
#'
#' @return Named vector.
#' @examples
#' # First define a design
#' design_DDMaE <- design(data = forstmann,model=DDM,
#'                            formula =list(v~0+S,a~E, t0~1, s~1, Z~1, sv~1, SZ~1),
#'                            constants=c(s=log(1)))
#' # Then for this design get which cognitive model parameters are sampled:
#' sampled_pars(design_DDMaE)
#'
#' @export
sampled_pars <- function(x,group_design=NULL,doMap=FALSE, add_da = FALSE, all_cells_dm = FALSE, data = NULL)
{
  UseMethod("sampled_pars")
}

#' @rdname sampled_pars
#' @export
sampled_pars.emc.design <- function(x,group_design=NULL,doMap=FALSE, add_da = FALSE, all_cells_dm = FALSE, data = NULL) {
  if (grepl("MRI", x$model()$type)) {
    names <- setdiff(names(x$model()$p_types), names(x$constants))
    out <- setNames(numeric(length(names)), names)
  } else {
    x$Ffactors$subjects <- 1
    grid <- minimal_design(x, drop_subjects = FALSE, drop_R = FALSE,
                           verbose = FALSE, data = data, do_functions = FALSE)
    dadm <- design_model(grid, x, add_acc = FALSE, verbose = FALSE,
                        rt_check = FALSE, compress = FALSE, add_da = add_da,
                        all_cells_dm = all_cells_dm)
    names <- attr(dadm, "sampled_p_names")
    out <- setNames(numeric(length(names)), names)
    if (doMap) attr(out, "map") <- lapply(attr(dadm, "designs"), function(x) x[, , drop = FALSE])
  }
  if (!is.null(group_design)) {
    map <- attr(out, "map")
    names <- add_group_par_names(names(out), group_design)
    out <- setNames(numeric(length(names)), names)
    attr(out, "map") <- map
  }
  out
}

unique_rows_by_index <- function(df, columns) {
  # Keep only valid columns that are in the dataframe
  valid_columns <- intersect(columns, names(df))

  if (length(valid_columns) == 0) {
    # No valid columns to check uniqueness — return first row
    return(df[1, , drop = FALSE])
  }

  # Compute uniqueness based on valid columns
  unique_idx <- !duplicated(df[, valid_columns, drop = FALSE])

  # Return full rows from original dataframe
  df[unique_idx, , drop = FALSE]
}

#' Summary method for emc.design objects
#'
#' Prints a summary of the design object, including sampled parameters and design matrices.
#' For continuous covariates just prints one row, instead of all covariates.
#'
#' @param object An object of class `emc.design` containing the design to summarize
#' @param ... Additional arguments (not used)
#' @return Invisibly returns the design matrices
#' @export
summary.emc.design <- function(object, ...){
  p_vector <- sampled_pars(object, doMap = TRUE)
  cat("\n Sampled Parameters: \n")
  print(names(p_vector))
  cat("\n Design Matrices: \n")
  map_out <- sampled_pars(object,add_da = TRUE, doMap = TRUE, data = list(...)$data)
  print_map <-
  print(lapply(attr(map_out, "map"), unique_rows_by_index,
               c(names(object$Ffactors), names(object$Ffunctions), 'lM', 'lR')), row.names = FALSE)
  return(invisible(map_out))
}

#' @export
print.emc.design <- function(x, ...) {
  for (formula in x$Flist) cat(deparse(formula), "\n")
  invisible(x)
}

#' Plot method for emc.design objects
#'
#' Makes design illustration by plotting simulated data based on the design
#'
#' @param x An object of class `emc.design` containing the design to plot
#' @param p_vector A named vector of parameter values to use for data generation
#' @param data Optional data frame to overlay on the design plot. If NULL, data will be simulated.
#' @param factors Character vector. Factors to use for varying parameters in the plot
#' @param plot_factor Optional character. Make separate plots for each level of this factor
#' @param n_data_sim Integer. If data is NULL, number of simulated datasets to generate for the plot. Default is 10.
#' @param functions Optional named list of functions that create additional columns in the data
#' @param ... Additional arguments passed to `make_design_plot`
#' @return No return value, called for side effect of plotting
#' @export
plot.emc.design <- function(x, p_vector, data = NULL, factors = NULL, plot_factor = NULL, n_data_sim = 10,
                            functions = NULL, ...){
  x$Ffunctions <- c(x$Ffunctions, functions)
  # Get a mapped parameter for each cell of the design
  pars <- mapped_pars(x, p_vector)
  model <- x$model()
  if (!is.null(model$Ttransform)) {
    columns <- intersect(names(model$p_types), names(pars))
    native <- model$Ttransform(as.matrix(pars[, columns, drop = FALSE]), pars)
    pars <- cbind(pars[, !names(pars) %in% columns, drop = FALSE], native)
  }
  if(is.null(data)){
    data <- vector("list", n_data_sim)
    # If no data is supplied generate some data sets
    for(i in 1:n_data_sim){
      data[[i]] <- make_data(p_vector, design = x, n_trials = 50)
    } # and bind them back together
    data <- do.call(rbind, data)
  }
  data <- data[!is.na(data$rt) & !is.infinite(data$rt),]
  data <- design_model(data, x, compress = FALSE, rt_resolution = 1e-15)

  if(is.null(x$model()$c_name)) stop("Current design type not supported for plotting")
  # if(x$model()$c_name == "LNR") stop("LNR designs not supported for plotting")
  type <- ifelse(x$model()$c_name == "DDM", "DDM", ifelse(x$model()$c_name == "LNR", "LNR", "race"))
  within_noise <- ifelse(x$model()$c_name == "LBA", FALSE, TRUE)
  # Split only relevant for DDM
  dots <- add_defaults(list(...), split = "R", within_noise = within_noise, plot_legend = TRUE)
  if(type != "DDM"){
    dots$split = NULL
    data <- data[data$winner,]
  }
  do.call(make_design_plot, c(list(data = data, pars = pars, factors = factors, main = dots$main,
                   plot_factor = plot_factor,
                   type = type), fix_dots(dots, make_design_plot)))
}


get_designs_expanded <- function(dadm) {
  lapply(attr(dadm, "designs"), function(x) {
    expansion <- attr(x, "expand")
    if (is.null(expansion)) return(x)
    out <- x[expansion, , drop = FALSE]
    attr(out, "parameter_design") <- attr(x, "parameter_design")
    out
  })
}
