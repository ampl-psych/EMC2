# Rscript examples/byom_integration.R [output-directory]
library(EMC2)
output <- commandArgs(TRUE)
output <- if(length(output)) output[1L] else 'build/integration'
dir.create(output, recursive=TRUE, showWarnings=FALSE)
data <- forstmann[forstmann$subjects %in% levels(forstmann$subjects)[1:3], ]
data <- do.call(rbind,lapply(split(data,data$subjects,drop=TRUE),head,24))
data$subjects <- droplevels(data$subjects)
spec <- AccumulatR::race_spec() |>
  AccumulatR::add_accumulator('left','lognormal') |>
  AccumulatR::add_accumulator('right','lognormal') |>
  AccumulatR::add_outcome('left','left') |>
  AccumulatR::add_outcome('right','right') |>
  AccumulatR::finalize_model()
models <- list(DDM=DDM,LNR=AccumulatR_model(spec))
formulas <- list(DDM=list(v~S,a~E,t0~1),LNR=list(m~lM,s~1,t0~1))
results <- list()
for(name in names(models)) {
  design <- design(data=data,model=models[[name]],formula=formulas[[name]],
    matchfun=if(name=='LNR') function(d) d$S==d$lR else NULL,report_p_vector=FALSE)
  mean <- sampled_pars(design)
  mean[] <- 0
  mean['t0'] <- log(.15)
  if(name=='LNR') { mean[startsWith(names(mean),'m')] <- -1; mean['s'] <- log(.3) }
  model <- make_emc(data,design,prior=prior(design,mean=mean,covariance=.3,scale=.15),chains=4)
  path <- file.path(output,paste0(name,'.byom'))
  started <- proc.time()[3]
  fit <- fit(model,iterations=4096,warmup=384,seed=729,checkpoint=path,progress=FALSE)
  elapsed <- proc.time()[3]-started
  diagnostics <- BYOM::diagnostics(fit$fit)
  print(name)
  print(lapply(diagnostics,function(d) c(max_rhat=max(d$rhat),min_ess=min(d$bulk_ess))))
  print(fit$fit$cost)
  saveRDS(fit,file.path(output,paste0(name,'.rds')))
  results[[name]] <- list(diagnostics=diagnostics,cost=fit$fit$cost,elapsed=elapsed)
  saveRDS(results,file.path(output,'results.rds'))
}
