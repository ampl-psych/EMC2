#' Print EMC2 build configuration
#'
#' Prints the compiler flags and options that were active when the package
#' was installed. Useful for debugging performance or numerical issues.
#'
#' @export
emc2_build_info <- function() invisible(.emc2_build_info())


# Used by the MRI plotting helpers; fitting itself runs in native BYOM.
auto_mclapply <- function(X, FUN, ..., mc.cores = 1L) {
  if (mc.cores == 1L || .Platform$OS.type == "windows") lapply(X, FUN, ...)
  else parallel::mclapply(X, FUN, ..., mc.cores = mc.cores)
}
