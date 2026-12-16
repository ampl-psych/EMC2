#' The Circular Diffusion Model (CDM)
#'
#' Model file to estimate the Circular Diffusion Model (CDM) in EMC2.
#'
#' @details
#' Parameters and defaults are on the transformed scale.
#' All parameters not specified in the `formula` of `design()` are
#' assumed constant with the defaults in `p_types`.
#'
#' | Parameter | Transform | Natural scale | Default   | Interpretation |
#' |-----------|-----------|---------------|-----------|----------------|
#' | v         | log       | [0, Inf)      | log(1)    | Drift magnitude |
#' | theta     | pnorm     | [0, 1)        | qnorm(.5) | Drift direction, mapped to -pi, pi |
#' | a         | log       | [0, Inf)      | log(1)    | Boundary radius |
#' | t0        | log       | [0, Inf)      | log(0)    | Non-decision time |
#' | s         | log       | [0, Inf)      | log(1)    | Diffusion scale |
#' | sv        | log       | [0, Inf)      | log(0)    | Drift SD across trials |
#'
#'
#' @return A model list with all the necessary functions for EMC2 to sample.
#' @export
CDM <- function(){
  list(
    type = "CDM",
    c_name = "CDM",
    p_types = c(
      "v"     = log(1),
      "theta" = qnorm(0.5),
      "a"    = log(1),
      "t0"  = log(0),
      "s"= log(1),
      "sv"   = log(0)
    ),
    transform = list(func = c(v = "exp", theta = "pnorm",
                              a = "exp", t0 = "exp", s = "exp", sv = "exp")),
    bound = list(
      minmax = cbind(
        v     = c(0, 10),
        theta = c(1e-4, 1-1e-4),
        a    = c(1e-4, 7),
        t0  = c(0.05, Inf),
        s= c(1e-4, Inf),
        sv   = c(0, 2)
      ),
      exception = c(sv = 0, t0 = 0)
    ),
    Ttransform = function(pars, dadm) { pars },
    # Random function: directly call rCDM with per-trial parameters
    rfun = function(data = NULL, pars) rCDM(pars, attr(pars, "ok"))
  )
}

#' The Spherical Diffusion Model (SDM)
#'
#' Model file to estimate the Spherical Diffusion Model (SDM) in EMC2.
#'
#' @details
#' Parameters and defaults are on the transformed scale.
#' All parameters not specified in the `formula` of `design()` are
#' assumed constant with the defaults in `p_types`.
#'
#' | Parameter | Transform | Natural scale | Default   | Interpretation |
#' |-----------|-----------|---------------|-----------|----------------|
#' | v         | log       | [0, Inf)      | log(1)    | Drift magnitude |
#' | theta1    | pnorm     | [0, 1)        | qnorm(.5) | Drift polar angle, mapped to 0..pi |
#' | theta2    | pnorm     | [0, 1)        | qnorm(.5) | Drift azimuth angle, mapped to -pi..pi |
#' | a         | log       | [0, Inf)      | log(1)    | Boundary radius |
#' | t0        | log       | [0, Inf)      | log(0)    | Non-decision time |
#' | s         | log       | [0, Inf)      | log(1)    | Diffusion scale |
#' | sv        | log       | [0, Inf)      | log(0)    | Drift SD across trials |
#'
#' The response variables are `rt`, `R`, and `R2`.
#' This implementation assumes fixed boundaries (no decay/collapsing boundary parameter).
#'
#' @return A model list with all the necessary functions for EMC2 to sample.
#' @export
SDM <- function() {
  list(
    type = "CDM",
    c_name = "CDM",
    p_types = c(
      "v" = log(1),
      "theta1" = qnorm(0.5),
      "theta2" = qnorm(0.5),
      "a" = log(1),
      "t0" = log(0),
      "s" = log(1),
      "sv" = log(0)
    ),
    transform = list(func = c(
      v = "exp",
      theta1 = "pnorm",
      theta2 = "pnorm",
      a = "exp",
      t0 = "exp",
      s = "exp",
      sv = "exp"
    )),
    bound = list(
      minmax = cbind(
        v = c(0, 10),
        theta1 = c(1e-4, 1 - 1e-4),
        theta2 = c(1e-4, 1 - 1e-4),
        a = c(1e-4, 7),
        t0 = c(0.05, Inf),
        s = c(1e-4, Inf),
        sv = c(0, 2)
      ),
      exception = c(sv = 0, t0 = 0)
    ),
    Ttransform = function(pars, dadm) { pars },
    rfun = function(data = NULL, pars) rSDM(pars, attr(pars, "ok"))
  )
}

#' The Hyper-Spherical Diffusion Model (HSDM)
#'
#' Model file to estimate the Hyper-Spherical Diffusion Model (HSDM) in EMC2.
#'
#' @details
#' Parameters and defaults are on the transformed scale.
#' All parameters not specified in the `formula` of `design()` are
#' assumed constant with the defaults in `p_types`.
#'
#' | Parameter | Transform | Natural scale | Default   | Interpretation |
#' |-----------|-----------|---------------|-----------|----------------|
#' | v         | log       | [0, Inf)      | log(1)    | Drift magnitude |
#' | theta1    | pnorm     | [0, 1)        | qnorm(.5) | Drift angle, mapped to 0..pi |
#' | theta2    | pnorm     | [0, 1)        | qnorm(.5) | Drift angle, mapped to 0..pi |
#' | theta3    | pnorm     | [0, 1)        | qnorm(.5) | Drift angle, mapped to -pi..pi |
#' | a         | log       | [0, Inf)      | log(1)    | Boundary radius |
#' | t0        | log       | [0, Inf)      | log(0)    | Non-decision time |
#' | s         | log       | [0, Inf)      | log(1)    | Diffusion scale |
#' | sv        | log       | [0, Inf)      | log(0)    | Drift SD across trials |
#'
#' The response variables are `rt`, `R`, `R2`, and `R3`.
#' This implementation assumes fixed boundaries (no decay/collapsing boundary parameter).
#'
#' @return A model list with all the necessary functions for EMC2 to sample.
#' @export
HSDM <- function() {
  list(
    type = "CDM",
    c_name = "CDM",
    p_types = c(
      "v" = log(1),
      "theta1" = qnorm(0.5),
      "theta2" = qnorm(0.5),
      "theta3" = qnorm(0.5),
      "a" = log(1),
      "t0" = log(0),
      "s" = log(1),
      "sv" = log(0)
    ),
    transform = list(func = c(
      v = "exp",
      theta1 = "pnorm",
      theta2 = "pnorm",
      theta3 = "pnorm",
      a = "exp",
      t0 = "exp",
      s = "exp",
      sv = "exp"
    )),
    bound = list(
      minmax = cbind(
        v = c(0, 10),
        theta1 = c(1e-4, 1 - 1e-4),
        theta2 = c(1e-4, 1 - 1e-4),
        theta3 = c(1e-4, 1 - 1e-4),
        a = c(1e-4, 7),
        t0 = c(0.05, Inf),
        s = c(1e-4, Inf),
        sv = c(0, 2)
      ),
      exception = c(sv = 0, t0 = 0)
    ),
    Ttransform = function(pars, dadm) { pars },
    rfun = function(data = NULL, pars) rHSDM(pars, attr(pars, "ok"))
  )
}

#' The Projected Spherical Diffusion Model (PSDM)
#'
#' Model file to estimate the Projected Spherical Diffusion Model (PSDM) in EMC2.
#'
#' @details
#' Parameters and defaults are on the transformed scale.
#' All parameters not specified in the `formula` of `design()` are
#' assumed constant with the defaults in `p_types`.
#'
#' | Parameter | Transform | Natural scale | Default   | Interpretation |
#' |-----------|-----------|---------------|-----------|----------------|
#' | v         | log       | [0, Inf)      | log(1)    | Drift magnitude |
#' | theta     | pnorm     | [0, 1)        | qnorm(.5) | Drift polar angle, mapped to 0..pi |
#' | a         | log       | [0, Inf)      | log(1)    | Boundary radius |
#' | t0        | log       | [0, Inf)      | log(0)    | Non-decision time |
#' | s         | log       | [0, Inf)      | log(1)    | Diffusion scale |
#' | sv        | log       | [0, Inf)      | log(0)    | Drift SD across trials |
#'
#' The response variables are `rt` and `R`.
#' This implementation assumes fixed boundaries (no decay/collapsing boundary parameter).
#'
#' @return A model list with all the necessary functions for EMC2 to sample.
#' @export
PSDM <- function() {
  list(
    type = "CDM",
    c_name = "PSDM",
    p_types = c(
      "v" = log(1),
      "theta" = qnorm(0.5),
      "a" = log(1),
      "t0" = log(0),
      "s" = log(1),
      "sv" = log(0)
    ),
    transform = list(func = c(
      v = "exp",
      theta = "pnorm",
      a = "exp",
      t0 = "exp",
      s = "exp",
      sv = "exp"
    )),
    bound = list(
      minmax = cbind(
        v = c(0, 10),
        theta = c(1e-4, 1 - 1e-4),
        a = c(1e-4, 7),
        t0 = c(0.05, Inf),
        s = c(1e-4, Inf),
        sv = c(0, 2)
      ),
      exception = c(sv = 0, t0 = 0)
    ),
    Ttransform = function(pars, dadm) { pars },
    rfun = function(data = NULL, pars) rPSDM(pars, attr(pars, "ok"))
  )
}

#' The Projected Hyper-Spherical Diffusion Model (PHSDM)
#'
#' Model file to estimate the Projected Hyper-Spherical Diffusion Model (PHSDM) in EMC2.
#'
#' @details
#' Parameters and defaults are on the transformed scale.
#' All parameters not specified in the `formula` of `design()` are
#' assumed constant with the defaults in `p_types`.
#'
#' | Parameter | Transform | Natural scale | Default   | Interpretation |
#' |-----------|-----------|---------------|-----------|----------------|
#' | v         | log       | [0, Inf)      | log(1)    | Drift magnitude |
#' | theta1    | pnorm     | [0, 1)        | qnorm(.5) | Drift angle, mapped to 0..pi |
#' | theta2    | pnorm     | [0, 1)        | qnorm(.5) | Drift angle, mapped to 0..pi |
#' | a         | log       | [0, Inf)      | log(1)    | Boundary radius |
#' | t0        | log       | [0, Inf)      | log(0)    | Non-decision time |
#' | s         | log       | [0, Inf)      | log(1)    | Diffusion scale |
#' | sv        | log       | [0, Inf)      | log(0)    | Drift SD across trials |
#'
#' The response variables are `rt`, `R`, and `R2`.
#' This implementation assumes fixed boundaries (no decay/collapsing boundary parameter).
#'
#' @return A model list with all the necessary functions for EMC2 to sample.
#' @export
PHSDM <- function() {
  list(
    type = "CDM",
    c_name = "PHSDM",
    p_types = c(
      "v" = log(1),
      "theta1" = qnorm(0.5),
      "theta2" = qnorm(0.5),
      "a" = log(1),
      "t0" = log(0),
      "s" = log(1),
      "sv" = log(0)
    ),
    transform = list(func = c(
      v = "exp",
      theta1 = "pnorm",
      theta2 = "pnorm",
      a = "exp",
      t0 = "exp",
      s = "exp",
      sv = "exp"
    )),
    bound = list(
      minmax = cbind(
        v = c(0, 10),
        theta1 = c(1e-4, 1 - 1e-4),
        theta2 = c(1e-4, 1 - 1e-4),
        a = c(1e-4, 7),
        t0 = c(0.05, Inf),
        s = c(1e-4, Inf),
        sv = c(0, 2)
      ),
      exception = c(sv = 0, t0 = 0)
    ),
    Ttransform = function(pars, dadm) { pars },
    rfun = function(data = NULL, pars) rPHSDM(pars, attr(pars, "ok"))
  )
}
