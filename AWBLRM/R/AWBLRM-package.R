#' The 'AWBLRM' package.
#'
#' @description Adaptive-weight Bayesian logistic regression model (AWBLRM) for dose
#' escalation with late-onset toxicity.
#'
#' @name AWBLRM-package
#' @aliases AWBLRM
#' @useDynLib AWBLRM, .registration = TRUE
#' @import methods
#' @import Rcpp
#' @importFrom rstan sampling extract
#' @importFrom RcppParallel RcppParallelLibs
#' @importFrom foreach foreach %dopar%
#' @importFrom doParallel registerDoParallel
#' @importFrom parallel makeCluster stopCluster detectCores
#' @importFrom DescTools Overlap
#' @importFrom doRNG %dorng%
#'
#' @references
#' Stan Development Team. RStan: the R interface to Stan. https://mc-stan.org
"_PACKAGE"
