#' The 'soccerstan' package.
#'
#' @description
#' This package provides a framework for fitting Bayesian mixed models applied to soccer data.
#'
#' @docType _PACKAGE
#' @name soccerstan-package
#' @aliases soccerstan
#' @useDynLib soccerstan, .registration = TRUE
#' @import methods
#' @import Rcpp
#' @importFrom rstan sampling
#' @importFrom rstantools rstan_config
#' @importFrom RcppParallel RcppParallelLibs
#'
#' @references
#' An introduction to categorical data analysis / Alan Agresti. Third edition. | Hoboken, NJ : John Wiley & Sons, 2019.
#'
#' Gianluca Baio & Marta Blangiardo (2010). Bayesian hierarchical model for the prediction of football results, Journal of Applied Statistics, 37:2, 253-264, DOI: 10.1080/02664760802684177
#'
#'Karlis, D., & Ioannis Ntzoufras. (2003). Analysis of Sports Data by Using Bivariate Poisson Models. Journal of the Royal Statistical Society. Series D (The Statistician), 52(3), 381–393. http://www.jstor.org/stable/4128211
#'
#'Stan Development Team (NA). RStan: the R interface to Stan. R package version 2.32.6. https://mc-stan.org
#'
NULL
