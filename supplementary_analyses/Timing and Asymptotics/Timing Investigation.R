rm(list = ls())

# load the relevant libraries and functions
library(expm)
library(microbenchmark)
Rcpp::sourceCpp("~/Documents/GitHub/adaptiveShrinkerDesign/R/sim_helpers_risk.cpp")
source("~/Documents/GitHub/adaptiveShrinkerDesign/R/sim_helpers_risk.R")
source("~/Documents/GitHub/adaptiveShrinkerDesign/R/sim_helpers.R")

#######################################
##             constants             ##
#######################################

set.seed(2026)

# sample sizes
KVals <- c(4, 6, 8, 12, 16)
sampleSize <- 1000

#################################################
##      iterate through different options      ##
#################################################

res <- sapply(KVals, FUN = function(K) {
  
  print(K)
  
  # sample the potential outcome means and variances
  V <- runif(K + 1, 200, 500)
  mu <- runif(K + 1, -1, 1)
  
  # fit the neyman allocation
  neyman <- sampleSize * c(sqrt(K * V[1]), sqrt(V[-1]))/
    (sqrt(K * V[1]) + sum(sqrt(V[-1])))
  neyman <- round_preserve_sum(neyman)
  
  # time the computations
  c(bock = mean(
      microbenchmark::microbenchmark({
        calc.risk.wrapper(neyman, mu, V, calc_bock_risk)
      }, times = 5e3)$time),
    sure_min = mean(
      microbenchmark::microbenchmark({
        calc.risk.wrapper(neyman, mu, V, calc_stein_min_risk)
      }, times = 5e3)$time),
    dimmery = mean(
      microbenchmark::microbenchmark({
        calc.risk.wrapper(neyman, mu, V, calc_dimmery_risk)
      }, times = 5e3)$time)
  )/1e6
  
})

colnames(res) <- KVals
t(res)
