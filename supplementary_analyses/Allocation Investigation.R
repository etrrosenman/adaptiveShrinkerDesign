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

# control parameters
sampleSize <- 1000
K <- 8 # number of active treatments

# potential outcome means and variances
V <- runif(K + 1, 200, 500)
mu <- runif(K + 1, -1, 1)

#######################################
##         Neyman allocation         ##
#######################################

# fit the neyman allocation
neyman <- sampleSize * c(sqrt(K * V[1]), sqrt(V[-1]))/
  (sqrt(K * V[1]) + sum(sqrt(V[-1])))
neyman <- round_preserve_sum(neyman)

# obtain the neyman allocation sigma
sigma.ney <- diag(V[-1]/neyman[-1]) + V[1]/neyman[1]

# obtain the neyman allocation lambda and ptilde
lambda <- (sqrt(K*V[1]) + sum(sqrt(V[-1])))^2/sampleSize^2
(ptilde <- sum(diag(sigma.ney))/max(eigen(sigma.ney)$values))

#############################################
##        solve optimal allocations        ##
#############################################

# solve for bock allocation
bock <- greedy_swap_opt(
  neyman,
  risk_fn = function(n) calc.risk.wrapper(n, mu, V, calc_bock_risk),
  verbose = FALSE
)

# solve for stein min allocation
stein.min <- greedy_swap_opt(
  neyman,
  risk_fn = function(n) calc.risk.wrapper(n, mu, V, calc_stein_min_risk),
  verbose = FALSE
)


# solve for dimmery allocation
dimmery <- greedy_swap_opt(
  neyman,
  risk_fn = function(n) calc.risk.wrapper(n, mu, V, calc_dimmery_risk),
  verbose = FALSE
)


# put everything together
allocs <- cbind(neyman, 
                bock = bock$optimum, 
                stein.min = stein.min$optimum,
                dimmery = dimmery$optimum)
barplot(t(allocs), beside = TRUE, legend = TRUE, 
        names.arg = 0:K)


cbind(
  neyman = 
    c(neyman = mean(diag(sigma.ney)),
      bock = calc.risk.wrapper(neyman, mu, V, calc_bock_risk),
      sure.min = calc.risk.wrapper(neyman, mu, V, calc_stein_min_risk),
      dimmery = calc.risk.wrapper(neyman, mu, V, calc_dimmery_risk)),
  optimum = 
    c(NA,
      calc.risk.wrapper(bock$optimum, mu, V, calc_bock_risk),
      calc.risk.wrapper(stein.min$optimum, mu, V, calc_stein_min_risk),
      calc.risk.wrapper(dimmery$optimum, mu, V, calc_dimmery_risk))
)

# time the computations
microbenchmark::microbenchmark({
  calc.risk.wrapper(neyman, mu, V, calc_bock_risk)
}, times = 1e4)

microbenchmark::microbenchmark({
  calc.risk.wrapper(neyman, mu, V, calc_stein_min_risk)
}, times = 1e4)

microbenchmark::microbenchmark({
  calc.risk.wrapper(neyman, mu, V, calc_dimmery_risk)
}, times = 1e4)

