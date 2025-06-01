##################################################################
# Simulations
#
# Apr 2025
##################################################################

##################################################
# Setup
# set important code settings
##################################################

# local
codedir <- here::here()
# cloud
# codedir <- Sys.getenv("codedir")

# the name of the parameters set
params.set <- "params1"

# the name of the risk function
risk.function.name <- "stein_min"

##################################################
# Setup
# libraries, functions, files
##################################################

# install.packages(c("here", "MASS", "patchwork",
# "purrr", "tidyverse", "expm"))
# install.packages(c("Rcpp", "RcppArmadillo",
# "RcppEigen", "RcppNumerical", "BH"))

library(here)
library(MASS)
library(patchwork)
library(purrr)
library(tidyverse)
library(Rcpp)
library(expm)
library(furrr)

source(paste0(codedir, "/R/sim_functions.R"))
source(paste0(codedir, "/R/sim_helpers.R"))
source(paste0(codedir, "/R/sim_helpers_risk.R"))
source(paste0(codedir, "/R/sim_plots.R"))
sourceCpp(paste0(codedir, "/R/sim_helpers_risk.cpp"))

# set up unique file name
time.start <- Sys.time()
run <- format(time.start, format = '%Y%m%d_%H%M%S')

# create parameters folder
params.filedir <- paste0(codedir, "/out/", params.set, "/")
if (!dir.exists(params.filedir)) { dir.create(params.filedir) }

##################################################
# DGP parameters
##################################################

# set.seed(022831)

# number of simulations
n.sims <- 1000

# number of active treatments
K <- 5
# total treatments = K + 1

# number of units in each arm
n.k <- 200

# number of units in each simulation
N <- n.k * (K + 1)

# size of first batch
# for BANA: report results after first batch
# for risk minimization: start sequential after first batch
b1 <- K * 4

# mean of control group
mu0 <- 0

# Sigma = covariance of true treatment effects
# Sigma <- gen.Sigma(K)

# Omega = covariance matrix of potential outcomes
# this should be diagonal
Omega <- diag(runif(K + 1, 0, 100)) #diag(rep(100, K + 1))

# true treatment effect
# tau <- mvrnorm(1, mu = c(rep(2, K)), Sigma = Sigma)
tau <- eigen(Omega[-1, -1] + Omega[1, 1])$vectors[,K]
  #c(0, 0, 0.5, 0.5, 1, 1, 2)#rep(1, K)

##################################################
# Simulate and plot
##################################################

exp.results <- run.experiment(N, mu0, tau, Omega, b1, n.sims,
                              riskFunction = calc_stein_min_risk_optimized_cpp,
                              print.progress = FALSE)

# calculate mean MSE trajectory across simulation runs
plot.data <- calc.mean.trajectory(exp.results)

# plot results
mse.path.plot <- gen.mse.path.plot(plot.data)

gen.mse.path.plot(plot.data[,], log = TRUE)
gen.mse.path.plot(plot.data[,!grepl('bk|di', names(plot.data))], log = TRUE)
# print(mse.path.plot)

#########################
# save everything
#########################

# save a copy of the run parameters
params <- list(
  n.sims = n.sims,
  K = K,
  n.k = n.k,
  N = N,
  b1 = b1,
  mu0 = mu0,
  tau = tau,
  Omega = Omega,
  tau = rep(2, K),
  risk.function.name = risk.function.name
)
params.filename <- paste0("params_", run, ".rds")
saveRDS(params, file = paste0(params.filedir, params.filename))
sim.filename <- paste0("sim_", run, ".rds")
saveRDS(exp.results, file = paste0(params.filedir, sim.filename))
plot.filename <- paste0("plot_", run, ".png")
ggsave(filename = paste0(params.filedir, plot.filename), mse.path.plot)

