##################################################################
# Simulations
#
# Jun 2025
##################################################################

##################################################
# Setup
# set important code settings
##################################################

# local
codedir <- here::here()
# cloud
# codedir <- Sys.getenv("codedir")

# save out this run?
save.run <- FALSE

# the name of the parameters set (for saving out the run)
params.set <- "params1"

# the name of the risk function (for saving out the run)
risk.function.name <- "neyman"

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

source(paste0(codedir, "/R/sim_functions.R"))
source(paste0(codedir, "/R/sim_helpers.R"))
source(paste0(codedir, "/R/sim_helpers_risk.R"))
source(paste0(codedir, "/R/sim_plots.R"))
# sourceCpp(paste0(codedir, "/R/sim_helpers_risk.cpp"))

# set up unique file name
time.start <- Sys.time()
run <- format(time.start, format = '%Y%m%d_%H%M%S')

# create parameters folder
params.filedir <- paste0(codedir, "/out/", params.set, "/")
if (!dir.exists(params.filedir)) { dir.create(params.filedir) }

##################################################
# DGP parameters
##################################################

# seed
seed <- as.numeric(as.character(format(time.start, format = '%d%H%M%S')))

# number of simulations
n.sims <- 3

# number of active treatments
K <- 4
# total treatments = K + 1

# number of units in each arm
n.k <- 50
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

# true treatment effect
# tau <- mvrnorm(1, mu = c(rep(2, K)), Sigma = Sigma)
tau <- rep(2, K)

# Omega = covariance matrix of potential outcomes
# this should be diagonal
Omega <- diag(rep(1, K + 1))

##################################################
# Simulate and plot
##################################################

set.seed(seed)

exp.results <- run.experiment(N, mu0, tau, Omega, b1, n.sims,
                              riskFunction = calc.ney.risk,
                              print.progress = FALSE)


# calculate mean MSE trajectory across simulation runs
plot.data <- calc.mean.trajectory(exp.results)

# plot results
mse.path.plot <- gen.mse.path.plot(plot.data)
print(mse.path.plot)

#########################
# save everything
#########################

if (save.run)
{
  # save a copy of the run parameters
  params <- list(
    seed = seed,
    n.sims = n.sims,
    K = K,
    n.k = n.k,
    N = N,
    b1 = b1,
    mu0 = mu0,
    tau = tau,
    Omega = Omega,
    risk.function.name = risk.function.name
  )
  params.filename <- paste0("params_", run, ".rds")
  saveRDS(params, file = paste0(params.filedir, params.filename))
  sim.filename <- paste0("sim_", run, ".rds")
  saveRDS(exp.results, file = paste0(params.filedir, sim.filename))
  plot.filename <- paste0("plot_", run, ".png")
  ggsave(filename = paste0(params.filedir, plot.filename), mse.path.plot)
}


