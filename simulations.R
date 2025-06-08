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
save.run <- TRUE

# generate plot?
gen.plot <- FALSE

# the name of the parameters set (for saving out the run)
params.set <- "params_bigvar"

# Reference: list of risk functions
#   calc.stein.min.risk, calc.bock.risk,
#   calc.dimmery.risk, calc.neyman.risk
# Rccp options
#   calc_stein_min_risk, calc_bock_risk, calc_dimmery risk

# Reference: list of estimators
#   difference in means (dm), bock (bk),
#   stein min (sm), dimmery (di)

# Reference: assignment strategies
#   risk minimization (rm), complete randomization (cr)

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

# seed
seed <- as.numeric(as.character(format(time.start, format = '%d%H%M%S')))

# number of simulations
n.sims <- 2

# number of active treatments
K <- 3
# total treatments = K + 1

# number of units in each arm
n.k <- 100
# number of units in each simulation
N <- n.k * (K + 1)

# size of first batch
# for BANA: report results after first batch
# for risk minimization: start sequential after first batch
b1 <- K * 4

# mean of control group
mu0 <- 0

# Omega = covariance matrix of potential outcomes
# this should be diagonal
Omega <- diag(runif(K + 1, 50, 100))

# true treatment effect
# tau <- mvrnorm(1, mu = c(rep(2, K)), Sigma = Sigma)
tau <- eigen(Omega[-1, -1] + Omega[1, 1])$vectors[,K]

# ##################################################
# # Look at a single risk minimization strategy
# # Simulate and plot
# ##################################################
#
# set.seed(seed)
#
# # the name of the risk function (for saving out the run and for the plot)
# risk.function.name <- "stein.min"
# riskFunction <- calc_stein_min_risk
#
# exp.results <- run.experiment(N, mu0, tau, Omega, b1, n.sims,
#                               riskFunction = riskFunction,
#                               print.progress = FALSE)
#
# exp.results <- exp.results %>%
#   add_column(risk = risk.function.name, .before = "sim.id")
#
# # calculate mean MSE trajectory across simulation runs
# plot.data <- calc.mean.trajectory(exp.results)
#
# # plot results
# mse.path.plot <- gen.mse.path.plot(plot.data, linetype.variable = "assignment")
# print(mse.path.plot)
#
# #########################
# # save everything
# #########################
#
# if (save.run)
# {
#   # save a copy of the run parameters
#   params <- list(
#     seed = seed,
#     n.sims = n.sims,
#     K = K,
#     n.k = n.k,
#     N = N,
#     b1 = b1,
#     mu0 = mu0,
#     tau = tau,
#     Omega = Omega,
#     risk.function.name = risk.function.name
#   )
#   params.filename <- paste0("params_", run, ".rds")
#   saveRDS(params, file = paste0(params.filedir, params.filename))
#   sim.filename <- paste0("sim_", run, ".rds")
#   saveRDS(exp.results, file = paste0(params.filedir, sim.filename))
#   plot.filename <- paste0("plot_", run, ".png")
#   ggsave(filename = paste0(params.filedir, plot.filename), mse.path.plot)
# }


##################################################
# Compare two different risk minimization strategies
# Simulate and plot
##################################################

set.seed(seed)

# strategy one: pick risk function
riskFunction1 <- calc_stein_min_risk
risk.function.name1 <- "stein.min"

# strategy two: pick risk function
riskFunction2 <- calc.neyman.risk
risk.function.name2 <- "neyman"

exp.results1 <- run.experiment(
  N, mu0, tau, Omega, b1, n.sims,
  riskFunction = riskFunction1,
  print.progress = FALSE)

exp.results1 <- exp.results1 %>%
  add_column(risk = risk.function.name1, .before = "sim.id")

exp.results2 <- run.experiment(
  N, mu0, tau, Omega, b1, n.sims,
  riskFunction = riskFunction2,
  print.progress = FALSE)

exp.results2 <- exp.results2 %>%
  add_column(risk = risk.function.name2, .before = "sim.id")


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
    risk.function.name1 = risk.function.name1,
    risk.function.name2 = risk.function.name2
  )
  params.filename <- paste0("params_", run, ".rds")
  saveRDS(params, file = paste0(params.filedir, params.filename))
  sim1.filename <- paste0("sim1_", run, ".rds")
  saveRDS(exp.results1, file = paste0(params.filedir, sim.filename))
  sim2.filename <- paste0("sim2_", run, ".rds")
  saveRDS(exp.results2, file = paste0(params.filedir, sim.filename))
}


if (gen.plot)
{
  # estimator1 <- "sm"
  # assignment1 <- "rm"
  #
  # estimator2 <- "dm"
  # assignment2 <- "rm"
  #
  # plot.filename <- paste0("plot_", run, ".png")
  # ggsave(filename = paste0(params.filedir, plot.filename), mse.path.plot)

  # # calculate mean MSE trajectory across simulation runs
  # exp.mean.trajectories1 <- calc.mean.trajectory(exp.results1)
  # exp.mean.trajectories2 <- calc.mean.trajectory(exp.results2)
  #
  # # construct column names to select based
  # # on selected estimators and assignment
  # mse.col1 <- paste("mse", estimator1, assignment1, "mean", sep = ".")
  # mse.col2 <- paste("mse", estimator2, assignment2, "mean", sep = ".")
  #
  # plot.data <- bind_rows(exp.mean.trajectories1, exp.mean.trajectories2) %>%
  #   dplyr::select(all_of(c("id", "risk", mse.col1, mse.col2)))
  #
  # # plot results
  # mse.path.compare.plot <- gen.mse.path.plot(plot.data, linetype.variable = "risk")
  # print(mse.path.compare.plot)
}


