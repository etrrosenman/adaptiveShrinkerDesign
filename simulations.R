##################################################################
# Simulations
#
# Jun 2025
##################################################################

##################################################
# Setup
# libraries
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

# local
codedir <- here::here()
# cloud
# codedir <- Sys.getenv("codedir")

##################################################
# Setup
# functions, files
##################################################

source(paste0(codedir, "/R/sim_functions.R"))
source(paste0(codedir, "/R/sim_helpers.R"))
source(paste0(codedir, "/R/sim_helpers_risk.R"))
source(paste0(codedir, "/R/sim_plots.R"))
sourceCpp(paste0(codedir, "/R/sim_helpers_risk.cpp"))

# set up unique run name for file names
time.start <- Sys.time()
run <- format(time.start, format = '%Y%m%d_%H%M%S')

##################################################
# Setup
# choose important code settings
##################################################

# save out this run?
save.run <- TRUE

# generate plot?
gen.plot <- TRUE

# whether to compare multiple strategies
compare.strategies <- TRUE

### strategies
# the actual risk function (see below for options)
riskFunctions <- list(calc_stein_min_risk, calc.neyman.risk, "cr")
# the name of the risk function (for saving out the run and for the plot)
risk.function.names <- list("stein.min", "neyman", "cr")

# IF comparing strategies,
# for simplicity, only pick 2 estimators
# see below for options
estimators <- c("sm", "dm")

# the name of the parameters set (for saving out the run)
params.set <- "test"

# Reference: list of risk functions
#   calc.stein.min.risk, calc.bock.risk,
#   calc.dimmery.risk, calc.neyman.risk
#   "cr" for complete randomization
# Rccp options
#   calc_stein_min_risk, calc_bock_risk, calc_dimmery risk

# Reference: list of estimators
#   difference in means (dm), bock (bk),
#   stein min (sm), dimmery (di)

##################################################
# DGP parameters
##################################################

# create parameters folder
params.filedir <- paste0(codedir, "/out/", params.set, "/")
if (!dir.exists(params.filedir)) { dir.create(params.filedir) }

# seed
seed <- as.numeric(as.character(format(time.start, format = '%d%H%M%S')))

# number of simulations
n.sims <- 2

# number of active treatments
K <- 6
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

##################################################
# Simulate
##################################################

# set seed
set.seed(seed)

all.results <- list()

for (i in 1:length(riskFunctions))
{
  # run experiment
  exp.results <- run.experiment(N, mu0, tau, Omega, b1, n.sims,
                                riskFunction = riskFunctions[[i]],
                                print.progress = FALSE)

  exp.results <- exp.results %>%
    add_column(risk = risk.function.names[[i]], .before = "sim.id")

  all.results[[i]] <- exp.results
}

##################################################
# Plot
##################################################

if (gen.plot)
{
  if (!compare.strategies)
  {
    # calculate mean MSE trajectory across simulation runs
    plot.data.wide <- calc.mean.trajectory(all.results[[1]])

    # convert to long for plotting
    plot.data.long <- gen.plot.data.long(plot.data.wide)

    # generate plot
    mse.path.plot <- gen.mse.path.plot(plot.data.long)
  } else
  {
    # calculate mean MSE trajectory across simulation runs
    exp.mean.trajectories <- lapply(all.results, calc.mean.trajectory)

    # construct column names to select based
    # on selected estimators and assignment
    construct.col <- function(x)
    {
      paste("mse", x, "mean", sep = ".")
    }
    mse.cols <- unname(sapply(estimators, construct.col))

    plot.data.wide <- bind_rows(exp.mean.trajectories) %>%
      dplyr::select(all_of(c("id", "risk", mse.cols)))

    plot.data.long <- gen.plot.data.long(plot.data.wide)

    # plot results
    mse.path.plot <- gen.mse.path.plot(
      plot.data.long,
      linetype.variable = "estimator",
      colour.variable = "risk"
    )
  }
  print(mse.path.plot)
}

#########################
# Save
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
    risk.function.names = risk.function.names
  )
  params.filename <- paste0("params_", run, ".rds")
  saveRDS(params, file = paste0(params.filedir, params.filename))

  # save out simulation results
  sim.filename <- paste0("sim", i, "_", run, ".rds")
  saveRDS(all.results, file = paste0(params.filedir, sim.filename))

  # save plot
  if (gen.plot)
  {
    plot.filename <- paste0("plot_", run, ".png")
    ggsave(filename = paste0(params.filedir, plot.filename), mse.path.plot)
  }
}
