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
gen.plot <- FALSE

# compare two strategies?
compare.strategies <- TRUE

### strategy 1
# the actual risk function (see below for options)
riskFunction1 <- calc_stein_min_risk
# the name of the risk function (for saving out the run and for the plot)
risk.function.name1 <- "stein.min"

### strategy 2 (if comparing)
riskFunction2 <- calc.neyman.risk
risk.function.name2 <- "neyman"

# IF comparing strategies,
# for simplicity, only pick 2 estimators
# see below for options
estimator1 <- "sm"
estimator2 <- "dm"

# the name of the parameters set (for saving out the run)
params.set <- "test"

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

# run experiment
exp.results1 <- run.experiment(N, mu0, tau, Omega, b1, n.sims,
                               riskFunction = riskFunction1,
                               print.progress = FALSE)

exp.results1 <- exp.results1 %>%
  add_column(risk = risk.function.name1, .before = "sim.id")

if (compare.strategies)
{

  exp.results2 <- run.experiment(N, mu0, tau, Omega, b1, n.sims,
                                 riskFunction = riskFunction2,
                                 print.progress = FALSE)

  exp.results2 <- exp.results2 %>%
    add_column(risk = risk.function.name2, .before = "sim.id")
}

##################################################
# Plot
##################################################

if (gen.plot)
{
  if (!compare.strategies)
  {
    # calculate mean MSE trajectory across simulation runs
    plot.data.wide <- calc.mean.trajectory(exp.results1)

    # convert to long for plotting
    plot.data.long <- gen.plot.data.long(plot.data.wide)

    # generate plot
    mse.path.plot <- gen.mse.path.plot(plot.data.long)
  } else
  {
    # calculate mean MSE trajectory across simulation runs
    exp.mean.trajectories1 <- calc.mean.trajectory(exp.results1)
    exp.mean.trajectories2 <- calc.mean.trajectory(exp.results2)

    # construct column names to select based
    # on selected estimators and assignment
    mse.cols <- c(
      paste("mse", estimator1, "rm", "mean", sep = "."),
      paste("mse", estimator1, "cr", "mean", sep = "."),
      paste("mse", estimator2, "rm", "mean", sep = "."),
      paste("mse", estimator2, "cr", "mean", sep = ".")
    )

    plot.data.wide <- bind_rows(exp.mean.trajectories1,
                                exp.mean.trajectories2) %>%
      dplyr::select(all_of(c("id", "risk", mse.cols)))

    plot.data.long <- gen.plot.data.long(plot.data.wide)

    plot.data.long <- plot.data.long %>%
      # filter out duplicate complete randomization
      filter(!(risk == "stein.min" & assignment == "cr")) %>%
      # convert "complete randomization" into a risk type
      mutate(risk = replace(risk, assignment == "cr", "cr"))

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

if (save.run & !compare.strategies)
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
    risk.function.name = risk.function.name1
  )
  params.filename <- paste0("params_", run, ".rds")
  saveRDS(params, file = paste0(params.filedir, params.filename))
  sim.filename <- paste0("sim_", run, ".rds")
  saveRDS(exp.results1, file = paste0(params.filedir, sim.filename))

  if (gen.plot)
  {
    plot.filename <- paste0("plot_", run, ".png")
    ggsave(filename = paste0(params.filedir, plot.filename), mse.path.plot)
  }

} else if (save.run & compare.strategies)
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
  saveRDS(exp.results1, file = paste0(params.filedir, sim1.filename))
  sim2.filename <- paste0("sim2_", run, ".rds")
  saveRDS(exp.results2, file = paste0(params.filedir, sim2.filename))
  if (gen.plot)
  {
    plot.filename <- paste0("plot_", run, ".png")
    ggsave(filename = paste0(params.filedir, plot.filename), mse.path.plot)
  }
}
