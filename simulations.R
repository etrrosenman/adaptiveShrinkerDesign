##################################################################
# Simulations
#
# Last updated: February 2026
##################################################################

##################################################
# Setup
# libraries
##################################################

# install.packages(c("here", "MASS", "patchwork",
# "purrr", "tidyverse", "expm"))
# install.packages(c("Rcpp", "RcppArmadillo",
# "RcppEigen", "RcppNumerical", "BH"))

library(expm)
library(here)
library(MASS)
library(patchwork)
library(pracma)
library(purrr)
library(tidyverse)
library(Rcpp)
library(RColorBrewer)

# local
codedir <- here::here()
outdirbase <- here::here()

# cloud
# codedir <- Sys.getenv("codedir")
# outdirbase <- Sys.getenv("outdirbase")

##################################################
# Setup
# functions, files
##################################################

source(paste0(codedir, "/R/sim_functions.R"))
source(paste0(codedir, "/R/sim_helpers.R"))
source(paste0(codedir, "/R/sim_helpers_risk.R"))
source(paste0(codedir, "/R/sim_plots.R"))
# sourceCpp(paste0(codedir, "/R/sim_helpers_risk.cpp"))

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

# compare positive part
compare.pos.part <- FALSE

# treatment allocation strategies (risk function)
# riskFunctions <- list("stein.min" = calc_stein_min_risk)
riskFunctions <- list("stein.min" = calc.stein.min.risk)

############
# riskFunctions <- list("stein.min" = calc.stein.min.risk,
#                       "bock" = calc.bock.risk,
#                       "dimmery" = calc.dimmery.risk,
#                       "neyman" = calc.neyman.risk,
#                       "cr" = "cr")
# riskFunctions <- list("stein.min" = calc_stein_min_risk,
#                       "bock" = calc_bock_risk,
#                       "dimmery" = calc_dimmery_risk,
#                       "neyman" = calc.neyman.risk,
#                       "cr" = "cr")
############

## estimators
estimators <- c("sm", "bk", "di", "dm")

# the name of the parameters set (for saving out the run)
params.set <- "test"

############
# Reference: list of risk functions
#   calc.stein.min.risk, calc.bock.risk,
#   calc.dimmery.risk, calc.neyman.risk
#   "cr" for complete randomization
# Rccp options
#   calc_stein_min_risk, calc_bock_risk, calc_dimmery risk

# Reference: list of estimators
#   difference in means (dm), bock (bk),
#   stein min (sm), dimmery (di)

# Cases
# case 1: low variance
# case 2: medium variance
# case 3: high variance
############

##################################################
# DGP parameters
##################################################

# create parameters folder
outdir <- paste0(outdirbase, "/out/", params.set, "/")
if (!dir.exists(outdir)) { dir.create(outdir) }

# seed
seed <- as.numeric(as.character(format(time.start, format = '%d%H%M%S')))

# number of iterations
n.iters <- 2         # local
# n.iters <- 1000    # cloud

# number of active treatments
# total treatments = K + 1
K <- 3      # local
# K <- 6    # cloud

# number of units in each arm
n.k <- 50       # local
# n.k <- 400    # cloud

# number of units in each iteration
N <- n.k * (K + 1)

# size of first batch
# for risk minimization: start sequential after first batch
b1 <- 30

# mean of control group
mu0 <- 0

# Omega: true covariance matrix of potential outcomes
# this should be diagonal

############
# random version
# Omega <- diag(runif(K + 1, 0, 1), nrow = K + 1, ncol = K + 1)
# Case 1
# Omega <- Omega * (K / sum(diag(Omega)))
# Case 2
# Omega <- Omega * (K * 10 /sum(diag(Omega)))
# Case 3
# Omega <- Omega * (K * 100 / sum(diag(Omega)))
############

############
# non-random version
# Case 1
# Omega <- diag(rep(1, K + 1), nrow = K + 1, ncol = K + 1)
# Case 2
# Omega <- diag(rep(10, K + 1), nrow = K + 1, ncol = K + 1)
# Case 3
Omega <- diag(rep(100, K + 1), nrow = K + 1, ncol = K + 1)
############

############
# other discarded versions
# Omega <- diag(runif(K + 1, 50, 100))
# Omega <- diag(seq(from = 5, to = 150, length = K + 1))
# Omega <- diag(c(100, seq(from = 5, to = 150, length = K)))
############

# tau: true treatment effect
tau <- c(rep(1 / sqrt(K), K))

############
# random version
# tau <- c(runif(K, 0, 1))
# make sure norm is 1
# tau <- tau / sqrt(sum(tau^2))
############

############
# other discarded versions
# tau <- mvrnorm(1, mu = c(rep(1 / sqrt(K), K)), Sigma = Omega)
# worst case direction for Neyman allocation
# tau <- eigen(sqrt(Omega[-1, -1]) + sqrt(Omega[1, 1]/K))$vectors[,1]
############

##################################################
# Simulate
##################################################

# set seed
set.seed(seed)

all.results <- list()

for (i in 1:length(riskFunctions))
{
  # run experiment
  exp.results <- run.experiment(
    N, mu0, tau, Omega, b1, n.iters,
    riskFunction = riskFunctions[[i]],
    print.progress = FALSE
  )

  exp.results <- exp.results %>%
    add_column(risk = names(riskFunctions)[i], .before = "iter.id")

  # structure: a list where each component corresponds to a risk function,
  # and contains a tibble with all the experiment results
  # for that risk function
  # each tibble contains results for all estimators
  all.results[[i]] <- exp.results

  print(i)
}

##################################################
# Create a plot
##################################################

if (gen.plot & !compare.pos.part)
{
  # calculate mean MSE trajectory across iteration runs
  exp.mean.trajectories <- lapply(all.results,
                                  calc.mean.trajectory)

  # construct column names to select
  mse.cols <- unname(sapply(estimators, construct.cols, pos.part = TRUE))
  # annoying little construction because no positive/full part
  # distinction for difference in means
  mse.cols[mse.cols == "mse.dm.pos.mean"] <- "mse.dm.mean"

  plot.data.wide <- bind_rows(exp.mean.trajectories) %>%
    dplyr::select(all_of(c("unit.id", "risk", mse.cols)))

  plot.data.long <- gen.plot.data.long(plot.data.wide)

  # plot results
  mse.path.plot <- gen.mse.path.plot(
    plot.data.long,
    linetype.variable = "estimator",
    color.variable = "risk",
    log.mse = TRUE
  )

  print(mse.path.plot)
}

##################################################
# Plot: compare positive part
##################################################

if (compare.pos.part)
{
  # calculate mean MSE trajectory across iteration runs
  exp.mean.trajectories <- lapply(all.results,
                                  calc.mean.trajectory)

  mse.ful.cols <- unname(sapply(estimators, construct.cols, pos.part = FALSE))
  mse.pos.cols <- unname(sapply(estimators, construct.cols, pos.part = TRUE))
  # no positive part for difference in means
  mse.pos.cols <- mse.pos.cols[!(mse.pos.cols %in% "mse.dm.pos.mean")]
  mse.ful.cols[mse.ful.cols == "mse.dm.ful.mean"] <- "mse.dm.mean"

  plot.data.wide <- bind_rows(exp.mean.trajectories) %>%
    dplyr::select(all_of(c("unit.id", "risk", mse.ful.cols, mse.pos.cols)))

  plot.data.long <- plot.data.wide %>%
    pivot_longer(!c(unit.id, risk),
                 names_to = "type",
                 values_to = "mse") %>%
    # split out risk function from estimator type
    mutate(estimator = substr(type, 5, 6),
           pos.part = grepl("pos", type))

  # plot results
  mse.path.plot <- gen.mse.pos.plot(
    plot.data.long,
    log.mse = TRUE
  )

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
    n.iters = n.iters,
    K = K,
    n.k = n.k,
    N = N,
    b1 = b1,
    mu0 = mu0,
    tau = tau,
    Omega = Omega,
    risk.function.names = names(riskFunctions)
  )
  params.filename <- paste0("params_", run, ".rds")
  saveRDS(params, file = paste0(outdir, params.filename))

  # save out simulation results
  sim.filename <- paste0("sim_", run, ".rds")
  saveRDS(all.results, file = paste0(outdir, sim.filename))

  # save plot
  if (gen.plot)
  {
    plot.filename <- paste0("plot_", run, ".png")
    ggsave(filename = paste0(outdir, plot.filename),
           mse.path.plot,
           width = 8, height = 6)
  }
}
