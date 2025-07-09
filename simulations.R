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
library(furrr)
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
n.sims <- 200

# number of active treatments
K <- 6
# total treatments = K + 1

# number of units in each arm
n.k <- 400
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
Omega <- diag(seq(from = 5, to = 150, length = K + 1))
  # diag(100, K + 1)
  # diag(seq(from = 5, to = 15, length = K + 1))
  # diag(seq(from = 50, to = 150, length = K + 1))
  # diag(runif(K + 1, 50, 100))

# true treatment effect
tau <- eigen(sqrt(Omega[-1, -1]) +         # worst case direction
        sqrt(Omega[1, 1]/K))$vectors[,1]   # for Neyman allocation

#tau <- (s <- runif(K))/sqrt(sum(s^2))
#tau <- eigen(Omega[-1, -1] + Omega[1, 1])$vectors[,K]

##################################################
# Compare two different risk minimization strategies
# Simulate and plot
##################################################

set.seed(seed)

# strategy one: pick risk function, estimator, assignment strategy
riskFunction1 <- calc_stein_min_risk_match_cpp # calc_stein_min_risk_match_cpp  # calc.stein.min.risk
risk.function.name1 <- "stein.min"

# strategy two: pick risk function, estimator, assignment strategy
riskFunction2 <- calc.neyman.risk
risk.function.name2 <- "neyman"

# estimators to plot
estimatorsToPlot <- c('dm', 'sm')

# run the experiment and compute the trajectories for each strategy
exp.results <- run.experiment(
  N, mu0, tau, Omega, b1, n.sims,
  riskFunction1 = riskFunction1,
  riskFunction2 = riskFunction2,
  print.progress = FALSE)

# build trajectory and rename
exp.mean.trajectories <- calc.mean.trajectory.comparison(exp.results)

# build plotting data
suffixes <- c('rm1', 'rm2', 'cr')
plot.data <- do.call(rbind,
  lapply(suffixes, FUN = function(x) {
    v <- exp.mean.trajectories[,c(1, grep(x, names(exp.mean.trajectories)))]
    v$risk <- ifelse(x == 'rm1', risk.function.name1,
                                  ifelse(x == 'rm2', risk.function.name2, 'cr'))
    names(v) <- gsub(paste(suffixes, collapse = '|'), '', names(v))
    v
  })
)
names(plot.data) <- gsub('\\.\\.', '\\.', names(plot.data))
plot.data <- plot.data %>% dplyr::select('id', 'risk', contains(estimatorsToPlot))

# plot results
mse.path.compare.plot <- gen.mse.path.plot(plot.data, linetype.variable = "risk", log = TRUE)
print(mse.path.compare.plot)

# save all the relevant objects
simData <- list(
    mse.path.compare.plot = mse.path.compare.plot,
    plot.data = plot.data,
    exp.mean.trajectories = exp.mean.trajectories,
    exp.results = exp.results,
    Omega = Omega,
    tau = tau,
    N = N,
    K = K,
    n.sims = n.sims
  )
