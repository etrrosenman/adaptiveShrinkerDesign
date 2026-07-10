##################################################################
# Simulation parameters
#
# Last updated: June 2026
##################################################################

##################################################
# Setup
# choose important code settings
##################################################

##############################
# type of run
##############################

# local?
local <- TRUE

# save out this run?
save.run <- TRUE

# generate the standalone diagnostic plot?
gen.plot <- FALSE

# compare positive part
compare.pos.part <- TRUE

# use positive-part shrinkage estimators in trajectory plots?
# set FALSE to plot the base/non-positive-part versions
plot.pos.part <- TRUE

# run assignment methods in parallel?
parallel.risk.functions <- FALSE

# run simulation iterations in parallel within each assignment method?
parallel.iterations <- TRUE

# number of parallel workers; leave NULL to auto-detect available cores
n.cores <- NULL

# create the three-panel plot after saving simulation results?
gen.panel.plot <- TRUE

# save only per-unit mean MSE trajectories instead of all iteration-level rows?
save.mean.trajectories.only <- TRUE

# regime
hetero <- "high"

##############################
# simulation regime parameters
##############################

# tau: dense or sparse
taushape.grid <- c("sparse", "dense")
taushape <- taushape.grid[1]
# c("sparse", "dense")

# signal to noise ratio
kappa.grid <- c(0, 2, 4)
kappa <- kappa.grid[1]

# control variance
controlregime <- "high"
#c("low", "balanced", "high")

# number of active treatments
# total treatments = K + 1
#K <- 3      # local
K <- 12    # cloud

##############################
# optional cloud overrides
##############################

get.env.value <- function(name, default)
{
  value <- Sys.getenv(name, unset = NA)
  if (is.na(value) || value == "") default else value
}

parse.env.numeric <- function(name, default)
{
  as.numeric(get.env.value(name, default))
}

parse.env.numeric.vector <- function(name, default)
{
  value <- get.env.value(name, NA)
  if (is.na(value)) return(default)
  as.numeric(strsplit(value, ",")[[1]])
}

parse.env.character.vector <- function(name, default)
{
  value <- get.env.value(name, NA)
  if (is.na(value)) return(default)
  trimws(strsplit(value, ",")[[1]])
}

if (!local) {
  K <- parse.env.numeric("K", K)
  hetero <- get.env.value("hetero", hetero)
  controlregime <- get.env.value("controlregime", controlregime)

  kappa.grid <- parse.env.numeric.vector("kappa.grid", kappa.grid)
  kappa <- parse.env.numeric("kappa", kappa.grid[1])

  taushape.grid <- parse.env.character.vector("taushape.grid", taushape.grid)
  taushape <- get.env.value("taushape", taushape.grid[1])
}

# the name of the parameters set (for saving out the run)
params.set <- paste0("K-", K, "_Kappa-", kappa,
                     "_Tau-", taushape, "_Hetero-", hetero,
                     "_V-", controlregime)

##############################
# risks and estimators
##############################

# treatment allocation strategies (risk function)
# list of options at end of file
# riskFunctions <- list("stein.min" = calc.stein.min.risk)

############
# riskFunctions <- list("stein.min" = calc.stein.min.risk,
#                       "bock" = calc.bock.risk,
#                       "dimmery" = calc.dimmery.risk,
#                       "neyman" = calc.neyman.risk,
#                       "cr" = "cr")
riskFunctions <- list("stein.min" = calc_stein_min_risk_fast,
                      "bock" = calc_bock_risk_fast,
                      "dimmery" = calc_dimmery_risk_fast,
                      "neyman" = calc.neyman.risk,
                      "cr" = "cr")
riskFunctionObjectNames <- c(
  "stein.min" = "calc_stein_min_risk_fast",
  "bock" = "calc_bock_risk_fast",
  "dimmery" = "calc_dimmery_risk_fast",
  "neyman" = "calc.neyman.risk",
  "cr" = NA_character_
)
############

## estimators
estimators <- c("sm", "bk", "di", "dm")

##############################
# set directory and seed
##############################

# set up unique run name for file names
time.start <- Sys.time()
run <- format(time.start, format = '%Y%m%d_%H%M%S')
seed <- as.numeric(as.character(format(time.start, format = '%d%H%M%S')))

##################################################
# DGP Parameters
##################################################

# number of iterations
#n.iters <- 2         # local
n.iters <- 1000    # cloud

# number of units in each arm
#n.k <- 50       # local
n.k <- 400    # cloud

# number of units in each iteration
N <- n.k * (K + 1)

# size of first batch
# for risk minimization: start sequential after first batch
b1 <- 100

# mean of control group
mu0 <- 0

#######################################
# Omega: true covariance matrix of potential outcomes
# this should be diagonal
#######################################

############
# random version
############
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
############
# Case 1
# Omega <- diag(rep(1, K + 1), nrow = K + 1, ncol = K + 1)
# Case 2
# Omega <- diag(rep(10, K + 1), nrow = K + 1, ncol = K + 1)
# Case 3
# Omega <- diag(rep(100, K + 1), nrow = K + 1, ncol = K + 1)
############

############
# random v2
############
# Generate V
V <- gen.V(K, hetero = hetero, control_regime = controlregime, seed = seed)
# Use to generate Omega
Omega <- diag(V, nrow = K + 1, ncol = K + 1)
############

#######################################
# tau: true treatment effect
#######################################

############
# non-random version
############
# tau <- c(rep(1 / sqrt(K), K))
############

############
# random version
############
# tau <- c(runif(K, 0, 1))
# make sure norm is 1
# tau <- tau / sqrt(sum(tau^2))
############

############
# random version v2
############
n_neyman <- find.neyman.alloc(N = N, V = V, K = K)
mu <- gen.mu(V = V,
             n_neyman = n_neyman,
             K = K,
             kappa_target = kappa,
             tau_shape = taushape,
             seed = seed)
tau <- sapply(mu[2:(K + 1)], function(x){x - mu[1]})
############

##############################################################################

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


############
#  discarded versions of tau
############
# tau <- mvrnorm(1, mu = c(rep(1 / sqrt(K), K)), Sigma = Omega)
# worst case direction for Neyman allocation
# tau <- eigen(sqrt(Omega[-1, -1]) + sqrt(Omega[1, 1]/K))$vectors[,1]
############

############
# discarded versions of Omega
############
# Omega <- diag(runif(K + 1, 50, 100))
# Omega <- diag(seq(from = 5, to = 150, length = K + 1))
# Omega <- diag(c(100, seq(from = 5, to = 150, length = K)))
############
