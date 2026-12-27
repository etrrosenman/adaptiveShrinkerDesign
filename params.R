##################################################################
# Simulation parameters
#
# Last updated: Dec 2026
##################################################################

##################################################
# Setup
# choose important code settings
##################################################

##############################
# type of run
##############################

# save out this run?
save.run <- TRUE

# generate plot?
gen.plot <- TRUE

# compare positive part
compare.pos.part <- FALSE

# regime
hetero <- "high"

##############################
# get local or cloud params
##############################

if (local)
{
  # tau: dense or sparse
  taushape <- "sparse"
  # options:
  # c("sparse", "dense")

  # signal to noise ratio
  kappa <- 3
  # options:
  #c(0, 2, 4, 8)

  # control variance
  controlregime <- "low"
  # options:
  #c("low", "balanced", "high")


  # data generating distribution
  dist <- "binary"
  # options:
  # "normal" "chi" "beta" "t" "exponential" "poisson"
  #  "binary"

  # number of active treatments
  # total treatments = K + 1
  K <- 3      # local

  # risk function
  riskFunctionName <- "steinmin"

  # number of iterations
  n.iters <- 2         # local

  # number of units per arm
  n.k <- 50       # local

  # mean of control group
  mu0 <- 10

} else
{
  ##############################
  # cloud
  ##############################

  dist <- Sys.getenv("dist")
  K <- as.numeric(Sys.getenv("K"))
  controlregime <- Sys.getenv("controlregime")
  kappa <- as.numeric(Sys.getenv("kappa"))
  taushape <- Sys.getenv("taushape")
  riskFunctionName <- Sys.getenv("risk")

  # number of iterations
  n.iters <- 1000    # cloud

  # number of units in each arm
  n.k <- 400    # cloud

  # mean of control group
  mu0 <- 10

}

# the name of the parameters set (for saving out the run)
params.set <- paste0("regime_",
                     "dist-", dist,
                     "_K-", K,
                     "_V-", controlregime,
                     "_Kappa-", kappa,
                     "_Tau-", taushape)

##############################
# risks and estimators
##############################

# treatment allocation strategies (risk function)
# list of options at end of file

############
riskFunctions <- list("steinmin" = calc.stein.min.risk,
                      "bock" = calc.bock.risk,
                      "dimmery" = calc.dimmery.risk,
                      "neyman" = calc.neyman.risk,
                      "cr" = "cr")
# riskFunctions <- list("steinmin" = calc_stein_min_risk,
#                       "bock" = calc_bock_risk,
#                       "dimmery" = calc_dimmery_risk,
#                       "neyman" = calc.neyman.risk,
#                       "cr" = "cr")
# riskFunctions <- list("steinmin" = calc_stein_min_risk_fast,
#                       "bock" = calc_bock_risk_fast,
#                       "dimmery" = calc_dimmery_risk_fast,
#                       "neyman" = calc.neyman.risk,
#                       "cr" = "cr")

riskFunction <- riskFunctions[[riskFunctionName]]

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

# total number of units in each iteration
N <- n.k * (K + 1)

# size of first batch
# for risk minimization: start sequential after first batch
b1 <- ceiling(sqrt(N))

#######################################
# Omega: true covariance matrix of potential outcomes
# this should be diagonal
#######################################

# Generate V
V <- gen.V(K, hetero = hetero, control_regime = controlregime, seed = seed)
# Use to generate Omega
Omega <- diag(V, nrow = K + 1, ncol = K + 1)

#######################################
# tau: true treatment effect
#######################################

n_neyman <- find.neyman.alloc(N = N, V = V, K = K)
mu <- gen.mu(V = V,
             n_neyman = n_neyman,
             K = K,
             kappa_target = kappa,
             tau_shape = taushape,
             seed = seed)
tau <- sapply(mu[2:(K + 1)], function(x){x - mu[1]})
mu.final <- c(mu0, mu0 + tau)

# special cases for distributions
if (dist == "chi" | dist == "beta" | dist == "exponential")
{
  if (any(mu.final <= 0))
  {
    stop(paste("Distribution", dist,
               "requires positive mean. Please adjust mu0 or tau."))
  }
}
############

##############################################################################

############
# Reference: list of risk functions
#   calc.stein.min.risk, calc.bock.risk, calc.dimmery.risk, calc.neyman.risk
#   "cr" for complete randomization
# Rccp options
#   calc_stein_min_risk, calc_bock_risk, calc_dimmery_risk
# Fast options
#   calc_stein_min_risk_fast, calc_bock_risk_fast, calc_dimmery_risk_fast
#
# Reference: list of estimators
#   difference in means (dm), bock (bk),
#   stein min (sm), dimmery (di)
