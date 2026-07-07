##################################################################
# FAB interval simulation parameters
#
# Last updated: July 2026
##################################################################

##################################################
# Setup
# choose important code settings
##################################################

##############################
# type of run
##############################

# compare positive part
compare.pos.part <- TRUE

# keep per-arrival MSE trajectories for the old diagnostic plots
keep.trajectories <- FALSE

# use optimized Rcpp risk kernels; set FALSE to use reference Rcpp kernels
use.fast.risk.functions <- TRUE

# parallelize independent simulated trials with forked workers. This works better
# with sourceCpp-backed risk functions than furrr/PSOCK on macOS/Linux.
runParallel <- TRUE
detected.cores <- parallel::detectCores()
if (is.na(detected.cores)) detected.cores <- 2L
n.cores <- max(1L, detected.cores - 1L)

# output controls
save.run <- FALSE
gen.plot <- FALSE

# regime
hetero <- "high"

##############################
# get local or cloud params
##############################

# tau: dense or sparse
taushape <- "dense" # c("sparse", "dense")

# signal to noise ratio
kappa <- 0 # rev(c(0, 3, 9))

# control variance
controlregime <- "low" #c("low", "balanced", "high")

# number of active treatments (total treatments = K + 1)
K <- 6      # local

# the name of the parameters set (for saving out the run)
params.set <- paste0("regime_", "K-", K, "_V-", controlregime,
                    "_Kappa-", kappa, "_Tau-", taushape)

##############################
# risks and estimators
##############################

# treatment allocation strategies (risk function)
# list of options at end of file
# riskFunctions <- list("stein.min" = calc.stein.min.risk)

if (use.fast.risk.functions)
{
  riskFunctions <- list("stein.min" = calc_stein_min_risk_fast,
                        "bock" = calc_bock_risk_fast,
                        "dimmery" = calc_dimmery_risk_fast,
                        "neyman" = calc.neyman.risk,
                        "cr" = "cr")
} else
{
  riskFunctions <- list("stein.min" = calc_stein_min_risk,
                        "bock" = calc_bock_risk,
                        "dimmery" = calc_dimmery_risk,
                        "neyman" = calc.neyman.risk,
                        "cr" = "cr")
}

## estimators
estimators <- c("sm", "bk", "di", "dm")

##############################
# set directory and seed
##############################

# set up unique run name for file names
time.start <- Sys.time()
run <- format(time.start, format = '%Y%m%d_%H%M%S')
seed <- as.numeric(as.character(format(time.start, format = '%d%H%M%S')))

outdir <- paste0(codedir, "/out/", params.set, "/")
if (save.run && !dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

##################################################
# DGP Parameters
##################################################

# number of iterations
n.iters <- 1000

# number of units in each arm
n.k <- 400       # local

# number of units in each iteration
N <- n.k * (K + 1)

# size of first batch
# for risk minimization: start sequential after first batch
b1 <- 100

# mean of control group
mu0 <- 0

# generate other parameters
V <- gen.V(K, hetero = hetero, control_regime = controlregime, seed = seed)
Omega <- diag(V, nrow = K + 1, ncol = K + 1)

n_neyman <- find.neyman.alloc(N = N, V = V, K = K)
mu <- gen.mu(V = V,
             n_neyman = n_neyman,
             K = K,
             kappa_target = kappa,
             tau_shape = taushape,
             seed = seed)
tau <- sapply(mu[2:(K + 1)], function(x){x - mu[1]})
