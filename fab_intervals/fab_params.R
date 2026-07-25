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

# local?
local <- TRUE
local.env <- Sys.getenv("local", unset = NA)
if (!is.na(local.env) && local.env != "") {
  local <- as.logical(local.env)
}

# compare positive part
compare.pos.part <- TRUE

# keep per-arrival MSE trajectories for the old diagnostic plots
keep.trajectories <- FALSE

# use optimized Rcpp risk kernels; set FALSE to use reference Rcpp kernels
use.fast.risk.functions <- TRUE

# parallelize independent simulated trials
runParallel <- TRUE

# number of parallel workers; leave NULL to auto-detect available cores
n.cores <- NULL

# output controls
save.run <- TRUE
gen.plot <- FALSE

# regime
hetero <- "high"

##############################
# simulation regime parameters
##############################

# tau: dense or sparse
taushape.grid <- c("sparse", "dense")
taushape <- taushape.grid[1]

# signal to noise ratio
kappa.grid <- 12#c(0, 2, 4)
kappa <- kappa.grid[1]

# control variance
controlregime <- "high"
# c("low", "balanced", "high")

# number of active treatments
# total treatments = K + 1
K <- 6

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

##############################
# risks and estimators
##############################

if (use.fast.risk.functions)
{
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
} else
{
  riskFunctions <- list("stein.min" = calc_stein_min_risk,
                        "bock" = calc_bock_risk,
                        "dimmery" = calc_dimmery_risk,
                        "neyman" = calc.neyman.risk,
                        "cr" = "cr")
  riskFunctionObjectNames <- c(
    "stein.min" = "calc_stein_min_risk",
    "bock" = "calc_bock_risk",
    "dimmery" = "calc_dimmery_risk",
    "neyman" = "calc.neyman.risk",
    "cr" = NA_character_
  )
}

## estimators
estimators <- c("sm", "bk", "di", "dm")

##############################
# set seed
##############################

time.start <- Sys.time()
seed <- as.numeric(as.character(format(time.start, format = '%d%H%M%S')))

##################################################
# DGP Parameters
##################################################

# number of iterations
n.iters <- 1000
n.iters <- parse.env.numeric("n.iters", n.iters)

# number of units in each arm
n.k <- 400

# number of units in each iteration
N <- n.k * (K + 1)

# size of first batch
# for risk minimization: start sequential after first batch
b1 <- 100

# mean of control group
mu0 <- 0
