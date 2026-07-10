##################################################################
# Simulations
#
# Last updated: June 2026
##################################################################

##################################################
# Setup
# libraries
##################################################

# install.packages(c("here", "MASS", "purrr"))
# install.packages(c("tidyverse", "expm", "pracma"))
# install.packages(c("Rcpp", "RcppArmadillo", "RcppEigen"))
# install.packages(c("RcppNumerical", "BH"))

library(expm)
library(here)
library(MASS)
library(pracma)
library(purrr)
library(tidyverse)
library(Rcpp)
library(RColorBrewer)
library(parallel)

codedir <- Sys.getenv("codedir", unset = here::here())
outdirbase <- Sys.getenv("outdirbase", unset = here::here())
if (codedir == "") { codedir <- here::here() }
if (outdirbase == "") { outdirbase <- here::here() }
options(adaptiveShrinkerDesign.codedir = codedir)


##################################################
# Setup
# functions, files
##################################################

source(paste0(codedir, "/R/sim_functions.R"))
source(paste0(codedir, "/R/sim_helpers.R"))
source(paste0(codedir, "/R/sim_helpers_risk.R"))
source(paste0(codedir, "/R/sim_plots.R"))
sourceCpp(paste0(codedir, "/R/sim_helpers_risk.cpp"))

# load parameters
source(paste0(codedir, "/params.R"))

outgroup <- format(Sys.Date(), "%Y%m%d")
base.seed <- seed
param.grid <- expand.grid(
  kappa = kappa.grid,
  taushape = taushape.grid,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
param.grid$seed.idx <- seq_len(nrow(param.grid))
param.grid <- param.grid[
  param.grid$kappa != 0 | param.grid$taushape == taushape.grid[1],
]
rownames(param.grid) <- NULL

for (param.idx in seq_len(nrow(param.grid)))
{
  kappa <- param.grid$kappa[param.idx]
  taushape <- param.grid$taushape[param.idx]

  # the name of the parameters set (for saving out the run)
  params.set <- paste0("K-", K, "_Kappa-", kappa,
                       "_Tau-", taushape, "_Hetero-", hetero,
                       "_V-", controlregime)

  # set up unique run name for file names
  time.start <- Sys.time()
  run <- format(time.start, format = '%Y%m%d_%H%M%S')
  seed <- base.seed + param.grid$seed.idx[param.idx] - 1

  # Generate V and use it to generate Omega
  V <- gen.V(K, hetero = hetero, control_regime = controlregime, seed = seed)
  Omega <- diag(V, nrow = K + 1, ncol = K + 1)

  # Generate tau
  n_neyman <- find.neyman.alloc(N = N, V = V, K = K)
  mu <- gen.mu(V = V,
               n_neyman = n_neyman,
               K = K,
               kappa_target = kappa,
               tau_shape = taushape,
               seed = seed)
  tau <- sapply(mu[2:(K + 1)], function(x){x - mu[1]})

# create folder to save results
outdir <- paste0(outdirbase, "/out/", outgroup, "/", params.set, "/")
if (!dir.exists(outdir)) { dir.create(outdir, recursive = TRUE) }

if (!exists("parallel.risk.functions")) { parallel.risk.functions <- FALSE }
if (!exists("parallel.iterations")) { parallel.iterations <- FALSE }
if (!exists("n.cores")) { n.cores <- NULL }
if (!exists("gen.panel.plot")) { gen.panel.plot <- FALSE }
if (!exists("plot.pos.part")) { plot.pos.part <- TRUE }
if (!exists("save.mean.trajectories.only")) { save.mean.trajectories.only <- FALSE }

print(paste("Case:", params.set))
print(paste("Compare positive part:", compare.pos.part))
print(paste("Plot positive part:", plot.pos.part))
print(paste("K:", K))
print(paste("Heterogeneity:", hetero))
print(paste("Control regime:", controlregime))
print(paste("kappa:", kappa))
print(paste("Taushape:", taushape))
print(paste("Omega:", paste(round(Omega, 2), collapse = ",")))
print(paste("Tau:", paste(round(tau, 2), collapse = ",")))
print(paste("Assignment allocation:",
            paste(names(riskFunctions), collapse = ",")))
print(paste("Save mean trajectories only:", save.mean.trajectories.only))

##################################################
# Simulate
##################################################

# seed
set.seed(seed)

run.risk.function <- function(i)
{
  print(paste("Running assignment method:", names(riskFunctions)[i]))

  # run experiment
  exp.results <- run.experiment(
    N, mu0, tau, Omega, b1, n.iters,
    riskFunction = riskFunctions[[i]],
    riskFunction.name = riskFunctionObjectNames[[names(riskFunctions)[i]]],
    print.progress = TRUE,
    parallel.iterations = parallel.iterations && !parallel.risk.functions,
    keep.trajectories = gen.plot || gen.panel.plot || save.mean.trajectories.only,
    aggregate.iterations = save.mean.trajectories.only,
    n.cores = n.cores
  )

  if ("iter.id" %in% names(exp.results))
  {
    exp.results <- exp.results %>%
      add_column(risk = names(riskFunctions)[i], .before = "iter.id")
  } else
  {
    exp.results <- exp.results %>%
      add_column(risk = names(riskFunctions)[i], .before = "unit.id")
  }

  return(exp.results)
}

if (parallel.risk.functions && .Platform$OS.type == "windows")
{
  warning("parallel.risk.functions uses forked processes and is not available on Windows; running sequentially.")
  parallel.risk.functions <- FALSE
}

if (parallel.risk.functions && length(riskFunctions) > 1)
{
  if (is.null(n.cores))
  {
    n.cores <- max(1, min(length(riskFunctions), detectCores()))
  }

  print(paste("Running assignment methods in parallel with", n.cores, "workers"))

  all.results <- mclapply(
    1:length(riskFunctions),
    run.risk.function,
    mc.cores = n.cores,
    mc.set.seed = TRUE
  )
} else
{
  all.results <- lapply(1:length(riskFunctions), run.risk.function)
}

print("Completed simulation runs")

##################################################
# Create a plot
##################################################

if (gen.plot & !compare.pos.part)
{
  # calculate mean MSE trajectory across iteration runs
  exp.mean.trajectories <- lapply(all.results,
                                  calc.mean.trajectory)

  # construct column names to select
  mse.cols <- construct.plot.cols(estimators, pos.part = plot.pos.part)

  plot.data.wide <- bind_rows(exp.mean.trajectories) %>%
    dplyr::select(all_of(c("unit.id", "risk", mse.cols)))

  plot.data.long <- gen.plot.data.long(plot.data.wide)

  # plot results
  mse.path.plot <- gen.mse.path.plot(
    plot.data.long,
    log.mse = TRUE
  )

  print(mse.path.plot)

  print("Plot created")
}



##################################################
# Plot: compare positive part
##################################################

if (gen.plot & compare.pos.part)
{
  # calculate mean MSE trajectory across iteration runs
  exp.mean.trajectories <- lapply(all.results,
                                  calc.mean.trajectory)

  mse.bas.cols <- unname(sapply(estimators, construct.cols, pos.part = FALSE))
  mse.pos.cols <- unname(sapply(estimators, construct.cols, pos.part = TRUE))
  # no positive part for difference in means
  mse.pos.cols <- mse.pos.cols[!(mse.pos.cols %in% "mse.dm.pos.mean")]
  mse.bas.cols[mse.bas.cols == "mse.dm.bas.mean"] <- "mse.dm.mean"

  plot.data.wide <- bind_rows(exp.mean.trajectories) %>%
    dplyr::select(all_of(c("unit.id", "risk", mse.bas.cols, mse.pos.cols)))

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

  print("Comparison pos part plot created")
}

#########################
# Save
#########################

if (save.run) {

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
    kappa = kappa,
    hetero = hetero,
    controlregime = controlregime,
    taushape = taushape,
    plot.pos.part = plot.pos.part,
    save.mean.trajectories.only = save.mean.trajectories.only,
    risk.function.names = names(riskFunctions),
    estimators = estimators
  )
  params.filename <- paste0("params_", run, ".rds")
  saveRDS(params, file = paste0(outdir, params.filename))

  # save out simulation results
  sim.filename <- paste0("sim_", run, ".rds")
  saveRDS(all.results, file = paste0(outdir, sim.filename))

  # save plot
  if (gen.plot) {
    plot.filename <- paste0(params.set, ".png")
    ggsave(filename = paste0(outdir, plot.filename),
           mse.path.plot,
           width = 8, height = 6)
  }

  if (gen.panel.plot) {
    called.from.simulations <- TRUE
    source(paste0(codedir, "/R/evaluate_sims_plots.R"))
    rm(called.from.simulations)
    panel.plot.files <- generate.panel.plots(
      outdir.list = outdir,
      copy.to.all.plots = FALSE
    )
    print(paste("Panel plot saved:", paste(panel.plot.files, collapse = ",")))
  }

  print("Results saved")
}
}
