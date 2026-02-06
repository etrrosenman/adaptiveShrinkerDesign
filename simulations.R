##################################################################
# Simulations
#
# Last updated: February 2026
##################################################################

##################################################
# Setup
# libraries
##################################################

# install.packages(c("here", "MASS", "patchwork", "purrr", "tidyverse", "expm"))
# install.packages(c("Rcpp", "RcppArmadillo", "RcppEigen", "RcppNumerical", "BH"))

library(expm)
library(here)
library(MASS)
library(patchwork)
library(pracma)
library(purrr)
library(tidyverse)
library(Rcpp)
library(RColorBrewer)

local <- TRUE


if(local)
{
  # local
  codedir <- here::here()
  outdirbase <- here::here()
} else
{
  # cloud
  codedir <- Sys.getenv("codedir")
  outdirbase <- Sys.getenv("outdirbase")
}



##################################################
# Setup
# functions, files
##################################################

source(paste0(codedir, "/R/sim_functions.R"))
source(paste0(codedir, "/R/sim_helpers.R"))
source(paste0(codedir, "/R/sim_helpers_risk.R"))
source(paste0(codedir, "/R/sim_plots.R"))
# sourceCpp(paste0(codedir, "/R/sim_helpers_risk.cpp"))

# load parameters
source(paste0(codedir, "/params.R"))

# create folder to save results
outdir <- paste0(outdirbase, "/out/", params.set, "/")
if (!dir.exists(outdir)) { dir.create(outdir) }

print(paste("Case:", params.set))
print(paste("Compare positive part:", compare.pos.part))
print(paste("K:", K))
print(paste("Control regime:", controlregime))
print(paste("kappa:", kappa))
print(paste("Taushape:", taushape))
print(paste("Omega:", paste(round(Omega, 2), collapse = ",")))
print(paste("Tau:", paste(round(tau, 2), collapse = ",")))
print(paste("Assignment allocation:",
            paste(names(riskFunctions), collapse = ",")))

##################################################
# Simulate
##################################################

# seed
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
  mse.cols <- unname(sapply(estimators, construct.cols, pos.part = TRUE))
  # annoying little construction because no positive/base part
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

  print("Plot created")
}



##################################################
# Plot: compare positive part
##################################################

if (compare.pos.part)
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
    kappa = kappa,
    controlregime = controlregime,
    taushape = taushape,
    risk.function.names = names(riskFunctions),
    estimators = estimators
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

  print("Results saved")
}
