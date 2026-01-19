##################################################################
# evaluate a simulation that has already been run
# example: re-generate the plot
##################################################################

params.set <- "worstney2"
# run <- "20250723_163518"

# just one risk, or compare multiple?
compare.risks <- TRUE

codedir <- here::here()
params.filedir <- paste0(codedir, "/out/", params.set, "/")

library(here)
library(MASS)
library(patchwork)
library(purrr)
library(tidyverse)
library(Rcpp)
library(expm)
library(RColorBrewer)

source(paste0(codedir, "/R/sim_functions.R"))
source(paste0(codedir, "/R/sim_helpers.R"))
source(paste0(codedir, "/R/sim_helpers_risk.R"))
source(paste0(codedir, "/R/sim_plots.R"))

# file list
files <- list.files(params.filedir)
params.files <- files[grep("params", files)]

for (file in params.files)
{
  # extract run
  run <- substr(file, 8, 22)

  # parameters
  params.filename <- paste0(params.filedir, "params_", run, ".rds")
  params <- readRDS(params.filename)

  print(params$K)
  print(params$Omega)

  # title for plot
  annotate1 <- paste("K = ", params$K)
  annotate2 <- paste("Omega = ", "\n",
                     paste(round(diag(params$Omega), 0), collapse = ","))
  annotate.text <- paste(annotate1, "\n", annotate2)

  if (!compare.risks)
  {
    sims.filename <- paste0(params.filedir, "sim_", run, ".rds")
    sim <- readRDS(sims.filename)

    exp.results <- sim %>%
      add_column(risk = params$risk.function.name, .before = "sim.id")

    # calculate mean MSE trajectory across simulation runs
    plot.data.wide <- calc.mean.trajectory(exp.results)

    # convert to long for plotting
    plot.data.long <- gen.plot.data.long(plot.data.wide)

    # generate plot
    mse.path.plot <- gen.mse.path.plot(plot.data.long)
    print(mse.path.plot)

  } else
  {
    sims.filename <- paste0(params.filedir, "sim_", run, ".rds")
    sim <- readRDS(sims.filename)

    estimators <- c("sm", "dm")

    # calculate mean MSE trajectory across simulation runs
    exp.mean.trajectories <- lapply(sim, calc.mean.trajectory)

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
      colour.variable = "risk",
      log.mse = TRUE,
      annotate.text = annotate.text
    )
    print(mse.path.plot)

    plot.filename <- paste0("plot_", run, "_log.png")
    ggsave(filename = paste0(params.filedir, plot.filename), mse.path.plot)
  }

}







