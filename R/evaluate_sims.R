params.set <- "test"
run <- "20250424_135352"

# just one risk, or compare two?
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

source(paste0(codedir, "/R/sim_functions.R"))
source(paste0(codedir, "/R/sim_helpers.R"))
source(paste0(codedir, "/R/sim_helpers_risk.R"))
source(paste0(codedir, "/R/sim_plots.R"))

# parameters
params.filename <- paste0(params.filedir, "params_", run, ".rds")
params <- readRDS(params.filename)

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
  sims1.filename <- paste0(params.filedir, "sim1_", run, ".rds")
  sim1 <- readRDS(sims1.filename)

  sims2.filename <- paste0(params.filedir, "sim2_", run, ".rds")
  sim2 <- readRDS(sims2.filename)

  estimator1 <- "sm"
  estimator2 <- "dm"

  # calculate mean MSE trajectory across simulation runs
  exp.mean.trajectories1 <- calc.mean.trajectory(sim1)
  exp.mean.trajectories2 <- calc.mean.trajectory(sim2)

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


  plot.data <- plot.data.long %>%
    # filter out duplicate complete randomization
    filter(!(risk == "stein.min" & assignment == "cr")) %>%
    # convert "complete randomization" into a risk type
    mutate(risk = replace(risk, assignment == "cr", "cr"))

  # plot results
  mse.path.compare.plot <- gen.mse.path.plot(
    plot.data,
    linetype.variable = "estimator",
    colour.variable = "risk"
  )
  print(mse.path.compare.plot)
}




