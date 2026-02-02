##################################################################
# evaluate a simulation that has already been run
# example: re-generate the plot
##################################################################

outdir <- "01 February 2/case3_fixed_base/"

codedir <- here::here()
simdir <- paste0(codedir, "/out/", outdir)

library(here)
library(MASS)
library(patchwork)
library(purrr)
library(tidyverse)
library(Rcpp)
library(expm)
library(RColorBrewer)
library(gridExtra)

source(paste0(codedir, "/R/sim_functions.R"))
source(paste0(codedir, "/R/sim_helpers.R"))
source(paste0(codedir, "/R/sim_helpers_risk.R"))
source(paste0(codedir, "/R/sim_plots.R"))

# file list
files <- list.files(simdir)
params.files <- files[grep("params", files)]

for (file in params.files)
{
  # file = params.files[1]

  # extract run
  run <- substr(file, 8, 22)

  # parameters
  params.filename <- paste0(simdir, "params_", run, ".rds")
  params <- readRDS(params.filename)

  print(params$K)
  print(params$Omega)

  # title for plot
  # annotate1 <- paste("K = ", params$K)
  # annotate2 <- paste("Omega = ", "\n",
  #                    paste(round(diag(params$Omega), 0), collapse = ","))
  # annotate.text <- paste(annotate1, "\n", annotate2)

  sims.filename <- paste0(simdir, "sim_", run, ".rds")
  sim <- readRDS(sims.filename)

  estimators <- c("sm", "bk", "di", "dm")

  # calculate mean MSE trajectory across iteration runs
  exp.mean.trajectories <- lapply(sim, calc.mean.trajectory)

  # construct column names to select
  mse.cols <- unname(sapply(estimators, construct.cols, pos.part = TRUE))
  # annoying little construction because no positive/base part
  # distinction for difference in means
  mse.cols[mse.cols == "mse.dm.pos.mean"] <- "mse.dm.mean"

  plot.data.wide <- bind_rows(exp.mean.trajectories) %>%
    dplyr::select(all_of(c("unit.id", "risk", mse.cols)))

  plot.data.long <- gen.plot.data.long(plot.data.wide)
  max.y <- quantile(log(plot.data.long$mse), 0.99, na.rm = TRUE)
  min.y <- quantile(log(plot.data.long$mse), 0.01, na.rm = TRUE)

  shrinkers <- c("dimmery", "stein.min", "bock")
  estimators <- c("di", "sm", "bk")

  panel.plots <- NULL

  # panel for each shrinker
  for (i in 1:length(shrinkers))
  {
    plot.data.shrinker <- plot.data.long %>%
      filter(risk %in% c(shrinkers[i], "neyman", "cr")) %>%
      filter(estimator %in% c(estimators[i], "dm"))

    # plot.data.long= plot.data.shrinker
    # plot results
    mse.path.shrinker.plot <- gen.mse.path.plot(
      plot.data.shrinker, log.mse = TRUE,
      max.y = max.y, min.y = min.y
    )
    panel.plots[[i]] <- mse.path.shrinker.plot
  }

  panel <- grid.arrange(grobs = panel.plots, ncol = 3)
  print(panel)

  # plot.filename <- paste0("plot_", run, "_log.png")
  # png(plot.filename)
  # print(panel)
  # dev.off()

  # ggsave(filename = paste0(simdir, plot.filename),
  #        panel,
  #        width = 24, height = 6)
}







grid.arrange(grobs = panel.plots, ncol = 3)
grid.arrange(grobs = panel.plots.test, ncol = 3)
