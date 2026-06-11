##################################################################
# evaluate a simulation that has already been run
# examples: re-generate the plot
# create a multi-panel plot by assignment method
##################################################################

library(here)
library(MASS)
library(patchwork)
library(purrr)
library(tidyverse)
library(Rcpp)
library(expm)
library(RColorBrewer)
library(gridExtra)

############################
# get the file location
############################

codedir <- here::here()
simdir <- here::here("out")

outgroupdir <- "11Jun"
outdir.list <- list.dirs(here::here("out", outgroupdir))
# automatically includes itself as directory, so remove that
outdir.list <- outdir.list[-1]
outdir.list <- outdir.list[!grepl("all plots", outdir.list)]

############################
# load necessary functions
############################

source(paste0(codedir, "/R/sim_functions.R"))
source(paste0(codedir, "/R/sim_helpers.R"))
source(paste0(codedir, "/R/sim_helpers_risk.R"))
source(paste0(codedir, "/R/sim_plots.R"))

plot.files <- NULL

for (outdir in outdir.list)
{
  # outdir <- outdir.list[1]

  # file list
  files <- list.files(outdir)
  params.files <- files[grep("params", files)]

  for (file in params.files)
  {
    # file <- params.files[1]

    # extract run
    run <- substr(file, 8, 22)

    # parameters
    params.filename <- paste0(outdir, "/params_", run, ".rds")
    params <- readRDS(params.filename)

    # title for plot
    # annotate1 <- paste("K = ", params$K)
    # annotate2 <- paste("Omega = ", "\n",
    #                    paste(round(diag(params$Omega), 0), collapse = ","))
    # annotate.text <- paste(annotate1, "\n", annotate2)

    sims.filename <- paste0(outdir, "/sim_", run, ".rds")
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
    max.y <- quantile(log(plot.data.long$mse), 0.98, na.rm = TRUE)
    min.y <- quantile(log(plot.data.long$mse), 0.02, na.rm = TRUE)

    shrinkers <- c("stein.min", "dimmery","bock")
    estimators <- c("sm", "di", "bk")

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

    plot.name <- paste0("plot_", run, "_panel.png")
    plot.filename <- paste0(outdir, "/", plot.name)
    ggsave(filename = plot.filename,
           panel,
           width = 14, height = 3.5)

    plot.files <- c(plot.files, plot.filename)
  }
}

if (!dir.exists(here::here("out", outgroupdir, "all plots")))
{
  dir.create(here::here("out", outgroupdir, "all plots"))
}

# copy all plots to a single folder
for (file in plot.files)
{
  plot.name <- substr(file, nchar(file) - 29, nchar(file))
  file.copy(from = file, to = paste0(here::here("out", outgroupdir, "all plots"), "/", plot.name))
}




