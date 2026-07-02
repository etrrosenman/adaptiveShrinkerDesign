##################################################################
# evaluate a simulation that has already been run
# examples: re-generate the plot
# create a multi-panel plot by assignment method
##################################################################

library(gridExtra)
library(here)
library(patchwork)
library(RColorBrewer)
library(tidyverse)


############################
# get the file location
############################

codedir <- here::here()
simdir <- here::here("out")

outgroupdir <- "17Jun"
outdir.list <- list.dirs(here::here("out", outgroupdir))
# automatically includes itself as directory, so remove that
outdir.list <- outdir.list[-1]
outdir.list <- outdir.list[!grepl("all_plots", outdir.list)]

############################
# load necessary functions
############################

source(paste0(codedir, "/R/sim_functions.R"))
source(paste0(codedir, "/R/sim_helpers.R"))
source(paste0(codedir, "/R/sim_helpers_risk.R"))
source(paste0(codedir, "/R/sim_plots.R"))

plot.files <- NULL

for (i in 1:length(outdir.list))
{
  outdir <- outdir.list[i]
  print(outdir)

  # file list
  files <- list.files(outdir)

  # extract run
  params.file.path <- files[grep("params", files)]
  run <- substr(params.file.path, 8, 22)

  # parameters
  params.file <- paste0(outdir, "/params_", run, ".rds")
  params <- readRDS(params.file)

  # simulation run
  sims.filename <- paste0(outdir, "/sim_", run, ".rds")
  sim <- readRDS(sims.filename)

  # calculate mean MSE trajectory across iteration runs
  exp.mean.trajectories <- lapply(sim, calc.mean.trajectory)

  estimators <- c("sm", "bk", "di", "dm")

  # construct column names to select
  mse.cols <- unname(sapply(estimators, construct.cols, pos.part = TRUE))
  # annoying little construction because no positive/base part
  # distinction for difference in means
  mse.cols[mse.cols == "mse.dm.pos.mean"] <- "mse.dm.mean"

  plot.data.wide <- bind_rows(exp.mean.trajectories) %>%
    dplyr::select(all_of(c("unit.id", "risk", mse.cols)))

  plot.data.long <- gen.plot.data.long(plot.data.wide)
  max.y <- max(log(plot.data.long$mse), na.rm = TRUE)
  min.y <- min(log(plot.data.long$mse), na.rm = TRUE)
  # max.y <- quantile(log(plot.data.long$mse), 0.98, na.rm = TRUE)
  # min.y <- quantile(log(plot.data.long$mse), 0.02, na.rm = TRUE)

  shrinkers <- c("steinmin", "dimmery","bock")
  estimators <- c("sm", "di", "bk")

  panel.plots <- NULL

  # panel for each shrinker
  for (j in 1:length(shrinkers))
  {
    plot.data.shrinker <- plot.data.long %>%
      filter(risk %in% c(shrinkers[j], "neyman", "cr")) %>%
      filter(estimator %in% c(estimators[j], "dm"))

    # plot.data.long= plot.data.shrinker

    # plot results
    mse.path.shrinker.plot <- gen.mse.path.plot(
        plot.data.shrinker, log.mse = TRUE,
        max.y = max.y, min.y = min.y
      )
      panel.plots[[j]] <- mse.path.shrinker.plot
    }

    panel <- grid.arrange(grobs = panel.plots, ncol = 3)

    # make sure names are unique
    plot.name <- paste0("plot_", run, "_panel_", i, ".png")
    plot.filename <- paste0(outdir, "/", plot.name)
    ggsave(filename = plot.filename,
           panel,
           width = 14, height = 3.5)

    plot.files <- c(plot.files, plot.filename)
}

if (!dir.exists(here::here("out", outgroupdir, "all_plots")))
{
  dir.create(here::here("out", outgroupdir, "all_plots"))
}

extract.plot.name <- function(file) {
  substr(file, nchar(file) - 31, nchar(file))
}

# copy all plots to a single folder
for (i in 1:length(plot.files))
{
  file <- plot.files[i]
  plot.name <- extract.plot.name(file)
  # destination
  dest <- paste0(here::here("out", outgroupdir, "all_plots"), "/", plot.name)
  file.copy(from = file, to = dest)
}




