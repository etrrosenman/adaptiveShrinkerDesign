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

options(scipen = 999)

############################
# change these settings
############################

outgroupdir <- "07Jul24"
custom.scale <- TRUE

############################
# get the file location
############################

codedir <- here::here()
simdir <- here::here("out")

outdir.list <- list.dirs(here::here("out", outgroupdir))
# automatically includes itself as directory, so remove that
outdir.list <- outdir.list[-1]
outdir.list <- outdir.list[!grepl("all_plots", outdir.list)]
outdir.list <- outdir.list[!grepl("plots_archive", outdir.list)]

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
  print(paste(i, "of", length(outdir.list)))
  outdir <- outdir.list[i]
  print(outdir)

  # params set
  params.set <- str_split(outdir, "/")
  params.set <- params.set[[1]][length(params.set[[1]])]

  # file list
  files <- list.files(outdir)

  # extract simulations
  sim.files <- files[grep("sim", files)]

  # parameters
  # they should be the same for all simulations, so grab the first one
  params.files <- files[grep("params", files)]
  params.file <- paste0(outdir, "/", params.files[1])
  params <- readRDS(params.file)

  sims <- list()

  # collect together all the simulations
  for (j in 1:length(sim.files))
  {
    # j <- 1
    print(j)

    # simulation run
    sims.filename <- paste0(outdir, "/", sim.files[j])
    sims[[j]] <- readRDS(sims.filename)
  }

  # calculate mean MSE trajectory across iteration runs
  exp.mean.trajectories <- lapply(sims, calc.mean.trajectory)

  # construct column names to select
  estimators <- c("sm", "bk", "di", "dm")
  mse.cols <- unname(sapply(estimators, construct.cols, pos.part = TRUE))
  # annoying little construction because no positive/base part
  # distinction for difference in means
  mse.cols[mse.cols == "mse.dm.pos.mean"] <- "mse.dm.mean"

  plot.data.wide <- bind_rows(exp.mean.trajectories) %>%
    dplyr::select(all_of(c("unit.id", "risk", mse.cols)))

  plot.data.long <- gen.plot.data.long(plot.data.wide)

  # change scale for the most visible graphs to avoid too much white space
  # but also make sure they are all on the same scale
  if (custom.scale)
  {
    if (params$K == 6 & params$controlregime == "high")
    {
      max.y <- 500
      min.y <- 1
    } else if (params$K == 6 & params$controlregime == "low")
    {
      max.y <- 500
      min.y <- 0.1
    } else if (params$K == 9 & params$controlregime == "high")
    {
      max.y <- 1500
      min.y <- 0.1
    } else if (params$K == 9 & params$controlregime == "low")
    {
      max.y <- 500
      min.y <- 0.1
    } else if (params$K == 12 & params$controlregime == "high")
    {
      max.y <- 1500
      min.y <- 0.5
    } else if (params$K == 12 & params$controlregime == "low")
    {
      max.y <- 1500
      min.y <- 0.5
    } else
    {
      stop("Please provide custom scale values.")
    }
  } else
  # for everything else, just make sure all plots in same panel
  # are on the same scale
  {
    max.y <- max(plot.data.long$mse, na.rm = TRUE)
    #max.y <- quantile(plot.data.long$mse, 0.98, na.rm = TRUE)
    min.y <- min(plot.data.long$mse, na.rm = TRUE)
    #min.y <- quantile(plot.data.long$mse, 0.02, na.rm = TRUE)
  }

  shrinkers <- c("steinmin", "dimmery","bock")
  estimators <- c("sm", "di", "bk")

  panel.plots <- NULL

  # panel for each shrinker
  for (k in 1:length(shrinkers))
  {
    plot.data.shrinker <- plot.data.long %>%
      filter(risk %in% c(shrinkers[k], "neyman", "cr")) %>%
      filter(estimator %in% c(estimators[k], "dm"))

    # plot results
    mse.path.shrinker.plot <- gen.mse.path.plot(
      plot.data.shrinker, log.mse = TRUE,
      max.y = max.y, min.y = min.y
    )
    panel.plots[[k]] <- mse.path.shrinker.plot
  }

  panel <- grid.arrange(grobs = panel.plots, ncol = 3)

  # make sure names are unique
  plot.name <- paste0("rm_", params.set, "_panel.png")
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


# copy all plots to a single folder
for (i in 1:length(plot.files))
{
  file <- plot.files[i]
  plot.name <- str_split(file, "/")
  plot.name <- plot.name[[1]][length(plot.name[[1]])]
  # destination
  dest <- paste0(here::here("out", outgroupdir, "all_plots"), "/", plot.name)
  file.copy(from = file, to = dest, overwrite = TRUE)
}




