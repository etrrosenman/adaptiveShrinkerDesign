##################################################################
# evaluate a simulation that has already been run
# examples: re-generate the plot
# create a multi-panel plot by assignment method
##################################################################

library(here)
library(patchwork)
library(tidyverse)
library(RColorBrewer)
library(gridExtra)

############################
# get the file location
############################

codedir <- here::here()
simdir <- here::here("out")

############################
# load necessary functions
############################

source(paste0(codedir, "/R/sim_functions.R"))
source(paste0(codedir, "/R/sim_helpers.R"))
source(paste0(codedir, "/R/sim_helpers_risk.R"))
source(paste0(codedir, "/R/sim_plots.R"))

get.run.from.outdir <- function(outdir)
{
  files <- list.files(outdir)
  params.file.path <- files[grepl("^params_.*\\.rds$", files)]

  if (length(params.file.path) == 0)
  {
    stop(paste("No params_*.rds file found in", outdir))
  }

  if (length(params.file.path) > 1)
  {
    params.info <- file.info(file.path(outdir, params.file.path))
    params.file.path <- params.file.path[which.max(params.info$mtime)]
  }

  sub("^params_(.*)\\.rds$", "\\1", params.file.path)
}

get.params.set.from.outdir <- function(outdir)
{
  basename(normalizePath(outdir, winslash = "/", mustWork = FALSE))
}

generate.panel.plot <- function(outdir, plot.index = NULL, plot.pos.part = NULL)
{
  run <- get.run.from.outdir(outdir)
  params.set <- get.params.set.from.outdir(outdir)

  params.file <- file.path(outdir, paste0("params_", run, ".rds"))
  params <- readRDS(params.file)

  if (is.null(plot.pos.part))
  {
    if (is.null(params$plot.pos.part))
    {
      plot.pos.part <- TRUE
    } else
    {
      plot.pos.part <- params$plot.pos.part
    }
  }

  sims.filename <- file.path(outdir, paste0("sim_", run, ".rds"))
  sim <- readRDS(sims.filename)

  # calculate mean MSE trajectory across iteration runs
  exp.mean.trajectories <- lapply(sim, calc.mean.trajectory)

  estimators <- c("sm", "bk", "di", "dm")

  # construct column names to select
  mse.cols <- construct.plot.cols(estimators, pos.part = plot.pos.part)

  plot.data.wide <- bind_rows(exp.mean.trajectories) %>%
    dplyr::select(all_of(c("unit.id", "risk", mse.cols)))

  plot.data.long <- gen.plot.data.long(plot.data.wide)
  burn.in <- params$b1
  if (is.null(burn.in)) { burn.in <- 100 }

  plot.data.for.limits <- plot.data.long %>%
    filter(unit.id > burn.in,
           mse > 0)

  max.y <- max(plot.data.for.limits$mse, na.rm = TRUE)
  min.y <- min(plot.data.for.limits$mse, na.rm = TRUE)
  # max.y <- quantile(log(plot.data.long$mse), 0.98, na.rm = TRUE)
  # min.y <- quantile(log(plot.data.long$mse), 0.02, na.rm = TRUE)

  shrinkers <- c("stein.min", "dimmery","bock")
  estimators <- c("sm", "di", "bk")

  panel.plots <- NULL

  # panel for each shrinker
  for (j in 1:length(shrinkers))
  {
    plot.data.shrinker <- plot.data.long %>%
      filter(risk %in% c(shrinkers[j], "neyman", "cr")) %>%
      filter(estimator %in% c(estimators[j], "dm"))

    # plot results
    mse.path.shrinker.plot <- gen.mse.path.plot(
      plot.data.shrinker, log.mse = TRUE,
      max.y = max.y, min.y = min.y,
      warm.up = burn.in,
      burn.in = burn.in
    )
    panel.plots[[j]] <- mse.path.shrinker.plot
  }

  panel <- grid.arrange(grobs = panel.plots, ncol = 3)

  plot.name <- paste0(params.set, ".png")
  plot.filename <- file.path(outdir, plot.name)
  ggsave(filename = plot.filename,
         panel,
         width = 14, height = 3.5)

  return(plot.filename)
}

generate.panel.plots <- function(outgroupdir = NULL, outdir.list = NULL,
                                 copy.to.all.plots = TRUE,
                                 plot.pos.part = NULL)
{
  if (is.null(outdir.list))
  {
    if (is.null(outgroupdir))
    {
      stop("Provide either outgroupdir or outdir.list")
    }

    outdir.list <- list.dirs(here::here("out", outgroupdir), recursive = FALSE)
    outdir.list <- outdir.list[!grepl("all_plots", outdir.list)]
  }

  plot.files <- purrr::map2_chr(
    outdir.list,
    seq_along(outdir.list),
    ~generate.panel.plot(.x, plot.index = .y,
                         plot.pos.part = plot.pos.part)
  )

  if (copy.to.all.plots && !is.null(outgroupdir))
  {
    all.plots.dir <- here::here("out", outgroupdir, "all_plots")
    if (!dir.exists(all.plots.dir))
    {
      dir.create(all.plots.dir, recursive = TRUE)
    }

    file.copy(
      from = plot.files,
      to = file.path(all.plots.dir, basename(plot.files)),
      overwrite = TRUE
    )
  }

  return(plot.files)
}

if (identical(environment(), globalenv()) && !exists("called.from.simulations"))
{
  generate.panel.plots(outgroupdir = "11Jun")
}
