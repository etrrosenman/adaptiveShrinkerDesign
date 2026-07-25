##################################################################
# evaluate a simulation that has already been run
# create a table summarising the output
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

outgroupdir <- "16Jul"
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

all.results <- NULL

print(outdir.list)

for (i in 1:length(outdir.list))
{
  # i <- 1
  print(paste(i, "of", length(outdir.list)))
  outdir <- outdir.list[i]
  print(outdir)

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

    # simulation run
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

    # extract params
    kappa <- substr(strsplit(sims.filename, "Kappa")[[1]][2], 2, 2)
    controlregime <- ifelse(
      substr(strsplit(sims.filename, "V")[[1]][2], 2, 2) == "h",
      "high", "low"
    )
    taushape <- ifelse(
      substr(strsplit(sims.filename, "Tau")[[1]][2], 2, 2) == "d",
      "dense", "sparse"
    )

    sim.summary <- plot.data.long %>%
      group_by(risk, estimator) %>%
      summarise(unit1000 = mse[unit.id == 1000],
                mean1000 = mean(mse[unit.id >= 1000], na.rm = TRUE)) %>%
      mutate(kappa = kappa,
             controlregime = controlregime,
             taushape = taushape,
             K = params$K)

    all.results <- bind_rows(all.results, sim.summary)
  }
}

table.results <- all.results %>%
  relocate(K, controlregime, taushape, kappa) %>%
  arrange(K, controlregime, kappa, taushape) %>%
  mutate(unit1000 = round(unit1000, 2),
         mean1000 = round(mean1000, 2)) %>%
  filter(
    risk == "cr" & estimator == "dm" |
    risk == "neyman" & estimator == "dm" |
    risk == "bock" & estimator == "bk" |
    risk == "dimmery" & estimator == "di" |
    risk == "steinmin" & estimator == "sm") %>%
  mutate(risk = case_match(risk,
           "bock" ~ "Bock",
           "dimmery" ~ "Dimmery",
           "steinmin" ~ "SURE-min",
           "cr" ~ "Complete randomization",
           "neyman" ~ "Neyman")) %>%
  mutate(estimator = case_match(estimator,
          "bk" ~ "Bock",
          "di" ~ "Dimmery",
          "sm" ~ "SURE-min",
          "dm" ~ "Diff-in-means"))

table.wide <- table.results %>%
  pivot_wider(id_cols = c(K, controlregime, taushape, kappa),
              names_from = c(risk),
              values_from = c(unit1000, mean1000)) %>%
  relocate(`unit1000_Complete randomization`,
             .after = kappa) %>%
  relocate(`unit1000_Neyman`,
             .after = `unit1000_Complete randomization`) %>%
  relocate(`unit1000_Bock`,
             .after = `unit1000_Neyman`) %>%
  relocate(`unit1000_SURE-min`,
           .after = `unit1000_Bock`) %>%
  relocate(`unit1000_Dimmery`,
           .after = `unit1000_SURE-min`) %>%
  relocate(`mean1000_Complete randomization`,
             .after = `unit1000_Dimmery`) %>%
  relocate(`mean1000_Neyman`,
             .after = `mean1000_Complete randomization`) %>%
  relocate(`mean1000_Bock`,
             .after = `mean1000_Neyman`) %>%
  relocate(`mean1000_SURE-min`,
             .after = `mean1000_Bock`) %>%
  relocate(`mean1000_Dimmery`,
             .after = `mean1000_SURE-min`)

head(table.wide)


saveRDS(all.results,
        paste0(here::here("out", outgroupdir, "all plots"),
               "/", "results_raw.rds"))

saveRDS(table.wide,
        paste0(here::here("out", outgroupdir, "all plots"),
               "/", "results_table.rds"))

library(knitr)
kable(table.wide, format = "latex")




