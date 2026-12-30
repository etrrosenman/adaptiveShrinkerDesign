##################################################################
# evaluate a simulation that has already been run
# create a table summarising the output
##################################################################

library(here)
library(MASS)
library(purrr)
library(tidyverse)
library(Rcpp)
library(expm)
library(RColorBrewer)
library(gridExtra)

############################
# change these settings
############################

outgroupdir <- "12Dec30"

############################
# get the file location
############################

codedir <- here::here()
simdir <- here::here("out")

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

  estimators <- c("sm", "bk", "di", "dm")

  # construct column names to select
  mse.cols <- unname(sapply(estimators, construct.cols, pos.part = TRUE))
  # annoying little construction because no positive/base part
  # distinction for difference in means
  mse.cols[mse.cols == "mse.dm.pos.mean"] <- "mse.dm.mean"

  table.data.wide <- bind_rows(exp.mean.trajectories) %>%
    dplyr::select(all_of(c("unit.id", "risk", mse.cols)))

  table.data.long <- gen.plot.data.long(table.data.wide)

  # extract params
  kappa <- as.character(params$kappa)
  controlregime <- params$controlregime
  taushape <- params$taushape
  dist <- params$dist

  sim.summary <- table.data.long %>%
    group_by(risk, estimator) %>%
    summarise(unit1000 = mse[unit.id == 1000],
              mean1000 = mean(mse[unit.id >= 1000], na.rm = TRUE)) %>%
    mutate(kappa = kappa,
           controlregime = controlregime,
           taushape = taushape,
           dist = dist,
           K = params$K)

  all.results <- bind_rows(all.results, sim.summary)
}

table.results <- all.results %>%
  relocate(K, controlregime, taushape, kappa, dist) %>%
  arrange(K, controlregime, kappa, taushape, dist) %>%
  mutate(unit1000 = round(unit1000, 4),
         mean1000 = round(mean1000, 4)) %>%
  filter(
    risk == "cr" & estimator == "dm" |
    risk == "neyman" & estimator == "dm" |
    risk == "bock" & estimator == "bk" |
    risk == "dimmery" & estimator == "di" |
    risk == "steinmin" & estimator == "sm") %>%
  mutate(risk = recode_values(risk,
           "bock" ~ "Bock",
           "dimmery" ~ "Dimmery",
           "steinmin" ~ "SURE-min",
           "cr" ~ "Complete randomization",
           "neyman" ~ "Neyman")) %>%
  mutate(estimator = recode_values(estimator,
          "bk" ~ "Bock",
          "di" ~ "Dimmery",
          "sm" ~ "SURE-min",
          "dm" ~ "Diff-in-means"))

table.wide <- table.results %>%
  pivot_wider(id_cols = c(K, controlregime, taushape, kappa, dist),
              names_from = c(risk),
              values_from = c(unit1000, mean1000)) %>%
  relocate(`unit1000_Complete randomization`,
             .after = dist) %>%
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

if (!dir.exists(here::here("out", outgroupdir, "all_plots")))
{
  dir.create(here::here("out", outgroupdir, "all_plots"))
}


saveRDS(all.results,
        paste0(here::here("out", outgroupdir, "all_plots"),
               "/", "results_raw.rds"))

saveRDS(table.wide,
        paste0(here::here("out", outgroupdir, "all_plots"),
               "/", "results_table.rds"))

library(knitr)
table.wide.main <- table.wide %>%
  dplyr::select(!dist)
kable(table.wide.main, format = "latex", booktabs = TRUE)

# for distribution table
table.wide.dist <- table.wide %>%
  dplyr::select(!c(K, controlregime, taushape, kappa))
kable(table.wide.dist, format = "latex", booktabs = TRUE)


# all.results %>%
#   filter(
#     risk == "cr" & estimator == "dm" |
#       risk == "neyman" & estimator == "dm" |
#       risk == "bock" & estimator == "bk" |
#       risk == "dimmery" & estimator == "di" |
#       risk == "steinmin" & estimator == "sm")  %>%
#   filter(K == 9 & controlregime == "low" &
#          kappa == 0 & taushape == "sparse")
