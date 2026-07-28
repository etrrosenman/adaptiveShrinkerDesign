# -----------------------------
# Run oracle allocation simulations
#
# Figure 1-3
#
# last updated: July 2026
# -----------------------------

rm(list = ls())

library(expm)
library(ggplot2)
library(glue)
library(here)
library(RColorBrewer)
library(tidyverse)

# -----------------------------
# KH paths
# -----------------------------

Rcpp::sourceCpp(here::here("R", "sim_helpers_risk.cpp"))
source(here::here("R","sim_helpers_risk.R"))
source(here::here("R", "sim_helpers.R"))

# source the helper functions and constants
source(here::here("supplementary_analyses", "sim_alloc_batch_helpers.R"))
source(here::here("supplementary_analyses", "data_gen_helpers.R"))
source(here::here("supplementary_analyses", "constants.R"))

# -----------------------------
# ER paths
# -----------------------------

# Rcpp::sourceCpp("~/Documents/GitHub/adaptiveShrinkerDesign/R/sim_helpers_risk.cpp")
# source("~/Documents/GitHub/adaptiveShrinkerDesign/R/sim_helpers_risk.R")
# source("~/Documents/GitHub/adaptiveShrinkerDesign/R/sim_helpers.R")

# source the helper functions and constants
# setwd("~/Documents/GitHub/adaptiveShrinkerDesign/supplementary_analyses/")
# source("sim_alloc_batch_helpers.R")
# source("data_gen_helpers.R")
# source("Constants.R")

# create the output folder
# Keep the paired-variance rerun separate from the earlier unpaired outputs.
out_dir <- here::here("supplementary_analyses", "sim_alloc_plots_paired_V")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

#############################################
##         build the scenario grid         ##
#############################################

grid <- expand.grid(
  K = K_vals,
  control_regime = control_vals,
  kappa = kappa_vals,
  tau_shape = tau_shapes,
  rep = 1:n_rep,
  stringsAsFactors = FALSE
) %>%
  as_tibble() %>%
  filter(kappa != 0 | tau_shape == tau_shapes[1]) %>%
  mutate(
    N = N_fixed,
    hetero = hetero_fixed,
    # Reuse the same variance profile across kappa/tau-shape rows within
    # each (K, control_regime) setting.  Signal generation remains row-specific.
    V_seed = 10000L + 100L * match(K, K_vals) +
      match(control_regime, control_vals),
    mu_seed = 20000L + row_number()
  )

###############################################
##            run the simulations            ##
###############################################

meta <- vector("list", nrow(grid))

for (i in seq_len(nrow(grid))) {

  row <- grid[i, ]

  K <- row$K
  N <- row$N
  control_regime <- row$control_regime
  hetero <- row$hetero
  kappa <- row$kappa
  tau_shape <- row$tau_shape
  V_seed <- row$V_seed
  mu_seed <- row$mu_seed

  # Generate V + Neyman + mu
  V <- make_V_profile(K, hetero = hetero, control_regime = control_regime, seed = V_seed)
  V <- c(V[1], sort(V[-1], decreasing = FALSE)) # sort V so we can interrogate effects

  neyman <- neyman_alloc(N, V, K)
  mu <- make_mu_for_kappa_shape(V, neyman, K, kappa_target = kappa, tau_shape = tau_shape, seed = mu_seed)

  # Solve allocations
  message(glue("[{i}/{nrow(grid)}] solving: K={K}, ctrl={control_regime}, kappa={kappa}, shape={tau_shape}, V_seed={V_seed}, mu_seed={mu_seed}"))
  alloc_list <- solve_allocations_one(K, N, V, mu, verbose = FALSE)

  # Plot
  tag <- if (kappa == 0) {
    glue("K{K}_ctrl-{control_regime}_kappa-{kappa}")
  } else {
    glue("K{K}_ctrl-{control_regime}_kappa-{kappa}_shape-{tau_shape}")
  }
  title <- glue("Oracle allocations: K = {K}, N = {N}")
  subtitle <- if (kappa == 0) {
    glue("control-regime = {control_regime}, kappa = {kappa}")
  } else {
    glue("control-regime = {control_regime}, kappa = {kappa}, shape = {tau_shape}")
  }

  p <- plot_allocations(alloc_list, K, title = title, subtitle = subtitle)

  # ggsave(
  #   filename = file.path(out_dir, glue("{tag}.pdf")),
  #   plot = p,
  #   width = 7.0, height = 3.4, units = "in", dpi = 300
  # )

  ggsave(
    filename = file.path(out_dir, paste0("oracle_", glue("{tag}.png"))),
    plot = p,
    width = 7.0, height = 3.4, units = "in", dpi = 300
  )

  # -----------------------------
  # Metadata + summaries
  # -----------------------------
  ney_sum <- alloc_summaries(alloc_list$neyman, V, K) %>%
    rename_with(~paste0("neyman_", .x))
  bck_sum <- alloc_summaries(alloc_list$bock, V, K) %>%
    rename_with(~paste0("bock_", .x))
  smr_sum <- alloc_summaries(alloc_list$stein.min, V, K) %>%
    rename_with(~paste0("suremin_", .x))
  dim_sum <- alloc_summaries(alloc_list$dimmery, V, K) %>%
    rename_with(~paste0("dimmery_", .x))

  # True arm-1 allocations (arm 0 = control, arm 1 = first treatment)
  # IMPORTANT: assumes alloc vectors are length K+1 with indices 1:(K+1)
  # where index 1 is control, index 2 is treatment arm 1, ...
  get_n1 <- function(a) as.integer(a[2])

  neyman_n1  <- get_n1(alloc_list$neyman)
  bock_n1    <- get_n1(alloc_list$bock)
  suremin_n1 <- get_n1(alloc_list$stein.min)
  dimmery_n1 <- get_n1(alloc_list$dimmery)

  # Also store the full allocation vectors in long form (best for tables/plots)
  alloc_df_i <- tibble(
    tag = tag,
    K = K, N = N,
    hetero = hetero,
    control_regime = control_regime,
    kappa = kappa,
    tau_shape = tau_shape,
    V_seed = V_seed,
    mu_seed = mu_seed
  ) %>%
    tidyr::crossing(
      method = c("neyman", "bock", "sure_min", "dimmery"),
      arm = 0:K
    ) %>%
    mutate(
      n = dplyr::case_when(
        method == "neyman"   ~ as.integer(alloc_list$neyman[arm + 1]),
        method == "bock"     ~ as.integer(alloc_list$bock[arm + 1]),
        method == "sure_min" ~ as.integer(alloc_list$stein.min[arm + 1]),
        method == "dimmery"  ~ as.integer(alloc_list$dimmery[arm + 1]),
        TRUE ~ NA_integer_
      ),
      n_share = n / N
    )

  # Scenario-level metadata row (this is what ends up in metadata.csv)
  meta[[i]] <- tibble(
    tag = tag,
    K = K, N = N,
    hetero = hetero,
    control_regime = control_regime,
    kappa = kappa,
    tau_shape = tau_shape,
    V_seed = V_seed,
    mu_seed = mu_seed,
    V0 = V[1],
    Vk_min = min(V[-1]),
    Vk_max = max(V[-1]),
    Vk_ratio = max(V[-1]) / min(V[-1])
  ) %>%
    bind_cols(ney_sum, bck_sum, smr_sum, dim_sum) %>%
    mutate(
      # Useful contrasts: how much each design shifts control vs Neyman
      dn0_bock = bock_n0 - neyman_n0,
      dn0_suremin = suremin_n0 - neyman_n0,
      dn0_dimmery = dimmery_n0 - neyman_n0,

      # NEW: true arm-1 allocations and deltas (relative to Neyman)
      neyman_n1 = neyman_n1,
      bock_n1 = bock_n1,
      suremin_n1 = suremin_n1,
      dimmery_n1 = dimmery_n1,
      dn1_bock = bock_n1 - neyman_n1,
      dn1_suremin = suremin_n1 - neyman_n1,
      dn1_dimmery = dimmery_n1 - neyman_n1
    )

  # Save the long allocation data incrementally
  # (so you don't lose it if interrupted)
  # (optional but robust)
  alloc_path <- file.path(out_dir, "allocations_long.csv")
  if (!file.exists(alloc_path)) {
    readr::write_csv(alloc_df_i, alloc_path)
  } else {
    readr::write_csv(alloc_df_i, alloc_path, append = TRUE)
  }

}

meta_df <- bind_rows(meta)
write_csv(meta_df, file.path(out_dir, "metadata.csv"))

message(glue("Done. Plots + metadata saved to: {out_dir}"))
