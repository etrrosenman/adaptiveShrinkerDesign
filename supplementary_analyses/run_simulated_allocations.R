rm(list = ls())

# --- Libraries / your code ---
suppressPackageStartupMessages({
  library(tidyverse)
  library(glue)
  library(ggplot2)
})

# Your project sources
library(expm)
Rcpp::sourceCpp("~/Documents/GitHub/adaptiveShrinkerDesign/R/sim_helpers_risk.cpp")
source("~/Documents/GitHub/adaptiveShrinkerDesign/R/sim_helpers_risk.R")
source("~/Documents/GitHub/adaptiveShrinkerDesign/R/sim_helpers.R")

# Helpers (the file above)
setwd("~/Documents/GitHub/adaptiveShrinkerDesign/supplementary_analyses/")
source("sim_alloc_batch_helpers.R")

# -----------------------------
# Output folder
# -----------------------------
out_dir <- "sim_alloc_plots"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# Judicious scenario grid
# -----------------------------
# Two K's, mostly one N (plus one larger N sanity check),
# two hetero levels, three control regimes, three SNR levels.
K_vals <- c(6, 10)
N_vals <- c(1000, 2000)     # if you really want fewer, drop 2000
hetero_vals <- c("low", "high")
control_vals <- c("balanced", "low", "high")
delta_vals <- c(0, 0.5, 1.0)

# Replicates per cell (small, so you can pick representative plots)
n_rep <- 2

grid <- expand.grid(
  K = K_vals,
  N = N_vals,
  hetero = hetero_vals,
  control_regime = control_vals,
  delta = delta_vals,
  rep = 1:n_rep,
  stringsAsFactors = FALSE
) %>%
  as_tibble() %>%
  mutate(seed = 10000 + row_number())

# -----------------------------
# Run
# -----------------------------
meta <- vector("list", nrow(grid))

for (i in seq_len(nrow(grid))) {
  row <- grid[i, ]
  
  K <- row$K
  N <- row$N
  hetero <- row$hetero
  control_regime <- row$control_regime
  delta <- row$delta
  seed <- row$seed
  
  # Generate V profile + neyman + mu with target delta
  V <- make_V_profile(K, hetero = hetero, control_regime = control_regime, seed = seed)
  neyman <- neyman_alloc(N, V, K)
  mu <- make_mu_for_delta(V, neyman, K, delta_target = delta, seed = seed + 1)
  
  # Solve allocations
  alloc_list <- solve_allocations_one(K, N, V, mu, verbose = FALSE)
  
  # Plot
  tag <- scenario_tag(K, N, hetero, control_regime, delta, seed)
  title <- glue("Oracle allocations: K={K}, N={N}")
  subtitle <- glue("hetero={hetero}, control={control_regime}, delta={delta}")
  
  p <- plot_allocations(alloc_list, K, title = title, subtitle = subtitle)
  
  # Save camera-ready
  # ggsave(
  #   filename = file.path(out_dir, glue("{tag}.pdf")),
  #   plot = p,
  #   width = 7.0, height = 3.4, units = "in", dpi = 300
  # )
  ggsave(
    filename = file.path(out_dir, glue("{tag}.png")),
    plot = p,
    width = 7.0, height = 4.2, units = "in", dpi = 300
  )
  
  # Store metadata + a few useful summary stats
  meta[[i]] <- tibble(
    tag = tag,
    K = K, N = N,
    hetero = hetero,
    control_regime = control_regime,
    delta = delta,
    seed = seed,
    n0_neyman = alloc_list$neyman[1],
    n0_bock = alloc_list$bock[1],
    n0_sure_min = alloc_list$stein.min[1],
    n0_dimmery = alloc_list$dimmery[1],
    V0 = V[1],
    Vk_min = min(V[-1]),
    Vk_max = max(V[-1]),
    Vk_ratio = max(V[-1]) / min(V[-1])
  )
  
  message(glue("[{i}/{nrow(grid)}] saved {tag}"))
}

meta_df <- bind_rows(meta)
write_csv(meta_df, file.path(out_dir, "metadata.csv"))

message(glue("Done. Plots + metadata saved to: {out_dir}"))
