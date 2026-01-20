rm(list = ls())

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

# Helpers (same file you used before)
# If you rely on setwd in your workflow, keep it; otherwise use an explicit path.
# setwd("~/Documents/GitHub/adaptiveShrinkerDesign/supplementary_analyses/")
source("sim_alloc_batch_helpers.R")

# -----------------------------
# Output folder
# -----------------------------
out_dir <- "sim_alloc_plots_2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# Fixed simulation choices
# -----------------------------
N_fixed <- 1000
K_vals <- c(6, 10)

# Keep control regimes; drop hetero as a factor (fix at one level)
control_vals <- c("low", "balanced", "high")

# New delta grid
delta_vals <- c(0, 2, 4, 8)

# Two tau shapes
tau_shapes <- c("dense", "sparse_highV")

# Small replication so you can pick representative examples
n_rep <- 2

# Choose a single hetero level to hold fixed:
# - "low" gives near-homoscedastic active arms
# - "high" gives a realistic spread without making it a factor in the study
hetero_fixed <- "high"

# -----------------------------
# Helper: generate mu (mu0, tau_1..tau_K) at target delta with a chosen shape
# delta is computed w.r.t. Sigma at the Neyman allocation (same as before).
# -----------------------------
make_mu_for_delta_shape <- function(V, n_neyman, K, delta_target, tau_shape, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  mu0 <- 0
  if (delta_target == 0) return(c(mu0, rep(0, K)))
  
  Sigma <- sigma_from_alloc(n_neyman, V, K)
  Sinv <- solve(Sigma)
  
  # Construct direction u (length K) based on shape
  if (tau_shape == "dense") {
    u <- rnorm(K)
  } else if (tau_shape == "sparse_highV") {
    # Put signal on the 2 highest-variance active arms
    top_idx <- order(V[-1], decreasing = TRUE)[1:min(2, K)]
    u <- rep(0, K)
    u[top_idx] <- rnorm(length(top_idx))
  } else {
    stop("Unknown tau_shape: ", tau_shape)
  }
  
  # Normalize direction; guard against pathological all-zeros
  if (sum(u^2) == 0) u[1] <- 1
  u <- u / sqrt(sum(u^2))
  
  # Scale to hit delta_target: delta = tau^T Sinv tau
  quad <- as.numeric(t(u) %*% Sinv %*% u)
  scale <- sqrt(delta_target / quad)
  tau <- scale * u
  
  c(mu0, tau)
}

# -----------------------------
# Helper: per-design allocation summaries (helps identify "drivers")
# -----------------------------
alloc_summaries <- function(n, V, K) {
  # n includes control in slot 1; treatments in slots 2..K+1
  n0 <- n[1]
  nt <- n[-1]
  Vk <- V[-1]
  
  tibble(
    n0 = n0,
    n0_share = n0 / sum(n),
    treat_min = min(nt),
    treat_max = max(nt),
    treat_range = max(nt) - min(nt),
    # How strongly allocations track variances across treatment arms
    corr_n_V = suppressWarnings(cor(nt, Vk))
  )
}

# -----------------------------
# Scenario grid
# -----------------------------
grid <- expand.grid(
  K = K_vals,
  control_regime = control_vals,
  delta = delta_vals,
  tau_shape = tau_shapes,
  rep = 1:n_rep,
  stringsAsFactors = FALSE
) %>%
  as_tibble() %>%
  mutate(
    N = N_fixed,
    hetero = hetero_fixed,
    seed = 20000 + row_number()
  )

# -----------------------------
# Run
# -----------------------------
meta <- vector("list", nrow(grid))

for (i in seq_len(nrow(grid))) {
  row <- grid[i, ]
  
  K <- row$K
  N <- row$N
  control_regime <- row$control_regime
  hetero <- row$hetero
  delta <- row$delta
  tau_shape <- row$tau_shape
  seed <- row$seed
  
  # Generate V + Neyman + mu
  V <- make_V_profile(K, hetero = hetero, control_regime = control_regime, seed = seed)
  neyman <- neyman_alloc(N, V, K)
  mu <- make_mu_for_delta_shape(V, neyman, K, delta_target = delta, tau_shape = tau_shape, seed = seed + 1)
  
  # Solve allocations
  message(glue("[{i}/{nrow(grid)}] solving: K={K}, ctrl={control_regime}, delta={delta}, shape={tau_shape}, seed={seed}"))
  alloc_list <- solve_allocations_one(K, N, V, mu, verbose = FALSE)
  
  # Plot
  tag <- glue("K{K}_N{N}_ctrl-{control_regime}_delta-{delta}_shape-{tau_shape}_seed{seed}")
  title <- glue("Oracle allocations: K={K}, N={N}")
  subtitle <- glue("control={control_regime}, delta={delta}, shape={tau_shape} (hetero fixed)")
  
  p <- plot_allocations(alloc_list, K, title = title, subtitle = subtitle)
  
  ggsave(
    filename = file.path(out_dir, glue("{tag}.pdf")),
    plot = p,
    width = 7.0, height = 3.4, units = "in", dpi = 300
  )
  ggsave(
    filename = file.path(out_dir, glue("{tag}.png")),
    plot = p,
    width = 7.0, height = 3.4, units = "in", dpi = 300
  )
  
  # Metadata + summaries
  ney_sum <- alloc_summaries(alloc_list$neyman, V, K) %>% rename_with(~paste0("neyman_", .x))
  bck_sum <- alloc_summaries(alloc_list$bock, V, K) %>% rename_with(~paste0("bock_", .x))
  smr_sum <- alloc_summaries(alloc_list$stein.min, V, K) %>% rename_with(~paste0("suremin_", .x))
  dim_sum <- alloc_summaries(alloc_list$dimmery, V, K) %>% rename_with(~paste0("dimmery_", .x))
  
  meta[[i]] <- tibble(
    tag = tag,
    K = K, N = N,
    hetero = hetero,
    control_regime = control_regime,
    delta = delta,
    tau_shape = tau_shape,
    seed = seed,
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
      dn0_dimmery = dimmery_n0 - neyman_n0
    )
  
  message(glue("  saved {tag}"))
}

meta_df <- bind_rows(meta)
write_csv(meta_df, file.path(out_dir, "metadata.csv"))

message(glue("Done. Plots + metadata saved to: {out_dir}"))
