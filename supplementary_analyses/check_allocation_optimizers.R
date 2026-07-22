rm(list = ls())

library(tidyverse)
library(glue)
library(expm)
Rcpp::sourceCpp("~/Documents/GitHub/adaptiveShrinkerDesign/R/sim_helpers_risk.cpp")
source("~/Documents/GitHub/adaptiveShrinkerDesign/R/sim_helpers_risk.R")
source("~/Documents/GitHub/adaptiveShrinkerDesign/R/sim_helpers.R")

setwd("~/Documents/GitHub/adaptiveShrinkerDesign/supplementary_analyses/")
source("sim_alloc_batch_helpers.R")
source("data_gen_helpers.R")
source("Constants.R")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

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
    seed = 20000 + row_number()
  )

risk_fns <- list(
  bock = calc_bock_risk,
  sure_min = calc_stein_min_risk,
  dimmery = calc_dimmery_risk
)

n_continuous_starts <- 25L

checks <- vector("list", nrow(grid) * length(risk_fns))
idx <- 0L

for (i in seq_len(nrow(grid))) {
  row <- grid[i, ]

  K <- row$K
  N <- row$N
  control_regime <- row$control_regime
  hetero <- row$hetero
  kappa <- row$kappa
  tau_shape <- row$tau_shape
  seed <- row$seed

  V <- make_V_profile(K, hetero = hetero, control_regime = control_regime, seed = seed)
  V <- c(V[1], sort(V[-1], decreasing = FALSE))

  neyman <- neyman_alloc(N, V, K)
  mu <- make_mu_for_kappa_shape(V, neyman, K, kappa_target = kappa, tau_shape = tau_shape, seed = seed + 1)

  tag <- if (kappa == 0) {
    glue("K{K}_ctrl-{control_regime}_kappa-{kappa}")
  } else {
    glue("K{K}_ctrl-{control_regime}_kappa-{kappa}_shape-{tau_shape}")
  }

  for (risk_name in names(risk_fns)) {
    idx <- idx + 1L
    message(glue("[{idx}/{length(checks)}] checking {tag}, risk={risk_name}"))

    risk_fn <- function(n) calc.risk.wrapper(n, mu, V, risk_fns[[risk_name]])
    check <- check_greedy_against_continuous(
      start_alloc = neyman,
      risk_fn = risk_fn,
      n_starts = n_continuous_starts,
      seed = seed + match(risk_name, names(risk_fns))
    )

    checks[[idx]] <- tibble(
      tag = tag,
      K = K,
      N = N,
      hetero = hetero,
      control_regime = control_regime,
      kappa = kappa,
      tau_shape = tau_shape,
      seed = seed,
      risk = risk_name,
      greedy_risk = check$greedy$risk,
      continuous_relaxed_risk = check$continuous$risk,
      rounded_polished_risk = check$polished_from_continuous$risk,
      greedy_minus_rounded_polished_risk = check$greedy_minus_polished_risk,
      l1_greedy_vs_rounded_polished = check$l1_greedy_vs_polished,
      continuous_convergence = check$continuous$convergence,
      continuous_best_start = check$continuous$best_start,
      continuous_n_starts = check$continuous$n_starts,
      greedy_alloc = paste(check$greedy$optimum, collapse = ","),
      rounded_polished_alloc = paste(check$polished_from_continuous$optimum, collapse = ","),
      continuous_alloc = paste(round(check$continuous$allocation, 3), collapse = ",")
    )
  }
}

checks_df <- bind_rows(checks)
write_csv(checks_df, file.path(out_dir, "allocation_optimizer_checks.csv"))

message(glue("Done. Optimizer checks saved to: {file.path(out_dir, 'allocation_optimizer_checks.csv')}"))
