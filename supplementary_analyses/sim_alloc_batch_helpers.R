suppressPackageStartupMessages({
  library(tidyverse)
  library(glue)
})

# -----------------------------
# Neyman allocation + Sigma
# -----------------------------

neyman_alloc <- function(N, V, K) {
  stopifnot(length(V) == K + 1)
  n <- N * c(sqrt(K * V[1]), sqrt(V[-1])) / (sqrt(K * V[1]) + sum(sqrt(V[-1])))
  round_preserve_sum(n)
}

sigma_from_alloc <- function(n, V, K) {
  # Sigma for contrasts vs shared control:
  # diag(V_k/n_k) + (V0/n0) 11^T
  stopifnot(length(n) == K + 1, length(V) == K + 1)
  diag(V[-1] / n[-1]) + (V[1] / n[1])
}

# -----------------------------
# Variance profile generators
# -----------------------------

make_V_profile <- function(K,
                           hetero = c("low", "high"),
                           control_regime = c("balanced", "low", "high"),
                           base = 350,
                           spread_low = 0.10,
                           spread_high = 0.60,
                           seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  hetero <- match.arg(hetero)
  control_regime <- match.arg(control_regime)
  
  # Active-arm variances: lognormal-ish spread around 'base'
  # (keeps positive, controlled hetero)
  sdlog <- if (hetero == "low") spread_low else spread_high
  Vk <- rlnorm(K, meanlog = log(base) - 0.5 * sdlog^2, sdlog = sdlog)
  
  V0 <- base
  if (control_regime == "low") V0 <- 0.4 * base
  if (control_regime == "high") V0 <- 2.0 * base
  
  c(V0, Vk)
}

# -----------------------------
# Construct mu achieving target delta at Neyman Sigma
# -----------------------------

make_mu_for_delta <- function(V, n_neyman, K,
                              delta_target = 0,
                              seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  # mu is (mu0, mu1,...,muK). We'll set mu0=0 and mu_k = tau_k.
  mu0 <- 0
  
  if (delta_target == 0) {
    return(c(mu0, rep(0, K)))
  }
  
  Sigma <- sigma_from_alloc(n_neyman, V, K)
  Sinv <- solve(Sigma)
  
  # random direction for tau
  tau_dir <- rnorm(K)
  tau_dir <- tau_dir / sqrt(sum(tau_dir^2))
  
  # scale so that tau^T Sigma^{-1} tau = delta_target
  quad <- as.numeric(t(tau_dir) %*% Sinv %*% tau_dir)
  scale <- sqrt(delta_target / quad)
  
  tau <- scale * tau_dir
  c(mu0, tau)
}

# -----------------------------
# Solve allocations for one scenario
# -----------------------------

solve_allocations_one <- function(K, N, V, mu,
                                  verbose = FALSE) {
  neyman <- neyman_alloc(N, V, K)
  
  bock <- greedy_swap_opt(
    neyman,
    risk_fn = function(n) calc.risk.wrapper(n, mu, V, calc_bock_risk),
    verbose = verbose
  )
  
  stein.min <- greedy_swap_opt(
    neyman,
    risk_fn = function(n) calc.risk.wrapper(n, mu, V, calc_stein_min_risk),
    verbose = verbose
  )
  
  dimmery <- greedy_swap_opt(
    neyman,
    risk_fn = function(n) calc.risk.wrapper(n, mu, V, calc_dimmery_risk),
    verbose = verbose
  )
  
  list(
    neyman = neyman,
    bock = bock$optimum,
    stein.min = stein.min$optimum,
    dimmery = dimmery$optimum
  )
}

# -----------------------------
# Camera-ready plot
# -----------------------------

plot_allocations <- function(alloc_list, K,
                             title = NULL,
                             subtitle = NULL) {
  
  allocs <- cbind(
    neyman = alloc_list$neyman,
    bock = alloc_list$bock,
    sure_min = alloc_list$stein.min,
    dimmery = alloc_list$dimmery
  )
  
  df <- as.data.frame(allocs) %>%
    mutate(arm = 0:K) %>%
    pivot_longer(
      cols = -arm,
      names_to = "design",
      values_to = "n"
    ) %>%
    mutate(
      design = factor(design, levels = c("neyman", "bock", "sure_min", "dimmery"))
    )
  
  ggplot(df, aes(x = factor(arm), y = n, fill = design)) +
    geom_col(position = position_dodge(width = 0.85), width = 0.80) +
    labs(
      x = "Arm",
      y = "Allocated sample size",
      title = title,
      subtitle = subtitle,
      fill = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "top",
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold"),
      axis.text.x = element_text(angle = 0, vjust = 0.5)
    )
}

# -----------------------------
# Filename helper
# -----------------------------

scenario_tag <- function(K, N, hetero, control_regime, delta, seed) {
  glue("K{K}_N{N}_het-{hetero}_ctrl-{control_regime}_delta-{delta}_seed{seed}")
}
