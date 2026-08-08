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
# Continuous-relaxation checks for greedy allocations
# -----------------------------

softmax_alloc <- function(theta, N, min_per_arm = 1e-6) {
  m <- length(theta)
  if (N <= m * min_per_arm) stop("N must exceed length(theta) * min_per_arm.")

  z <- theta - max(theta)
  w <- exp(z) / sum(exp(z))
  min_per_arm + (N - m * min_per_arm) * w
}

continuous_alloc_opt <- function(start_alloc,
                                 risk_fn,
                                 n_starts = 25L,
                                 min_per_arm = 1e-6,
                                 maxit = 1000L,
                                 seed = NULL,
                                 verbose = FALSE) {
  if (!is.numeric(start_alloc) || any(!is.finite(start_alloc))) {
    stop("start_alloc must be finite numeric.")
  }
  if (!is.function(risk_fn)) stop("risk_fn must be a function(allocation)->scalar risk.")

  N <- sum(start_alloc)
  m <- length(start_alloc)
  feasible_mass <- pmax(start_alloc - min_per_arm, .Machine$double.eps)
  theta0 <- log(feasible_mass / sum(feasible_mass))
  theta0 <- theta0 - mean(theta0)

  if (!is.null(seed)) set.seed(seed)
  starts <- c(
    list(theta0),
    replicate(max(0L, n_starts - 1L), rnorm(m, sd = 2), simplify = FALSE)
  )

  objective <- function(theta) {
    n <- softmax_alloc(theta, N = N, min_per_arm = min_per_arm)
    risk <- risk_fn(n)
    if (!is.numeric(risk) || length(risk) != 1L || !is.finite(risk)) Inf else risk
  }

  fits <- lapply(seq_along(starts), function(i) {
    fit <- optim(
      par = starts[[i]],
      fn = objective,
      method = "BFGS",
      control = list(maxit = maxit, reltol = 1e-10)
    )

    if (verbose) {
      message(glue("continuous start {i}: risk={fit$value}, convergence={fit$convergence}"))
    }

    fit
  })

  best_idx <- which.min(vapply(fits, `[[`, numeric(1), "value"))
  best <- fits[[best_idx]]
  allocation <- softmax_alloc(best$par, N = N, min_per_arm = min_per_arm)
  names(allocation) <- names(start_alloc)

  list(
    allocation = allocation,
    risk = best$value,
    convergence = best$convergence,
    message = best$message,
    best_start = best_idx,
    n_starts = length(starts)
  )
}

check_greedy_against_continuous <- function(start_alloc,
                                            risk_fn,
                                            n_starts = 25L,
                                            min_per_arm = 1e-6,
                                            maxit = 1000L,
                                            seed = NULL,
                                            verbose = FALSE) {
  greedy <- greedy_swap_opt(start_alloc, risk_fn = risk_fn, verbose = verbose)
  continuous <- continuous_alloc_opt(
    start_alloc = start_alloc,
    risk_fn = risk_fn,
    n_starts = n_starts,
    min_per_arm = min_per_arm,
    maxit = maxit,
    seed = seed,
    verbose = verbose
  )

  rounded_continuous <- round_preserve_sum(continuous$allocation)
  names(rounded_continuous) <- names(start_alloc)

  polished <- greedy_swap_opt(
    rounded_continuous,
    risk_fn = risk_fn,
    verbose = verbose
  )

  list(
    greedy = greedy,
    continuous = continuous,
    rounded_continuous = rounded_continuous,
    polished_from_continuous = polished,
    greedy_minus_polished_risk = greedy$risk - polished$risk,
    l1_greedy_vs_polished = sum(abs(greedy$optimum - polished$optimum))
  )
}

# -----------------------------
# Camera-ready plot
# -----------------------------

plot_allocations <- function(alloc_list, K,
                             title = NULL,
                             subtitle = NULL) {

  plot.colors <- brewer.pal(5, "Dark2")
  risk.labels <- tibble(
    risk = c("neyman", "bock", "sure_min", "dimmery"),
    plot.label = c("Neyman", "Bock", "SURE-min",  "Dimmery"),
    plot.color = c(plot.colors[1], plot.colors[4],
                   plot.colors[3],plot.colors[5])
  )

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

  alloc.plot <-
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
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold")
      ) +
      scale_fill_manual(
        name = "Assignment\nmethod",
        labels = risk.labels$plot.label,
        values = risk.labels$plot.color,
        breaks = risk.labels$risk
      ) +
      ylim(0, 500)

  print(alloc.plot)

  return(alloc.plot)
}

# -----------------------------
# Filename helper
# -----------------------------

scenario_tag <- function(K, N, hetero, control_regime, delta, seed) {
  glue("K{K}_N{N}_het-{hetero}_ctrl-{control_regime}_delta-{delta}")
}
