# -----------------------------
# Helper: generate mu (mu0, tau_1..tau_K) at target kappa with a chosen shape
# kappa is computed w.r.t. Sigma at the Neyman allocation (same as before).
# -----------------------------
make_mu_for_kappa_shape <- function(V, n_neyman, K, kappa_target, tau_shape, seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  mu0 <- 0
  if (kappa_target == 0) return(c(mu0, rep(0, K)))
  
  Sigma <- sigma_from_alloc(n_neyman, V, K)
  Sinv <- solve(Sigma)
  
  # Construct direction u (length K) based on shape
  if (tau_shape == "dense") {
    u <- runif(K, 0.5, 1.0)#rnorm(K)
  } else if (tau_shape == "sparse") {
    
    # # Put signal on the 2 highest-variance active arms
    # top_idx <- order(V[-1], decreasing = TRUE)[1:min(2, K)]
    # u <- rep(0, K)
    # u[top_idx] <- rnorm(length(top_idx))
    
    # Put signal on the 2 lowest-variance active arms
    u <- rep(0, K)
    u[1] <- rnorm(1)

  } else {
    stop("Unknown tau_shape: ", tau_shape)
  }
  
  # Normalize direction; guard against pathological all-zeros
  if (sum(u^2) == 0) u[1] <- 1
  u <- u / sqrt(sum(u^2))
  
  # Scale to hit kappa target: kappa = tau^T Sinv tau
  quad <- as.numeric(t(u) %*% Sinv %*% u)
  scale <- sqrt(kappa_target / quad)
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