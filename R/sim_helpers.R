##################################################################
# general lower-level helper functions
##################################################################

############################
# evaluate a simulation by calculating the TRUE MSE
# compared to the true DGP value tau
############################

# tau.hat.list: list of estimators
# tau: vector of true values
calc.mse <- function(tau.hat, tau)
{
  mse <- (tau.hat - tau)^2
  mse.df <- data.frame(matrix(mse, ncol = length(tau)))
  return(mse.df)
}

# wrapper that iterates across list
calc.mse.wrapper <- function(tau.hat.list, tau)
{
  tau.hat.mse <- purrr::map(
    tau.hat.list,
    ~calc.mse(tau.hat = .x, tau = tau)) %>%
  list_rbind()

  return(tau.hat.mse)
}


############################
# Estimate Rosenman JS estimator
############################

# if we already know tau hat, sigma2.tau.hat
est.tau.rosenman.js <- function(tau.hat.dm, sigma2.hat.dm, pos.part = TRUE)
{
  K <- length(tau.hat.dm)

  # Rosenman James-Stein estimator
  raw.shrinkage.factor <- (1 -  (K - 2) * sigma2.hat.dm / sum(tau.hat.dm^2))
  if (pos.part) {
    shrinkage.factor <- pmax(raw.shrinkage.factor, 0)
  } else {
    shrinkage.factor <- raw.shrinkage.factor
  }
  tau.hat.js <- tau.hat.dm * shrinkage.factor

  return(tau.hat.js)
}

############################
# Estimate Bock JS estimator
############################

# if we already know tau.hat, Sigma.hat for naive difference in means
est.delta.b <- function(tau.hat.dm, Sigma.hat.dm, pos.part = TRUE)
{
  # check we are in a reasonable setting
  # with a well-defined covariance matrix
  check1 <- sum(is.na(Sigma.hat.dm)) == 0
  check2 <- sum(is.nan(Sigma.hat.dm)) == 0
  check3 <- all(diag(Sigma.hat.dm) > 0)

  # check if it is invertible
  out <- tryCatch(solve(Sigma.hat.dm), error = function(e) e)
  check4 <- !any(class(out) == "error")

  if (check1 & check2 & check3 & check4)
  {
    tr.Sigma <- sum(diag(Sigma.hat.dm))
    lambda.max <- max(eigen(Sigma.hat.dm)$values)
    p.tilde <- tr.Sigma/lambda.max
    effect.scaled <- c(t(tau.hat.dm) %*% solve(Sigma.hat.dm) %*% tau.hat.dm)
    raw.shrinkage.factor <- 1 - ( (p.tilde - 2) / effect.scaled )

    # positive part
    if (pos.part) {
      shrinkage.factor <- pmax(raw.shrinkage.factor, 0)
    } else {
      shrinkage.factor <- raw.shrinkage.factor
    }

    delta.b <- shrinkage.factor * tau.hat.dm
  } else
  {
    delta.b <- rep(NA, length(tau.hat.dm))
  }

  return(delta.b)
}

############################
# Estimate Dimmery estimator
############################

# if we already know tau.hat, Sigma.hat for naive difference in means
est.delta.d <- function(tau.hat.dm, Sigma.hat.dm, pos.part = TRUE)
{
  # check we are in a reasonable setting
  # with a well-defined covariance matrix
  check1 <- sum(is.na(Sigma.hat.dm)) == 0
  check2 <- sum(is.nan(Sigma.hat.dm)) == 0
  check3 <- all(diag(Sigma.hat.dm) > 0)

  K <- length(tau.hat.dm)

  if (check1 & check2 & check3)
  {
    effect.norm <- as.numeric(t(tau.hat.dm) %*% tau.hat.dm)
    raw.shrinkage.factor <- diag(K) - (K - 2) * Sigma.hat.dm/effect.norm

    # positive part
    if (pos.part) {
      shrinkage.factor <- pmax(raw.shrinkage.factor, 0)
    } else {
      shrinkage.factor <- raw.shrinkage.factor
    }

    delta.d <- shrinkage.factor %*% tau.hat.dm
  } else
  {
    delta.d <- rep(NA, length(tau.hat.dm))
  }

  return(delta.d)
}


############################
# Estimate SURE-min estimator
############################

# if we already know tau.hat, Sigma.hat for naive difference in means
est.delta.s <- function(tau.hat.dm, Sigma.hat.dm, pos.part = TRUE)
{
  # check we are in a reasonable setting
  # with a well-defined covariance matrix
  check1 <- sum(is.na(Sigma.hat.dm)) == 0
  check2 <- sum(is.nan(Sigma.hat.dm)) == 0
  check3 <- all(diag(Sigma.hat.dm) > 0)

  if (check1 & check2 & check3)
  {
    tr.Sigma <- sum(diag(Sigma.hat.dm))
    effect.norm <- as.numeric(t(tau.hat.dm) %*% tau.hat.dm)
    raw.shrinkage.factor <- 1 - tr.Sigma / effect.norm

    # positive part
    if (pos.part) {
      shrinkage.factor <- pmax(raw.shrinkage.factor, 0)
    } else {
      shrinkage.factor <- raw.shrinkage.factor
    }

    delta.s <- shrinkage.factor * tau.hat.dm
  } else
  {
    delta.s <- rep(NA, length(tau.hat.dm))
  }

  return(delta.s)
}

############################
# Estimate difference in means estimator
############################

# calculate tau using difference in means
est.tau.dm <- function(mu.hat)
{
  # difference in means for treatment effects
  tau.hat <- purrr::map_dbl(mu.hat[2:length(mu.hat)], ~.x - mu.hat[1])
  return(tau.hat)
}


############################
# Calculate tau and sigma
############################

calc.tau.Sigma <- function(ss, mu.hat, V.hat)
{
  # compute tau.hat
  # first value is the control arm
  tau.hat <- mu.hat[-1] - mu.hat[1]
  K <- length(tau.hat)

  # compute Sigma

  # variance of control arm
  V.ctrl <- V.hat[1] / ss[1]
  # for the diagonals: variance of non-control arms
  diag <- diag(V.hat[-1] / ss[-1])
  # initial matrix
  V.ctrl.matrix <- matrix(V.ctrl, ncol = K, nrow = K)
  # final Sigma matrix
  Sigma.hat <- V.ctrl.matrix + diag

  return(list(tau.hat = tau.hat, Sigma.hat = Sigma.hat))
}


# generate a Sigma that fits the conditions
gen.Sigma <- function(K)
{
  eigenvecs <- NULL
  for (k in 1:K)
  {
    eigenvec.k <- rep(0, K)
    eigenvec.k[k] <- 1
    eigenvecs <- cbind(eigenvecs, eigenvec.k)
  }
  # eigenvec1 <- c(1, -2, 1)
  # eigenvec2 <- c(2, 1, 0)
  # eigenvec3 <- c(-1, 2, 5)

  # randomly generate eigenvalues
  eigenvals <- sort(purrr::map_dbl(K:1, ~rpois(1, lambda = .x)),
                    decreasing = TRUE)
  lambda.max <- max(eigenvals)
  check <- sum(eigenvals) > 2 * lambda.max
  if (!check)
  {
    stop("Eigenvals do not meet Bock condition.")
  }

  Q <- matrix(eigenvecs,
              byrow = FALSE, ncol = K, nrow = K)
  Lambda <- diag(eigenvals)

  A <- Q %*% Lambda %*% solve(Q)

  return(A)
}

############################
# generate Omega that fits the conditions
# currently not in use
############################

gen.Omega <- function(K)
{

  eigenvecs <- NULL
  for (k in 1:(K + 1))
  {
    eigenvec.k <- rep(0, K + 1)
    eigenvec.k[k] <- 1
    eigenvecs <- cbind(eigenvecs, eigenvec.k)
  }

  eigenvals <- sort(
    purrr::map_dbl(K:1, ~rpois(1, lambda = round(.x))),
    decreasing = TRUE
  )
  # add in a nice small eigenvalue for the control arm
  eigenvals <- c(1, eigenvals)
  lambda.max <- max(eigenvals)
  check <- sum(eigenvals) > 2 * lambda.max
  if (!check)
  {
    stop("Eigenvals do not meet condition.")
  }

  Q <- matrix(eigenvecs,
              byrow = FALSE, ncol = K + 1, nrow = K + 1)
  Lambda <- diag(eigenvals)

  A <- Q %*% Lambda %*% solve(Q)

  return(A)
}

##################################################
##     helpers for allocation investigation     ##
##################################################

# function to round while preserving unit tally
round_preserve_sum <- function(x, digits = 0) {
  up <- 10^digits
  x <- x * up
  y <- floor(x)
  indices <- tail(order(x - y), round(sum(x)) - sum(y))
  y[indices] <- y[indices] + 1
  y / up
}

# swapping function
greedy_swap_opt <- function(neyman,
                            risk_fn,
                            arms = NULL,
                            min_per_arm = 0L,
                            tol = 0,
                            max_iter = 10000L,
                            verbose = TRUE) {
  if (!is.numeric(neyman) || any(!is.finite(neyman))) stop("neyman must be finite numeric.")
  if (!is.function(risk_fn)) stop("risk_fn must be a function(allocation)->scalar risk.")

  # infer arms / names
  if (is.null(arms)) {
    if (!is.null(names(neyman))) {
      arms <- names(neyman)
    } else {
      arms <- seq_along(neyman)
    }
  }

  # initial integer allocation with preserved sum
  opt <- round_preserve_sum(neyman)
  if (is.null(names(opt))) names(opt) <- as.character(arms)

  # ensure names align with arms (as character, since you index by as.character())
  arms_chr <- as.character(arms)
  if (!all(arms_chr %in% names(opt))) {
    stop("arms must match names(opt). Provide neyman with names or pass arms to match.")
  }
  opt <- opt[arms_chr]  # reorder

  # helper for safe risk eval
  eval_risk <- function(n) {
    r <- risk_fn(n)
    if (!is.numeric(r) || length(r) != 1L || !is.finite(r)) Inf else r
  }

  iter <- 0L
  currBest <- eval_risk(opt)

  if (verbose) {
    cat("iter:", iter, "risk:", currBest, "\n")
    print(opt)
  }

  repeat {
    iter <- iter + 1L
    if (iter > max_iter) break

    # evaluate all valid swaps i<-i+1, j<-j-1
    res <- matrix(Inf, nrow = length(arms_chr), ncol = length(arms_chr),
                  dimnames = list(i = arms_chr, j = arms_chr))

    for (i in arms_chr) {
      for (j in arms_chr) {
        if (j == i) next
        if (opt[j] <= min_per_arm) next

        realloc <- opt
        realloc[i] <- realloc[i] + 1L
        realloc[j] <- realloc[j] - 1L

        res[i, j] <- eval_risk(realloc)
      }
    }

    best <- which(res == min(res), arr.ind = TRUE)[1, ]
    bestRisk <- res[best[1], best[2]]

    if (bestRisk + tol >= currBest) break

    i_best <- rownames(res)[best[1]]
    j_best <- colnames(res)[best[2]]

    opt[i_best] <- opt[i_best] + 1L
    opt[j_best] <- opt[j_best] - 1L
    currBest <- bestRisk

    if (verbose) {
      cat("iter:", iter, "risk:", currBest, "swap:", i_best, "<-", j_best, "\n")
      print(opt)
    }
  }

  list(
    optimum = opt,
    risk = currBest,
    iters = iter
  )
}

calc.p.tilde <- function(ss, mu.hat, V.hat) {
  sig <- calc.tau.Sigma(ss, mu.hat, V.hat)$Sigma.hat
  sum(diag(sig))/max(eigen(sig)$values)
}


############################
# generate V to feed into Omega
############################

gen.V <- function(
    K,
    hetero = c("low", "high"),
    control_regime = c("balanced", "low", "high"),
    base = 350,
    spread_low = 0.10,
    spread_high = 0.60,
    seed = NULL
  )
{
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

  return(c(V0, Vk))
}

############################
# generate mu to feed into tau
############################

gen.mu <- function(
    V,
    n_neyman,
    K,
    kappa_target,
    tau_shape,
    seed = NULL
  )
{
  if (!is.null(seed)) set.seed(seed)
  print(paste("seed:", seed))

  mu0 <- 0
  if (kappa_target == 0) return(c(mu0, rep(0, K)))

  Sigma <- sigma.from.alloc(n_neyman, V, K)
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

  print(paste("u:", paste(u, collapse = ",")))

  # Normalize direction; guard against pathological all-zeros
  if (sum(u^2) == 0) u[1] <- 1
  u <- u / sqrt(sum(u^2))

  print(paste("u:", paste(u, collapse = ",")))

  # Scale to hit kappa target: kappa = tau^T Sinv tau
  quad <- as.numeric(t(u) %*% Sinv %*% u)
  scale <- sqrt(kappa_target / quad)
  tau <- scale * u

  print(paste("tau:", paste(tau, collapse = ",")))

  return(c(mu0, tau))
}

############################
# find the neyman allocation
############################

find.neyman.alloc <- function(N, V, K)
{
  stopifnot(length(V) == K + 1)
  n <- N * c(sqrt(K * V[1]), sqrt(V[-1])) / (sqrt(K * V[1]) + sum(sqrt(V[-1])))
  return(round_preserve_sum(n))
}

sigma.from.alloc <- function(n, V, K)
{
  # Sigma for contrasts vs shared control:
  # diag(V_k/n_k) + (V0/n0) 11^T
  stopifnot(length(n) == K + 1, length(V) == K + 1)
  return(diag(V[-1] / n[-1]) + (V[1] / n[1]))
}
