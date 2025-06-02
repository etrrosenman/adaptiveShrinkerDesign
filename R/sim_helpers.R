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




# generate a Sigma that fits the conditions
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
