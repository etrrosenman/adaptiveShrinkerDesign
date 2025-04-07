##################################################################
# conditions when each estimator "kicks in"
##################################################################

library(testthat)
library(MASS)

gen.risk.data <- function(tau, Omega)
{
  K <- length(tau)
  n.k <- 20
  N <- n.k * (K + 1)
  mu0 <- 0

  Omega <- diag(rep(1, K + 1))
  tau <- rep(2, K)
  Y <- gen.potential.outcomes(N, mu0, tau, Omega)

  # obs
  W    <- NULL
  Yobs <- NULL
  for (i in 1:N)
  {
    W[i] <- i %% (K + 1)
    Yobs[i] <- Y[i, W[i] + 1]
  }

  mu.hat <- purrr::map_dbl(0:K, ~mean(Yobs[W == .x]))
  V.hat <- purrr::map_dbl(0:K, ~var(Yobs[W == .x]))
  ss <- table(W)

  vals <- calc.tau.Sigma(ss, mu.hat, V.hat)

  return(vals)
}

test_that("Bock: kicks in", {

  set.seed(34255)

  K <- 5
  tau <- rep(2, K)
  Omega <- diag(c(1, rep(10, 5)))

  vals <- gen.risk.data(tau, Omega)
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  # compute preliminaries
  trSigma <- sum(diag(Sigma.hat))
  lambda.max <- max(eigen(Sigma.hat)$values)
  p.tilde <- trSigma / lambda.max

  expect_gt(p.tilde, 2)
})


test_that("Bock: doesn't kick in", {

  set.seed(34255)

  K <- 5
  tau <- rep(2, K)
  Omega <- diag(rep(10, K + 1))

  vals <- gen.risk.data(tau, Omega)
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  # compute preliminaries
  trSigma <- sum(diag(Sigma.hat))
  lambda.max <- max(eigen(Sigma.hat)$values)
  p.tilde <- trSigma / lambda.max

  expect_gt(p.tilde, 2)
})


# test_that("Dimmery: one case when p tilde is greater than 2", {
#
#   tau <- rep(2, K)
#   Omega <- diag(c(1, rep(10, 5)))
#
#   vals <- gen.risk.data(tau, Omga)
#   tau.hat <- vals$tau.hat
#   Sigma.hat <- vals$Sigma.hat
#
#   sigma4.max <- max(diag(Sigma.hat)^2)
#   trSigma2 <- sum(diag(t(Sigma.hat) %*% Sigma.hat))
#
#   ((K + 2)/2) * sigma4.max < trSigma2
#
#   # compute preliminaries
#
#   lambda.max <- max(eigen(Sigma.hat)$values)
#   p.tilde <- trSigma / lambda.max
#
#   expect_gt(p.tilde, 2)
# })


test_that("Stein min: kicks in", {

  set.seed(343)

  K <- 5
  tau <- rep(2, K)
  Omega <- diag(rep(10, K + 1))

  vals <- gen.risk.data(tau, Omega)
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  sigma2.max <- max(diag(Sigma.hat))
  trSigma <- sum(diag(Sigma.hat))

  expect_gt(trSigma, 4 * sigma2.max)
})


test_that("Stein min: doesn't kick in", {

  set.seed(343)

  K <- 5
  tau <- rep(2, K)
  Omega <- diag(c(100, rep(1, K)))

  vals <- gen.risk.data(tau, Omega)
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  sigma2.max <- max(diag(Sigma.hat))
  trSigma <- sum(diag(Sigma.hat))

  expect_gt(trSigma, 4 * sigma2.max)
})
