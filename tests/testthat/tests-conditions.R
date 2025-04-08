##################################################################
# conditions when each estimator "kicks in"
##################################################################

library(testthat)
library(MASS)

gen.risk.data <- function(tau, Omega)
{
  # preliminaries
  K <- length(tau)
  n.k <- 20
  N <- n.k * (K + 1)
  mu0 <- 0

  # generate potential outcomes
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

calc.bock.params <- function(tau, Omega)
{
  vals <- gen.risk.data(tau, Omega)
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  # compute preliminaries
  trSigma <- sum(diag(Sigma.hat))
  lambda.max <- max(eigen(Sigma.hat)$values)
  p.tilde <- trSigma / lambda.max
  return(p.tilde)
}

calc.stein.params <- function(tau, Omega)
{
  vals <- gen.risk.data(tau, Omega)
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  sigma2.max <- max(diag(Sigma.hat))
  trSigma <- sum(diag(Sigma.hat))
  return(list(trSigma = trSigma, sigma2.max = sigma2.max))
}

test_that("Bock: dominates", {

  K <- 5
  tau <- rep(2, K)

  # control arm variance is VERY small
  Omega <- diag(c(1, rep(10, K)))
  p.tilde <- calc.bock.params(tau, Omega)
  expect_gt(p.tilde, 2)

  # it doesn't matter what tau is
  tau <- rep(100, K)
  Omega <- diag(c(1, rep(10, K)))
  p.tilde <- calc.bock.params(tau, Omega)
  expect_gt(p.tilde, 2)

  tau <- rep(0.1, K)
  Omega <- diag(c(1, rep(10, K)))
  p.tilde <- calc.bock.params(tau, Omega)
  expect_gt(p.tilde, 2)

  tau <- rpois(K, lambda = 3)
  Omega <- diag(c(1, rep(10, K)))
  p.tilde <- calc.bock.params(tau, Omega)
  expect_gt(p.tilde, 2)

  # K can be larger
  K <- 100
  tau <- rep(2, K)
  Omega <- diag(c(1, rep(10, K)))
  p.tilde <- calc.bock.params(tau, Omega)
  expect_gt(p.tilde, 2)


  # a different arm has small variance
  set.seed(4334)
  Omega <- diag(rep(10, K + 1))
  Omega[5, 5] <- 1
  p.tilde <- calc.bock.params(tau, Omega)
  expect_lt(p.tilde, 2)

})

test_that("Bock: does not dominate", {

  K <- 5
  tau <- rep(2, K)

  # all arms same variance
  set.seed(4334)
  Omega <- diag(rep(10, K + 1))
  p.tilde <- calc.bock.params(tau, Omega)
  expect_lt(p.tilde, 2)

  # control arm variance is smaller, but not so small
  set.seed(4334)
  Omega <- diag(c(5, rep(10, K)))
  p.tilde <- calc.bock.params(tau, Omega)
  expect_lt(p.tilde, 2)

  # a different arm has small variance
  set.seed(4334)
  Omega <- diag(rep(10, K + 1))
  Omega[3, 3] <- 1
  p.tilde <- calc.bock.params(tau, Omega)
  expect_lt(p.tilde, 2)

  # a different arm has small variance
  set.seed(4334)
  Omega <- diag(rep(10, K + 1))
  Omega[5, 5] <- 1
  p.tilde <- calc.bock.params(tau, Omega)
  expect_lt(p.tilde, 2)

  # it doesn't matter what tau is
  tau <- rep(100, K)
  Omega <- diag(rep(10, K + 1))
  p.tilde <- calc.bock.params(tau, Omega)
  expect_lt(p.tilde, 2)

  tau <- rep(0.1, K)
  Omega <- diag(rep(10, K + 1))
  p.tilde <- calc.bock.params(tau, Omega)
  expect_lt(p.tilde, 2)

  tau <- rpois(K, lambda = 3)
  Omega <- diag(rep(10, K + 1))
  p.tilde <- calc.bock.params(tau, Omega)
  expect_lt(p.tilde, 2)

  # control arm variance is small, but K is also small
  K <- 2
  tau <- rep(2, K)
  Omega <- diag(c(1, rep(10, K)))
  p.tilde <- calc.bock.params(tau, Omega)
  expect_lt(p.tilde, 2)

  # K is large but equal variance in arms
  set.seed(4334)
  K <- 100
  tau <- rep(2, K)
  Omega <- diag(rep(10, K + 1))
  p.tilde <- calc.bock.params(tau, Omega)
  expect_lt(p.tilde, 2)
})


# test_that("Dimmery: dominates", {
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


test_that("Stein min: dominates", {

  K <- 20
  tau <- rep(2, K)

  # all arms same variance
  Omega <- diag(rep(1, K + 1))
  stein.params <- calc.stein.params(tau, Omega)
  expect_gt(stein.params$trSigma, 4 * stein.params$sigma2.max)

  # control arm has small variance sometimes dominates
  Omega <- diag(c(1, rep(10, K)))
  stein.params <- calc.stein.params(tau, Omega)
  expect_gt(stein.params$trSigma, 4 * stein.params$sigma2.max)

  # a different arm has small variance sometimes dominates
  Omega <- diag(rep(10, K + 1))
  Omega[3, 3] <- 1
  stein.params <- calc.stein.params(tau, Omega)
  expect_gt(stein.params$trSigma, 4 * stein.params$sigma2.max)

  # it doesn't matter what tau is
  tau <- rep(100, K)
  Omega <- diag(rep(10, K + 1))
  stein.params <- calc.stein.params(tau, Omega)
  expect_gt(stein.params$trSigma, 4 * stein.params$sigma2.max)

  tau <- rep(0.1, K)
  Omega <- diag(rep(10, K + 1))
  stein.params <- calc.stein.params(tau, Omega)
  expect_gt(stein.params$trSigma, 4 * stein.params$sigma2.max)

  tau <- rpois(K, lambda = 3)
  Omega <- diag(rep(10, K + 1))
  stein.params <- calc.stein.params(tau, Omega)
  expect_gt(stein.params$trSigma, 4 * stein.params$sigma2.max)

  # K can be larger
  K <- 100
  tau <- rep(2, K)
  Omega <- diag(rep(1, K + 1))
  stein.params <- calc.stein.params(tau, Omega)
  expect_gt(stein.params$trSigma, 4 * stein.params$sigma2.max)

})


test_that("Stein min: does not dominate", {

  set.seed(343)

  # smaller K
  # all arms same variance
  # sometimes does not dominate, sometimes does
  K <- 5
  tau <- rep(2, K)
  Omega <- diag(rep(10, K + 1))
  set.seed(359)
  stein.params <- calc.stein.params(tau, Omega)
  expect_lt(stein.params$trSigma, 4 * stein.params$sigma2.max)

  # control arm has small variance sometimes does not dominate
  set.seed(370)
  K <- 5
  Omega <- diag(c(1, rep(10, K)))
  stein.params <- calc.stein.params(tau, Omega)
  expect_lt(stein.params$trSigma, 4 * stein.params$sigma2.max)

  # a different arm has small variance sometimes does not dominate
  set.seed(4334)
  Omega <- diag(rep(10, K + 1))
  Omega[3, 3] <- 1
  stein.params <- calc.stein.params(tau, Omega)
  expect_lt(stein.params$trSigma, 4 * stein.params$sigma2.max)

  # small K does not dominate
  K <- 2
  Omega <- diag(rep(10, K + 1))
  tau <- rep(2, K)
  stein.params <- calc.stein.params(tau, Omega)
  expect_lt(stein.params$trSigma, 4 * stein.params$sigma2.max)
})
