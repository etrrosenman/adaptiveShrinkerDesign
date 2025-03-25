library(testthat)
library(MASS)

test_that("est.tau.dm", {

  # estimated difference in means
  mu.hat <- c(3, 5, 7, 9)
  tau.hat <- est.tau.dm(mu.hat)

  expect_equal(tau.hat, c(2, 4, 6))
})

test_that("construction of Sigma", {

  K <- 3
  V.hat <- c(1, 3, 4, 5)
  ss <- c(10, 10, 10, 10)

  # ctrl arm
  sigma.0 <- 1

  # other arms
  sigma.1 <- 3
  sigma.2 <- 4
  sigma.3 <- 5

  Sigma.hat.expected <- matrix(
    c(0.4, 0.1, 0.1,
      0.1, 0.5, 0.1,
      0.1, 0.1, 0.6),
    byrow = TRUE, ncol = K, nrow = K)

  V.hat <- c(sigma.0, sigma.1, sigma.2, sigma.3)


  # variance of control arm
  V.ctrl <- V.hat[1] / ss[1]
  # diagonals: variance of non-control arms
  diag <- diag(V.hat[-1] / ss[-1])
  # diagonals + off-diagonals
  V.ctrl.matrix <- matrix(V.ctrl, ncol = K, nrow = K)
  # construct final Sigma matrix
  Sigma.hat <- V.ctrl.matrix + diag

  expect_equal(Sigma.hat, Sigma.hat.expected, tolerance = 1e-03)

})


test_that("Bock estimator", {

  tau.hat.dm <- c(1, 1, 1)

  sigma.01 <- 4
  sigma.02 <- 3
  sigma.03 <- 5

  sigma.00 <- 2

  Sigma.hat <- matrix(
    c(sigma.01, sigma.00, sigma.00,
      sigma.00, sigma.02, sigma.00,
      sigma.00, sigma.00, sigma.03), nrow = 3, ncol = 3,
    byrow = TRUE
  )

  delta.b <- est.delta.b(tau.hat.dm, Sigma.hat)

  expect_equal(delta.b, rep(2.324558, 3), tolerance = 1e-03)

})

test_that("generate potential outcomes", {

  set.seed(3)

  K <- 10
  n.k <- 20
  N <- n.k * (K + 1)
  mu0 <- 0

  Omega <- diag(c((K + 1):1))
  tau <- c(rep(10, 5), rep(2, 5))

  Y <- gen.potential.outcomes(N, mu0, tau, Omega)

  cov.Y <- cov(Y)

  off.diag <- cov.Y[lower.tri(cov.Y)]

  # diagonals
  expect_equal(round(diag(cov.Y)), diag(Omega), tol = 1)
  # off-diagonals
  expect_equal(round(mean(off.diag)), 0)
})



test_that("one case when p tilde is greater than 2", {

  K <- 5
  n.k <- 20
  N <- n.k * (K + 1)
  mu0 <- 0

  # setting: control arm variance is small compared
  # to the rest of the arms
  Omega <- diag(c(1, rep(10, 5)))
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

  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  # compute preliminaries
  trSigma <- sum(diag(Sigma.hat))
  lambda.max <- max(eigen(Sigma.hat)$values)
  p.tilde <- trSigma / lambda.max

  expect_gt(p.tilde, 2)
})


test_that("ptilde for homoskedastic Sigma hat", {

  K <- 5
  Sigma.hat <- diag(rep(3, K + 1))

  # compute preliminaries
  trSigma <- sum(diag(Sigma.hat))
  lambda.max <- max(eigen(Sigma.hat)$values)
  p.tilde <- trSigma / lambda.max

  expect_equal(p.tilde, K + 1)
})

test_that("calculate MSE", {

  tau.hat <- c(3.02, 4.05, 5.6)
  tau <- c(3, 4, 5)

  mse <- unname(unlist(calc.mse(tau.hat, tau)))

  expected.mse <- c(.02^2, .05^2, .6^2)

  expect_equal(mse, expected.mse)
})

# TODO
# all risk functions
# all estimating functions
