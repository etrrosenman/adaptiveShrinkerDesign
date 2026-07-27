library(testthat)
library(expm)
library(MASS)
library(Rcpp)
library(RColorBrewer)

sourceCpp(here::here("R", "sim_helpers_risk.cpp"))
source(here::here("R", "sim_functions.R"))
source(here::here("R", "sim_helpers_risk.R"))
source(here::here("R", "sim_helpers.R"))

gen.risk.data <- function(tau, Omega)
{
  K <- length(tau)
  n.k <- 20
  N <- n.k * (K + 1)
  mu0 <- 0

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

K <- 5
tau <- rep(2, K)
Omega <- diag(rep(1, K + 1), ncol = K + 1, nrow = K + 1)

test_that("Bock matches for Rcpp and R: Omega1, tau1", {

  vals <- gen.risk.data(tau, Omega)
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  risk.r <- unlist(calc.bock.risk(tau.hat, Sigma.hat)[1,])
  risk.rcpp <- unlist(calc_bock_risk(tau.hat, Sigma.hat))
  risk.rcpp.fast <- unlist(calc_bock_risk_fast(tau.hat, Sigma.hat))

  expect_equal(risk.r, risk.rcpp)
  expect_equal(risk.r, risk.rcpp.fast)
})


test_that("Dimmery matches for Rcpp and R: Omega1, tau1", {

  vals <- gen.risk.data(tau, Omega)
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  risk.r <- unlist(calc.dimmery.risk(tau.hat, Sigma.hat)[1,])
  risk.rcpp <- unlist(calc_dimmery_risk(tau.hat, Sigma.hat))
  risk.rcpp.fast <- unlist(calc_dimmery_risk_fast(tau.hat, Sigma.hat))

  expect_equal(risk.r, risk.rcpp)
  expect_equal(risk.r, risk.rcpp.fast)
})

test_that("Stein min matches for Rcpp and R: Omega1, tau1", {

  vals <- gen.risk.data(tau, Omega)
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  risk.r <- unlist(calc.stein.min.risk(tau.hat, Sigma.hat)[1,])
  risk.rcpp <- unlist(calc_stein_min_risk(tau.hat, Sigma.hat))
  risk.rcpp.fast <- unlist(calc_stein_min_risk_fast(tau.hat, Sigma.hat))

  expect_equal(risk.r, risk.rcpp)
  expect_equal(risk.r, risk.rcpp.fast)
})


K <- 8
tau <- runif(K, -1, 1)
Omega <- diag(runif(K + 1, 50, 150), ncol = K + 1, nrow = K + 1)

test_that("Bock matches for Rcpp and R: Omega2, tau2", {

  vals <- gen.risk.data(tau, Omega)
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  risk.r <- unlist(calc.bock.risk(tau.hat, Sigma.hat)[1,])
  risk.rcpp <- unlist(calc_bock_risk(tau.hat, Sigma.hat))
  risk.rcpp.fast <- unlist(calc_bock_risk_fast(tau.hat, Sigma.hat))

  expect_equal(risk.r, risk.rcpp)
  expect_equal(risk.r, risk.rcpp.fast)
})


test_that("Dimmery matches for Rcpp and R: Omega2, tau2", {

  vals <- gen.risk.data(tau, Omega)
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  risk.r <- unlist(calc.dimmery.risk(tau.hat, Sigma.hat)[1,])
  risk.rcpp <- unlist(calc_dimmery_risk(tau.hat, Sigma.hat))
  risk.rcpp.fast <- unlist(calc_dimmery_risk_fast(tau.hat, Sigma.hat))

  expect_equal(risk.r, risk.rcpp)
  expect_equal(risk.r, risk.rcpp.fast)
})

test_that("Stein min matches for Rcpp and R: Omega2, tau2", {

  vals <- gen.risk.data(tau, Omega)
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  risk.r <- unlist(calc.stein.min.risk(tau.hat, Sigma.hat)[1,])
  risk.rcpp <- unlist(calc_stein_min_risk(tau.hat, Sigma.hat))
  risk.rcpp.fast <- unlist(calc_stein_min_risk_fast(tau.hat, Sigma.hat))

  expect_equal(risk.r, risk.rcpp)
  expect_equal(risk.r, risk.rcpp.fast)
})

test_that("Fast Rcpp risk kernels match reference Rcpp kernels", {

  set.seed(123)
  for (K in c(3, 6, 10))
  {
    for (case.id in 1:5)
    {
      A <- matrix(rnorm(K * K), K, K)
      Sigma.hat <- crossprod(A) / 100 + diag(runif(K, 0.02, 0.2), K)
      tau.hat <- rnorm(K)

      expect_equal(
        calc_bock_risk_fast(tau.hat, Sigma.hat),
        calc_bock_risk(tau.hat, Sigma.hat),
        tolerance = 1e-7
      )
      expect_equal(
        calc_stein_min_risk_fast(tau.hat, Sigma.hat),
        calc_stein_min_risk(tau.hat, Sigma.hat),
        tolerance = 1e-7
      )
      expect_equal(
        calc_dimmery_risk_fast(tau.hat, Sigma.hat),
        calc_dimmery_risk(tau.hat, Sigma.hat),
        tolerance = 1e-7
      )
    }
  }
})
