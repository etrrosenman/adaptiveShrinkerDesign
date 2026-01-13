library(testthat)
library(expm)
library(MASS)
library(Rcpp)
library(RColorBrewer)

sourceCpp(here::here("R", "sim_helpers_risk.cpp"))

gen.risk.data <- function()
{
  K <- 5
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

test_that("Bock matches for Rcpp and R", {

  vals <- gen.risk.data()
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  risk.r <- unlist(calc.bock.risk(tau.hat, Sigma.hat)[1,])
  risk.rcpp <- unlist(calc_bock_risk(tau.hat, Sigma.hat))

  expect_equal(risk.r, risk.rcpp)
})


test_that("Dimmery matches for Rcpp and R", {

  vals <- gen.risk.data()
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  risk.r <- unlist(calc.dimmery.risk(tau.hat, Sigma.hat)[1,])
  risk.rcpp <- unlist(calc_dimmery_risk(tau.hat, Sigma.hat))

  expect_equal(risk.r, risk.rcpp)
})


test_that("Dimmery matches for Rcpp and R", {

  vals <- gen.risk.data()
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  risk.r <- unlist(calc.dimmery.risk(tau.hat, Sigma.hat)[1,])
  risk.rcpp <- unlist(calc_dimmery_risk(tau.hat, Sigma.hat))

  expect_equal(risk.r, risk.rcpp)
})


test_that("Stein min matches for Rcpp and R", {

  vals <- gen.risk.data()
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat

  risk.r <- unlist(calc.stein.min.risk(tau.hat, Sigma.hat)[1,])
  risk.rcpp <- unlist(calc_stein_min_risk(tau.hat, Sigma.hat))

  expect_equal(risk.r, risk.rcpp)
})
