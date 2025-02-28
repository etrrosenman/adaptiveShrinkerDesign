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
  # everything else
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



# test_that("est.tau.rosenman.js", {
#
#   tau.hat.dm <- c(3, 5, 7)
#   sigma2.hat.dm <- c(3, 6, 8)
#   pos.part <- TRUE
#
#   tau.hat.js <- est.tau.rosenman.js(tau.hat.dm, sigma2.hat.dm,
#                                     pos.part = pos.part)
#
#
#   mu.hat <- c(3, 5, 7, 9)
#   tau.hat <- est.tau.dm(mu.hat)
#
#   expect_equal(tau.hat, c(2, 4, 6))
# })
