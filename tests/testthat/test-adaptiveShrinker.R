test_that("est.tau.dm", {

  # estimated difference in means
  mu.hat <- c(3, 5, 7, 9)
  tau.hat <- est.tau.dm(mu.hat)

  expect_equal(tau.hat, c(2, 4, 6))
})


test_that("est.tau.rosenman.js", {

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



test_that("est.tau.rosenman.js", {

  tau.hat.dm <- c(3, 5, 7)
  sigma2.hat.dm <- c(3, 6, 8)
  pos.part <- TRUE

  tau.hat.js <- est.tau.rosenman.js(tau.hat.dm, sigma2.hat.dm,
                                    pos.part = pos.part)


  mu.hat <- c(3, 5, 7, 9)
  tau.hat <- est.tau.dm(mu.hat)

  expect_equal(tau.hat, c(2, 4, 6))
})
