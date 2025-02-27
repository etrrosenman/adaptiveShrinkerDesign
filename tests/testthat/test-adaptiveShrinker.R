test_that("est.tau.dm", {

  # estimated difference in means
  mu.hat <- c(3, 5, 7, 9)
  tau.hat <- est.tau.dm(mu.hat)

  expect_equal(tau.hat, c(2, 4, 6))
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
