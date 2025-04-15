set.seed(345)

run.sim.K <- function()
{
  success <- rep(NA, 19)
  names(success) <- 2:20

  for (K in 2:20)
  {
    tau <- rep(2, K)
    Omega <- diag(100, K + 1)

    # save out success rate for each K
    success.K <- rep(NA, 20)

    # repeat
    for (i in 1:20)
    {
      stein.params <- calc.stein.params(tau, Omega)
      success.K[i] <- stein.params$trSigma > 4 * stein.params$sigma2.max
    }
    success[K] <- mean(success.K)
  }
  print(success)
}

run.sim.K()


# tau <- rep(1, K)
# Omega <- diag(rep(10, K + 1))
# 2    3    4    5    6    7    8    9   10   11   12   13   14   15   16   17
# NA 0.00 0.00 0.00 0.65 0.95 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00
# 18   19   20
# 1.00 1.00 1.00 1.00

# tau <- rep(1, K)
# Omega <- diag(rep(10, K + 1))
# 2    3    4    5    6    7    8    9   10   11   12   13   14   15   16   17
# NA 0.00 0.00 0.00 0.65 0.95 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00
# 18   19   20
# 1.00 1.00 1.00 1.00

# tau <- rep(10, K)
# Omega <- diag(rep(10, K + 1))
# 2    3    4    5    6    7    8    9   10   11   12   13   14   15   16   17
# NA 0.00 0.00 0.00 0.65 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00
# 18   19   20
# 1.00 1.00 1.00 1.00


# tau <- rep(2, K)
# Omega <- diag(rep(1, K + 1))
# 2    3    4    5    6    7    8    9   10   11   12   13   14   15   16   17
# NA 0.00 0.00 0.00 0.75 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00
# 18   19   20
# 1.00 1.00 1.00 1.00


# tau <- rep(2, K)
# Omega <- diag(c(1, rep(10, K)))
# 2    3    4    5    6    7    8    9   10   11   12   13   14   15   16   17
# NA 0.00 0.00 0.00 0.30 0.80 1.00 1.00 0.95 1.00 1.00 1.00 1.00 1.00 1.00 1.00
# 18   19   20
# 1.00 1.00 1.00 1.00

# set.seed(343)
# tau <- rep(2, K)
# Omega <- diag(rpois(K + 1, 3))
# 2    3    4    5    6    7    8    9   10   11   12   13   14   15   16   17   18
# NA 0.00 0.00 0.00 0.05 0.00 0.95 0.10 0.65 1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00
# 19   20
# 1.00 1.00 1.00

# set.seed(344)
# tau <- rep(2, K)
# Omega <- diag(rpois(K + 1, 3))
# 2    3    4    5    6    7    8    9   10   11   12   13   14   15   16   17   18
# NA 0.00 0.00 0.00 0.00 0.65 0.40 0.80 0.90 1.00 0.95 1.00 1.00 1.00 1.00 1.00 1.00
# 19   20
# 1.00 1.00 1.00


# set.seed(345)
# tau <- rep(2, K)
# Omega <- diag(rpois(K + 1, 3))
# 2    3    4    5    6    7    8    9   10   11   12   13   14   15   16   17   18
# NA 0.00 0.00 0.00 0.05 0.40 0.75 0.90 1.00 1.00 1.00 1.00 1.00 1.00 1.00 0.85 1.00
# 19   20
# 1.00 1.00 1.00



###################################

for (i in 1:20)
{
  p.tilde <- calc.bock.params(tau, Omega)
  print(p.tilde)
}

for (i in 1:20)
{
  set.seed(350 + i)
  stein.params <- calc.stein.params(tau, Omega)
  print(350 + i)
  print(stein.params$trSigma > 4 * stein.params$sigma2.max)
}


for (i in 1:20)
{
  vals <- gen.risk.data(tau, Omega)
  tau.hat <- vals$tau.hat
  Sigma.hat <- vals$Sigma.hat
  print(sort(diag(Sigma.hat)))

  sigma2.max <- max(diag(Sigma.hat))
  trSigma <- sum(diag(Sigma.hat))

  print(trSigma)
  print(sigma2.max)

  print(stein.params$trSigma > 4 * stein.params$sigma2.max)
}

for (k in 2:20)
{
  tau <- rep(0.1, k)
  Omega <- diag(rep(10, k + 1))
  Omega[3, 3] <- 1

  # save out success rate
  success.k <- rep(NA, 20)

  for (i in 1:20)
  {
    stein.params <- calc.stein.params(tau, Omega)
    success.k[i] <- stein.params$trSigma > 4 * stein.params$sigma2.max
  }

  print(k)
  print(mean(success.k))
}

test_that("p tilde condition is correct"){

  K <- 5
  tau <- rep(2, K)

  # control arm variance is VERY small
  set.seed(5)
  vars <- 1 + rpois(K + 1, 3)
  Omega <- diag(sort(vars))

  # at least sometimes TRUE for seed = 3
  # always FALSE for seed = 4
  # mix for seed = 5
  # mostly false for seed = 6

  success <- rep(NA, 20)
  for(i in 1:20)
  {
    vals <- gen.risk.data(tau, Omega)
    tau.hat <- vals$tau.hat
    Sigma.hat <- vals$Sigma.hat

    # compute preliminaries
    trSigma <- sum(diag(Sigma.hat))
    lambda.max <- max(eigen(Sigma.hat)$values)

    print(trSigma)
    print(sort(eigen(Sigma.hat)$values, decreasing = TRUE))
    print(trSigma > 2 * lambda.max)
    success[i] <- trSigma > 2 * lambda.max
  }

  p.tilde <- trSigma / lambda.max

  print(p.tilde > 2)
  print(trSigma > 2 * lambda.max)

  expect_equal(p.tilde > 2, trSigma > 2 * lambda.max)
}



}
