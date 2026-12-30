##################################################################
# The main, top-level functions to run the simulations
##################################################################


############################
# run iteration given a set of potential outcomes
############################

run.iter <- function(iter.id, N, mu0, tau,
                     Omega, dist, b1,
                     riskFunction,
                     print.progress = TRUE)
{

  # print.progress = TRUE
  # iter.id = 1

  Y <- gen.potential.outcomes(N, mu0, tau, Omega, dist)

  # sequential (risk minimization) experiment
  out.iter.rm <- run.rm(Y, b1, riskFunction, print.progress)
  out.mse.rm <- evaluate.iter(
    tau,
    out.iter.rm$tau.hat.dm.list,
    out.iter.rm$Sigma.hat.dm.list
  )

  iter.data.rm        <- out.iter.rm$iter.data
  iter.data.rm$mse.dm <- out.mse.rm$mse.dm
  # base parts
  iter.data.rm$mse.bk.bas <- out.mse.rm$mse.bk.bas
  iter.data.rm$mse.sm.bas <- out.mse.rm$mse.sm.bas
  iter.data.rm$mse.di.bas <- out.mse.rm$mse.di.bas
  # positive parts
  iter.data.rm$mse.bk.pos <- out.mse.rm$mse.bk.pos
  iter.data.rm$mse.sm.pos <- out.mse.rm$mse.sm.pos
  iter.data.rm$mse.di.pos <- out.mse.rm$mse.di.pos

  exp.data <- iter.data.rm %>%
    mutate(iter.id = iter.id) %>%
    relocate(iter.id)

  return(exp.data)
}

############################
# run experiment with one set of potential outcomes
############################

run.experiment <- function(
    N, mu0, tau, Omega, dist, b1, n.iters,
    riskFunction = calc.bock.risk,
    print.progress = TRUE
)
{
  # debug
  # riskFunction = calc.bock.risk
  # riskFunction = calc_bock_risk
  # riskFunction = calc.ney.risk

  # run across all iterations
  exp.results <- purrr::map(
    1:n.iters,
    ~run.iter(.x, N, mu0, tau, Omega, dist, b1,
              riskFunction, print.progress),
    .progress = TRUE
  ) %>%
  list_rbind()

  return(exp.results)
}

############################
# Generate potential outcomes
############################

gen.potential.outcomes <- function(N, mu0, tau, Omega, dist)
{
  # generate true potential outcomes
  K  <- nrow(Omega) - 1
  mu <- c(mu0, mu0 + tau)

  if (dist == "normal")
  {
    Y <- mvrnorm(n = N, mu = mu, Sigma = Omega)
  } else if (dist == "chi")
  {
    df <- 4
    Y <- matrix(NA, nrow = N, ncol = K + 1)

    # mean of non-central chi square is ncp + df
    for (k in 1:(K + 1))
    {
      Y[,k] <- rchisq(N, df = df, ncp = mu[k] - df)
    }
  } else if (dist == "t")
  {
    Y <- matrix(NA, nrow = N, ncol = K + 1)

    # ensure the sample mean is close to mu
    df <- 4
    factor <- sqrt(df / 2) * gamma((df - 1) / 2) / gamma(df / 2)
    ncp <- mu / factor
    for (k in 1:(K + 1))
    {
      Y[,k] <- rt(N, df = df, ncp = ncp[k])
    }
  } else if (dist == "beta")
  {
    # normalise the means to ensure < 1
    mu <- mu / sum(mu)
    Y <- matrix(NA, nrow = N, ncol = K + 1)
    for (k in 1:(K + 1))
    {
      Y[,k] <- rbeta(N, shape1 = 2, shape2 = 2 * (1 - mu[k]) / mu[k])
    }
  } else if (dist == "exponential")
  {
    Y <- matrix(NA, nrow = N, ncol = K + 1)
    for (k in 1:(K + 1))
    {
      # mean is 1/rate
      Y[,k] <- rexp(N, rate = 1/mu[k])
    }
  } else if (dist == "binary")
  {
    # normalise the means to ensure < 1
    mu <- mu / sum(mu)
    Y <- matrix(NA, nrow = N, ncol = K + 1)

    for (k in 1:(K + 1))
    {
      Y[,k] <- rbinom(N, size = 1, prob = mu[k])
    }
  } else if (dist == "poisson")
  {
    Y <- matrix(NA, nrow = N, ncol = K + 1)
    for (k in 1:(K + 1))
    {
      Y[,k] <- rpois(N, lambda = mu[k])
    }
  } else
  {
    stop(paste("Unknown distribution:", dist))
  }

  # check that the mean is somewhat nearby the intended value
  # apply(Y, 2, mean)

  return(Y)
}

############################
# Sequential risk minimization (rm) approach
############################

run.rm <- function(Y, b1,
                   riskFunction = calc.bock.risk,
                   print.progress = TRUE)
{
  # debug
  # riskFunction = calc.bock.risk

  K <- ncol(Y) - 1
  N <- nrow(Y)

  # store treatment assignment and Yobs
  W    <- NULL
  Yobs <- NULL

  # for fast computation of means and variances
  running.sums         <- rep(0, K + 1)
  running.square.sums  <- rep(0, K + 1)
  running.sample.sizes <- rep(0, K + 1)

  # save out running results
  tau.hat.dm.list <- list()
  Sigma.hat.dm.list <- list()

  # NOTE: for loop to be replaced if too slow
  for (i in 1:N)
  {
    # print progress
    if (print.progress)
    {
      if (i %% 100 == 0)
      {
        system(sprintf('echo "Progress: %s out of %s"', i, N))
      }
    }

    # calculate current estimates of mean and variance
    mu.hat <- running.sums / running.sample.sizes

    # estimate variance components
    V.hat <- running.square.sums / running.sample.sizes - mu.hat^2

    if (i <= b1)
    {
      # rotate through arms in a fixed manner
      W[i] <- i %% (K + 1)

      # actual randomization
      # W[i] <- sample(0:K, 1)
    } else
    {
      if (is.character(riskFunction) && riskFunction == "cr")
      {
        W[i] <- i %% (K + 1)
      } else if (any(mu.hat == 0))
      {
        # for binary outcomes, we can end up with no observed successes!
        # if this happens, keep doing static assignments until this is fixed
        W[i] <- i %% (K + 1)
        print(paste("Warning: risk minimization not started. b1:",
                    b1, "unit:", i))
      } else
      {
        # estimate the projected risk for each arm
        projected.risk.function <- function(k)
        {
          ss <- running.sample.sizes
          ss[k + 1] <- ss[k + 1] + 1
          return(calc.risk.wrapper(ss, mu.hat, V.hat,
                                   riskFunction = riskFunction))
        }
        risks <- purrr::map_dbl(0:K, ~projected.risk.function(.x))

        # select the treatment assignment
        W[i] <- which.min(risks) - 1
      }
    }

    # record observed outcome
    Yobs[i] <- Y[i, W[i] + 1]

    # save out the values in order to calculate risk later
    vals <- calc.tau.Sigma(running.sample.sizes, mu.hat, V.hat)
    tau.hat.dm.list[[i]] <- vals$tau.hat
    Sigma.hat.dm.list[[i]] <- vals$Sigma.hat

    # update all the running data
    running.sums[W[i] + 1] <- running.sums[W[i] + 1] + Yobs[i]
    running.square.sums[W[i] + 1] <- running.square.sums[W[i] + 1] + Yobs[i]^2
    running.sample.sizes[W[i] + 1] <- running.sample.sizes[W[i] + 1] + 1
  }

  # save final data
  iter.data <- tibble(
    unit.id = 1:N,
    W = W,
    Yobs = Yobs
  )

  return(list(iter.data = iter.data,
              tau.hat.dm.list = tau.hat.dm.list,
              Sigma.hat.dm.list = Sigma.hat.dm.list))
}


############################
# evaluate iteration by calculating the true MSE
############################

evaluate.iter <- function(tau, tau.hat.dm.list, Sigma.hat.dm.list)
{
  # debug
  # tau.hat.dm.list <- out.iter.rm$tau.hat.dm.list
  # Sigma.hat.dm.list <- out.iter.rm$Sigma.hat.dm.list

  # calculate the MSE for difference in means
  tau.hat.dm.mse <- calc.mse.wrapper(tau.hat.dm.list, tau)

  # take the sum of each row to get compound MSE
  tau.hat.dm.compound.mse <- rowSums(tau.hat.dm.mse)

  # est.function = function used to estimate treatment effect vector tau
  # example: the bock estimating function
  calc.compound.mse <- function(est.function, pos.part)
  {
    delta.list <- map2(
      tau.hat.dm.list,
      Sigma.hat.dm.list,
      ~est.function(tau.hat.dm = .x, Sigma.hat.dm = .y, pos.part)
    )
    delta.mse <- calc.mse.wrapper(delta.list, tau)
    delta.compound.mse <- rowSums(delta.mse)
    return(delta.compound.mse)
  }

  # Bock estimator
  delta.b.bas.compound.mse <- calc.compound.mse(est.delta.b, pos.part = FALSE)
  delta.b.pos.compound.mse <- calc.compound.mse(est.delta.b, pos.part = TRUE)

  # Dimmery estimator
  delta.d.bas.compound.mse <- calc.compound.mse(est.delta.d, pos.part = FALSE)
  delta.d.pos.compound.mse <- calc.compound.mse(est.delta.d, pos.part = TRUE)

  # Stein-min estimator
  delta.s.bas.compound.mse <- calc.compound.mse(est.delta.s, pos.part = FALSE)
  delta.s.pos.compound.mse <- calc.compound.mse(est.delta.s, pos.part = TRUE)

  return(list(mse.dm = tau.hat.dm.compound.mse,
              mse.bk.bas = delta.b.bas.compound.mse,
              mse.di.bas = delta.d.bas.compound.mse,
              mse.sm.bas = delta.s.bas.compound.mse,
              mse.bk.pos = delta.b.pos.compound.mse,
              mse.di.pos = delta.d.pos.compound.mse,
              mse.sm.pos = delta.s.pos.compound.mse))
}
