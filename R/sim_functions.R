##################################################################
# The main, top-level functions to run the simulations
##################################################################


############################
# run simulation given a set of potential outcomes
############################

# run a sequential experiment with a given risk function
seqExp <- function(Y, b1, riskFunction, print.progress)
{

  out.sim.rm <- run.rm(Y, b1, riskFunction1, print.progress)
  out.mse.rm <- evaluate.sim(
    tau, out.sim.rm$tau.hat.dm.list, out.sim.rm$Sigma.hat.dm.list
  )

  sim.data.rm        <- out.sim.rm$sim.data
  sim.data.rm$mse.dm <- out.mse.rm$mse.dm
  sim.data.rm$mse.bk <- out.mse.rm$mse.bk
  sim.data.rm$mse.sm <- out.mse.rm$mse.sm
  sim.data.rm$mse.di <- out.mse.rm$mse.di

  return(sim.data.rm)

}

# run simulation
run.sim <- function(sim.id, N, mu0, tau, Omega, b1, riskFunction1, riskFunction2,
                    print.progress = TRUE)
{

  Y <- gen.potential.outcomes(N, mu0, tau, Omega)

  # sequential experiments
  sim.data.rm1 <- seqExp(Y, b1, riskFunction1, print.progress)
  sim.data.rm2 <- seqExp(Y, b1, riskFunction2, print.progress)

  # completely randomized experiment
  out.sim.cr <- run.cr(Y, print.progress)
  out.mse.cr <- evaluate.sim(
    tau, out.sim.cr$tau.hat.dm.list, out.sim.cr$Sigma.hat.dm.list
  )
  sim.data.cr        <- out.sim.cr$sim.data
  sim.data.cr$mse.dm <- out.mse.cr$mse.dm
  sim.data.cr$mse.bk <- out.mse.cr$mse.bk
  sim.data.cr$mse.sm <- out.mse.cr$mse.sm
  sim.data.cr$mse.di <- out.mse.cr$mse.di

  # merge the results
  exp.data <- sim.data.rm1 %>%
    inner_join(sim.data.rm2, by = "id",
               suffix = c(".rm1", ".rm2")) %>%
    inner_join(sim.data.cr, by = "id",
               suffix = c("", ".cr")) %>%
    mutate(sim.id = sim.id) %>%
    relocate(sim.id)

  return(exp.data)
}

############################
# run experiment with one set of potential outcomes
############################

run.experiment <- function(
    N, mu0, tau, Omega, b1, n.sims,
    riskFunction1 = calc.bock.risk,
    riskFunction2 = calc.ney.risk,
    print.progress = TRUE
)
{
  # run across all simulations
  exp.results <- purrr::map(
    1:n.sims,
    ~run.sim(.x, N, mu0, tau, Omega, b1,
             riskFunction1, riskFunction2, print.progress),
    .progress = TRUE
  ) %>%
  list_rbind()

  return(exp.results)
}

############################
# Generate potential outcomes
############################

gen.potential.outcomes <- function(N, mu0, tau, Omega)
{
  # generate true potential outcomes
  K  <- nrow(Omega) - 1
  mu <- c(mu0, mu0 + tau)
  Y <- mvrnorm(n = N, mu = mu, Sigma = Omega)

  return(Y)
}

############################
# Sequential risk minimization (rm) approach
############################

run.rm <- function(Y, b1, riskFunction = calc.bock.risk,
                   print.progress = TRUE)
{
  # debug
  # riskFunction = calc.bock.risk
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
  sim.data <- tibble(
    id = 1:N,
    W = W,
    Yobs = Yobs
  )

  return(list(sim.data = sim.data,
              tau.hat.dm.list = tau.hat.dm.list,
              Sigma.hat.dm.list = Sigma.hat.dm.list))
}



############################
# Complete randomization (cr) approach
############################

run.cr <- function(Y, print.progress = TRUE)
{
  # useful quantities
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

    # assign treatment in a fixed way
    W[i] <- i %% (K + 1)

    # assign treatment randomly
    # W[i] <- sample(0:K, 1)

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
  sim.data <- tibble(
    id = 1:N,
    W = W,
    Yobs = Yobs
  )

  return(list(sim.data = sim.data,
              tau.hat.dm.list = tau.hat.dm.list,
              Sigma.hat.dm.list = Sigma.hat.dm.list))
}


############################
# evaluate simulation by calculating the true MSE
############################

evaluate.sim <- function(tau, tau.hat.dm.list, Sigma.hat.dm.list)
{
  # debug
  # tau.hat.dm.list <- out.sim.rm$tau.hat.dm.list
  # Sigma.hat.dm.list <- out.sim.rm$Sigma.hat.dm.list

  # calculate the true risk for difference in means
  tau.hat.dm.mse <- calc.mse.wrapper(tau.hat.dm.list, tau)

  # take the sum of each row to get compound risk
  tau.hat.dm.compound.mse <- rowSums(tau.hat.dm.mse)

  # est.function = function used to estimate treatment effect
  calc.compound.mse <- function(est.function)
  {
    delta.list <- map2(
      tau.hat.dm.list,
      Sigma.hat.dm.list,
      ~est.function(tau.hat.dm = .x, Sigma.hat.dm = .y)
    )
    delta.mse <- calc.mse.wrapper(delta.list, tau)
    delta.compound.mse <- rowSums(delta.mse)
    return(delta.compound.mse)
  }

  # Bock estimator
  delta.b.compound.mse <- calc.compound.mse(est.delta.b)

  # Dimmery estimator
  delta.d.compound.mse <- calc.compound.mse(est.delta.d)

  # stein-min estimator
  delta.s.compound.mse <- calc.compound.mse(est.delta.s)

  return(list(mse.dm = tau.hat.dm.compound.mse,
              mse.bk = delta.b.compound.mse,
              mse.di = delta.d.compound.mse,
              mse.sm = delta.s.compound.mse))
}
