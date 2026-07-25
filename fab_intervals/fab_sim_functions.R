##################################################################
# The main, top-level functions to run the simulations
##################################################################


############################
# run iteration given a set of potential outcomes
############################

run.iter <- function(iter.id, N, mu0, tau, Omega, b1,
                     riskFunction,
                     iter.seed = NULL,
                     keep.trajectories = FALSE,
                     print.progress = TRUE)
{

  # print.progress = TRUE
  if (!is.null(iter.seed)) set.seed(iter.seed)

  Y <- gen.potential.outcomes(N, mu0, tau, Omega)

  # sequential (risk minimization) experiment
  out.iter.rm <- run.rm(Y, b1, riskFunction, keep.trajectories, print.progress)
  iter.data.rm <- out.iter.rm$iter.data

  if (keep.trajectories)
  {
    out.mse.rm <- evaluate.iter(
      tau,
      out.iter.rm$tau.hat.dm.list,
      out.iter.rm$Sigma.hat.dm.list
    )

    iter.data.rm$mse.dm <- out.mse.rm$mse.dm
    # base parts
    iter.data.rm$mse.bk.bas <- out.mse.rm$mse.bk.bas
    iter.data.rm$mse.sm.bas <- out.mse.rm$mse.sm.bas
    iter.data.rm$mse.di.bas <- out.mse.rm$mse.di.bas
    # positive parts
    iter.data.rm$mse.bk.pos <- out.mse.rm$mse.bk.pos
    iter.data.rm$mse.sm.pos <- out.mse.rm$mse.sm.pos
    iter.data.rm$mse.di.pos <- out.mse.rm$mse.di.pos
  }

  exp.data <- iter.data.rm %>%
    mutate(iter.id = iter.id) %>%
    relocate(iter.id)

  return(exp.data)
}

############################
# run experiment with one set of potential outcomes
############################

run.experiment <- function(
    N, mu0, tau, Omega, b1, n.iters,
    riskFunction = calc.bock.risk,
    riskFunction.name = NULL,
    keep.trajectories = FALSE,
    parallel = FALSE,
    n.cores = NULL,
    seed = NULL,
    worker.codedir = getOption("adaptiveShrinkerDesign.codedir", NULL),
    show.progress = TRUE,
    print.progress = TRUE
)
{
  # debug
  # riskFunction = calc.bock.risk
  # riskFunction = calc_bock_risk
  # riskFunction = calc.ney.risk

  if (!is.null(seed)) set.seed(seed)
  iter.seeds <- sample.int(.Machine$integer.max, n.iters)
  if (is.null(n.cores))
  {
    n.cores <- parallel::detectCores()
    if (is.na(n.cores)) n.cores <- 2L
    n.cores <- max(1L, n.cores - 1L)
  }

  run.one <- function(iter.id) {
    run.iter(iter.id, N, mu0, tau, Omega, b1,
             riskFunction = riskFunction,
             iter.seed = iter.seeds[iter.id],
             keep.trajectories = keep.trajectories,
             print.progress = print.progress)
  }

  if (show.progress)
  {
    pb <- txtProgressBar(min = 0, max = n.iters, style = 3)
    on.exit(close(pb), add = TRUE)
  }

  if (parallel && n.cores > 1L && .Platform$OS.type == "windows")
  {
    if (is.null(worker.codedir) || worker.codedir == "")
    {
      stop("Windows parallel requires worker.codedir or option('adaptiveShrinkerDesign.codedir').")
    }

    if (!is.character(riskFunction) && is.null(riskFunction.name))
    {
      stop("Windows parallel requires riskFunction.name for function-valued risk functions.")
    }

    worker.count <- min(n.cores, n.iters)
    chunk.size <- min(n.iters, max(worker.count, ceiling(n.iters / 100L)))
    chunks <- split(1:n.iters, ceiling(seq_along(1:n.iters) / chunk.size))

    cl <- parallel::makeCluster(worker.count)
    on.exit(parallel::stopCluster(cl), add = TRUE)

    init.worker <- function(worker.codedir)
    {
      library(expm)
      library(MASS)
      library(pracma)
      library(purrr)
      library(tibble)
      library(dplyr)
      library(Rcpp)

      source(file.path(worker.codedir, "fab_intervals", "fab_sim_helpers.R"))
      source(file.path(worker.codedir, "R", "sim_helpers_risk.R"))
      source(file.path(worker.codedir, "fab_intervals", "fab_sim_functions.R"))
      sourceCpp(file.path(worker.codedir, "R", "sim_helpers_risk.cpp"))
      NULL
    }

    for (worker.idx in seq_along(cl))
    {
      worker <- cl[worker.idx]
      class(worker) <- class(cl)
      parallel::clusterCall(worker, init.worker, worker.codedir)
    }

    run.one.on.worker <- function(iter.id, N, mu0, tau, Omega, b1,
                                  iter.seeds, riskFunction,
                                  riskFunction.name, keep.trajectories)
    {
      set.seed(iter.seeds[iter.id])
      worker.risk.function <- riskFunction
      if (!is.character(worker.risk.function))
      {
        worker.risk.function <- get(riskFunction.name, envir = .GlobalEnv)
      }

      run.iter(iter.id, N, mu0, tau, Omega, b1,
               riskFunction = worker.risk.function,
               keep.trajectories = keep.trajectories,
               print.progress = FALSE)
    }

    exp.results <- vector("list", n.iters)
    completed <- 0L
    for (chunk in chunks)
    {
      chunk.results <- parallel::parLapplyLB(
        cl,
        chunk,
        run.one.on.worker,
        N = N,
        mu0 = mu0,
        tau = tau,
        Omega = Omega,
        b1 = b1,
        iter.seeds = iter.seeds,
        riskFunction = riskFunction,
        riskFunction.name = riskFunction.name,
        keep.trajectories = keep.trajectories
      )
      exp.results[chunk] <- chunk.results
      completed <- completed + length(chunk)
      if (show.progress) setTxtProgressBar(pb, completed)
    }

    exp.results <- exp.results %>%
      list_rbind()

    return(exp.results)
  }

  # Forked workers inherit sourceCpp symbols, avoiding furrr/PSOCK serialization
  # problems with Rcpp-backed risk functions.
  if (parallel && n.cores > 1L)
  {
    worker.count <- min(n.cores, n.iters)
    chunk.size <- min(n.iters, max(worker.count, ceiling(n.iters / 100L)))
    chunks <- split(1:n.iters, ceiling(seq_along(1:n.iters) / chunk.size))

    exp.results <- vector("list", n.iters)
    completed <- 0L
    for (chunk in chunks)
    {
      chunk.results <- parallel::mclapply(
        chunk,
        FUN = run.one,
        mc.cores = min(worker.count, length(chunk)),
        mc.preschedule = TRUE,
        mc.set.seed = FALSE
      )
      exp.results[chunk] <- chunk.results
      completed <- completed + length(chunk)
      if (show.progress) setTxtProgressBar(pb, completed)
    }

    exp.results <- exp.results %>%
      list_rbind()
  } else
  {
    exp.results <- vector("list", n.iters)
    for (iter.id in 1:n.iters)
    {
      exp.results[[iter.id]] <- run.one(iter.id)
      if (show.progress) setTxtProgressBar(pb, iter.id)
    }

    exp.results <- exp.results %>%
      list_rbind()
  }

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
# Candidate risk helpers
############################

calc.Sigma.from.ss <- function(ss, V.hat)
{
  K <- length(ss) - 1
  Sigma.hat <- matrix(V.hat[1] / ss[1], nrow = K, ncol = K)
  diag(Sigma.hat) <- diag(Sigma.hat) + V.hat[-1] / ss[-1]
  return(Sigma.hat)
}

############################
# Sequential risk minimization (rm) approach
############################

run.rm <- function(Y, b1,
                   riskFunction = calc.bock.risk,
                   keep.trajectories = FALSE,
                   print.progress = TRUE)
{
  # debug
  # riskFunction = calc.bock.risk

  K <- ncol(Y) - 1
  N <- nrow(Y)

  # store treatment assignment and Yobs
  W    <- integer(N)
  Yobs <- numeric(N)

  # for fast computation of means and variances
  running.sums         <- rep(0, K + 1)
  running.square.sums  <- rep(0, K + 1)
  running.sample.sizes <- rep(0, K + 1)

  # save out running results
  tau.hat.dm.list <- if (keep.trajectories) vector("list", N) else NULL
  Sigma.hat.dm.list <- if (keep.trajectories) vector("list", N) else NULL

  # NOTE: for loop to be replaced if too slow
  for (i in 1:N)
  {
    # print progress
    if (print.progress)
    {
      if (i %% 100 == 0)
      {
        message(sprintf("Progress: %s out of %s", i, N))
      }
    }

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
      } else
      {
        # calculate current estimates of mean and variance
        mu.hat <- running.sums / running.sample.sizes
        V.hat <- running.square.sums / running.sample.sizes - mu.hat^2
        tau.hat <- mu.hat[-1] - mu.hat[1]

        # estimate the projected risk for each arm
        risks <- numeric(K + 1)
        for (k in 0:K)
        {
          ss <- running.sample.sizes
          ss[k + 1] <- ss[k + 1] + 1
          risks[k + 1] <- riskFunction(tau.hat, calc.Sigma.from.ss(ss, V.hat))
        }

        # select the treatment assignment
        W[i] <- which.min(risks) - 1
      }
    }

    # record observed outcome
    Yobs[i] <- Y[i, W[i] + 1]

    if (keep.trajectories)
    {
      mu.hat <- running.sums / running.sample.sizes
      V.hat <- running.square.sums / running.sample.sizes - mu.hat^2

      # save out the values in order to calculate risk later
      vals <- calc.tau.Sigma(running.sample.sizes, mu.hat, V.hat)
      tau.hat.dm.list[[i]] <- vals$tau.hat
      Sigma.hat.dm.list[[i]] <- vals$Sigma.hat
    }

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
