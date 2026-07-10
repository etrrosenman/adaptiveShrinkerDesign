##################################################################
# The main, top-level functions to run the simulations
##################################################################


############################
# run iteration given a set of potential outcomes
############################

run.iter <- function(iter.id, N, mu0, tau, Omega, b1,
                     riskFunction,
                     keep.trajectories = TRUE,
                     print.progress = TRUE)
{

  # print.progress = TRUE

  Y <- gen.potential.outcomes(N, mu0, tau, Omega)

  # sequential (risk minimization) experiment
  out.iter.rm <- run.rm(Y, b1, riskFunction, keep.trajectories, print.progress)
  iter.data.rm        <- out.iter.rm$iter.data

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
    print.progress = TRUE,
    parallel.iterations = FALSE,
    keep.trajectories = TRUE,
    aggregate.iterations = FALSE,
    n.cores = NULL,
    worker.codedir = getOption("adaptiveShrinkerDesign.codedir", NULL)
)
{
  # debug
  # riskFunction = calc.bock.risk
  # riskFunction = calc_bock_risk
  # riskFunction = calc.ney.risk

  if (parallel.iterations && n.iters > 1)
  {
    if (is.null(n.cores))
    {
      n.cores <- max(1, min(n.iters, parallel::detectCores()))
    }

    iter.seeds <- sample.int(.Machine$integer.max, n.iters)
    pb <- NULL
    if (print.progress)
    {
      pb <- txtProgressBar(min = 0, max = n.iters, style = 3)
      on.exit(close(pb), add = TRUE)
    }

    run.iter.with.seed <- function(iter.id)
    {
      set.seed(iter.seeds[iter.id])
      run.iter(iter.id, N, mu0, tau, Omega, b1,
               riskFunction, keep.trajectories = keep.trajectories,
               print.progress = FALSE)
    }

    add.aggregate.result <- function(result)
    {
      mse.cols <- names(result)[startsWith(names(result), "mse")]
      if (length(mse.cols) == 0)
      {
        stop("aggregate.iterations requires trajectory MSE columns.")
      }

      if (is.null(aggregate.sums))
      {
        aggregate.cols <<- mse.cols
        aggregate.sums <<- as.matrix(result[mse.cols])
      } else
      {
        aggregate.sums <<- aggregate.sums + as.matrix(result[aggregate.cols])
      }
    }

    if (.Platform$OS.type == "windows")
    {
      if (is.null(worker.codedir) || worker.codedir == "")
      {
        stop("Windows parallel.iterations requires worker.codedir or option('adaptiveShrinkerDesign.codedir').")
      }

      if (!is.character(riskFunction) && is.null(riskFunction.name))
      {
        stop("Windows parallel.iterations requires riskFunction.name for function-valued risk functions.")
      }

      worker.count <- min(n.cores, n.iters)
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

        source(file.path(worker.codedir, "R", "sim_helpers.R"))
        source(file.path(worker.codedir, "R", "sim_helpers_risk.R"))
        source(file.path(worker.codedir, "R", "sim_functions.R"))
        sourceCpp(file.path(worker.codedir, "R", "sim_helpers_risk.cpp"))
        NULL
      }

      for (worker.idx in seq_along(cl))
      {
        worker <- cl[worker.idx]
        class(worker) <- class(cl)
        parallel::clusterCall(worker, init.worker, worker.codedir)
      }

      run.iter.on.worker <- function(iter.id, N, mu0, tau, Omega, b1,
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
                 worker.risk.function,
                 keep.trajectories = keep.trajectories,
                 print.progress = FALSE)
      }

      aggregate.sums <- NULL
      aggregate.cols <- NULL
      completed <- 0L
      chunk.size <- min(n.iters, max(worker.count, ceiling(n.iters / 100L)))
      chunks <- split(seq_len(n.iters), ceiling(seq_along(seq_len(n.iters)) / chunk.size))
      results <- if (aggregate.iterations) NULL else vector("list", n.iters)

      for (chunk in chunks)
      {
        chunk.results <- parallel::parLapplyLB(
          cl,
          chunk,
          run.iter.on.worker,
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

        if (aggregate.iterations)
        {
          for (result in chunk.results)
          {
            add.aggregate.result(result)
          }
        } else
        {
          results[chunk] <- chunk.results
        }

        completed <- completed + length(chunk)
        if (print.progress)
        {
          setTxtProgressBar(pb, completed)
        }
      }

      if (aggregate.iterations)
      {
        exp.results <- as_tibble(aggregate.sums / n.iters)
        exp.results <- add_column(exp.results, unit.id = seq_len(N), .before = 1)
      } else
      {
        exp.results <- list_rbind(results)
      }

      return(exp.results)
    }

    next.iter <- 1
    completed <- 0
    jobs <- list()
    iter.by.pid <- list()
    results <- if (aggregate.iterations) NULL else vector("list", n.iters)
    aggregate.sums <- NULL
    aggregate.cols <- NULL

    while (completed < n.iters)
    {
      while (next.iter <= n.iters && length(jobs) < n.cores)
      {
        job <- parallel::mcparallel(
          run.iter.with.seed(next.iter)
        )
        pid <- as.character(job$pid)
        jobs[[pid]] <- job
        iter.by.pid[[pid]] <- next.iter
        next.iter <- next.iter + 1
      }

      collected <- parallel::mccollect(jobs, wait = FALSE)
      if (length(collected) == 0)
      {
        Sys.sleep(0.1)
        next
      }

      for (pid in names(collected))
      {
        iter.id <- iter.by.pid[[pid]]
        if (aggregate.iterations)
        {
          add.aggregate.result(collected[[pid]])
        } else
        {
          results[[iter.id]] <- collected[[pid]]
        }
        jobs[[pid]] <- NULL
        iter.by.pid[[pid]] <- NULL
        completed <- completed + 1

        if (print.progress)
        {
          setTxtProgressBar(pb, completed)
        }
      }
    }

    if (aggregate.iterations)
    {
      exp.results <- as_tibble(aggregate.sums / n.iters)
      exp.results <- add_column(exp.results, unit.id = seq_len(N), .before = 1)
    } else
    {
      exp.results <- list_rbind(results)
    }
  } else
  {
    if (aggregate.iterations)
    {
      aggregate.sums <- NULL
      aggregate.cols <- NULL
      if (print.progress)
      {
        pb <- txtProgressBar(min = 0, max = n.iters, style = 3)
        on.exit(close(pb), add = TRUE)
      }

      for (iter.id in 1:n.iters)
      {
        result <- run.iter(iter.id, N, mu0, tau, Omega, b1,
                           riskFunction,
                           keep.trajectories = keep.trajectories,
                           print.progress = FALSE)
        mse.cols <- names(result)[startsWith(names(result), "mse")]
        if (length(mse.cols) == 0)
        {
          stop("aggregate.iterations requires trajectory MSE columns.")
        }

        if (is.null(aggregate.sums))
        {
          aggregate.cols <- mse.cols
          aggregate.sums <- as.matrix(result[mse.cols])
        } else
        {
          aggregate.sums <- aggregate.sums + as.matrix(result[aggregate.cols])
        }

        if (print.progress)
        {
          setTxtProgressBar(pb, iter.id)
        }
      }

      exp.results <- as_tibble(aggregate.sums / n.iters)
      exp.results <- add_column(exp.results, unit.id = seq_len(N), .before = 1)
    } else
    {
      # run across all iterations
      exp.results <- purrr::map(
        1:n.iters,
        ~run.iter(.x, N, mu0, tau, Omega, b1,
                  riskFunction,
                  keep.trajectories = keep.trajectories,
                  print.progress = FALSE),
        .progress = print.progress
      ) %>%
      list_rbind()
    }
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
# Sequential risk minimization (rm) approach
############################

run.rm <- function(Y, b1,
                   riskFunction = calc.bock.risk,
                   keep.trajectories = TRUE,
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

    if (keep.trajectories)
    {
      # save out the values in order to calculate risk later
      mu.hat <- running.sums / running.sample.sizes
      V.hat <- running.square.sums / running.sample.sizes - mu.hat^2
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
