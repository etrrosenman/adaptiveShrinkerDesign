############################
# Summarise and process output
############################

# exp.design = experimental design

summarise.output.tau <- function(sim.output.tau, exp.design)
{
  # true DGP values
  truth.results.tau <- sim.output.tau %>%
    filter(estimator == "truth")

  # simulation results
  sim.results.tau <- sim.output.tau %>%
    filter(estimator != "truth")

  expIDs <- unique(sim.results.tau$expID)

  # calculate squared error (se)
  se.results.tau <- NULL
  for (e in expIDs)
  {
    # filter to this experiment only
    exp.output.tau <- sim.results.tau %>%
      filter(expID == e)
    exp.output.truth <- truth.results.tau %>%
      filter(expID == e)

    # (estimated value - true value)^2
    exp.se.results <- map2_dfr(
      exp.output.tau[, 4:(K + 3)],
      exp.output.truth[, 4:(K + 3)],
      ~(.x - .y)^2
    )
    exp.se.results <- bind_cols(exp.output.tau[,1:3], exp.se.results)
    se.results.tau <- bind_rows(se.results.tau, exp.se.results)
  }

  # calculate mean squared error across simulations
  mse.results.tau <- se.results.tau %>%
    group_by(expID, estimator) %>%
    summarise(across(starts_with("Tau"), mean))

  # calculate compound mean squared error across arms
  compound.mse.tau <- mse.results.tau %>%
    mutate(compound.mse = rowSums(across(starts_with("Tau")))) %>%
    dplyr::select(expID, estimator, compound.mse)

  compound.mse.tau <- compound.mse.tau %>%
    mutate(design = exp.design)

  return(compound.mse.tau)
}

############################
# generate plot
# compound MSE
############################

gen.plot.compound.mse <- function(compound.mse.data)
{

  # generate plot
  plot.tau <-
    ggplot(compound.mse.data, aes(x = compound.mse,
                              y = expID,
                              colour = design,
                              shape = estimator)) +
    geom_point() +
    xlab("Compound MSE") +
    ylab("Experiment") +
    theme_minimal() +
    # scale_y_continuous(breaks = seq(0, n.sims, 1)) +
    ggtitle("Estimation of Tau")

  return(plot.tau)
}

############################
# generate plot
# percent change in compound MSE between naive and shrinkage estimator
# figure 3 in Dimmery et. al.
############################

gen.plot.change.compound.mse <- function(compound.mse.data)
{

  plot.data.tau <- compound.mse.data %>%
    pivot_wider(names_from = estimator, values_from = compound.mse) %>%
    ungroup() %>%
    mutate(across(!c(expID, design, naive),
                  ~ 100 * (.x - naive)/naive)) %>%
    arrange(expID) %>%
    dplyr::select(!naive) %>%
    pivot_longer(cols = !c(expID, design),
                 names_to = "estimator",
                 values_to = "percent.change")


  # generate plot
  plot.tau <-
    ggplot(plot.data.tau, aes(x = percent.change,
                              y = expID,
                              colour = design,
                              shape = estimator)) +
    geom_point() +
    geom_vline(xintercept = 0) +
    xlab("Percent Change in Compound MSE") +
    ylab("Experiment") +
    theme_minimal() +
    # scale_y_continuous(breaks = seq(0, n.sims, 1)) +
    ggtitle("Estimation of Tau")

  return(plot.tau)
}

############################
# plot
# comparison of naive and shrinkage estimators for each arm
# figure 2 in Dimmery et. al.
############################

gen.plot.shrinkage <- function(sim.output.tau)
{
  # simulation results without the true values
  sim.results.tau <- sim.output.tau %>%
    filter(estimator != "truth")

  # calculate the mean mu across arms for each simulation
  # this is to allow calculate the "relative" effect
  # compared to the overall average within each experiment
  # (Fig 2 in Dimmery)
  sim.mean.tau <- sim.results.tau %>%
    mutate(sim.mean = rowMeans(pick(starts_with("Tau")))) %>%
    dplyr::select(expID, simID, estimator, sim.mean) %>%
    filter(estimator == "naive") %>%
    dplyr::select(-estimator)

  # wrangle simulation results into plotting format
  sim.results.long <- sim.results.tau %>%
    pivot_longer(cols = starts_with("Tau")) %>%
    pivot_wider(names_from = estimator,
                values_from = value)
  plot.data.shrink <- left_join(sim.results.long, sim.mean.tau,
                                by = c("expID", "simID"))

  # compare arm mean relative to the overall average
  # currently not being used!
  plot.data.shrink <- plot.data.shrink %>%
    mutate(rel.effect.naive = abs(naive - sim.mean),
           rel.effect.dimmery = abs(dimmery - sim.mean),
           rel.effect.rosenman = abs(rosenman - sim.mean))


  # generate plot
  # note: currently plot shows absolute effects,
  # not relative effects like in Fig 2
  plot.shrink.dimmery <-
    ggplot(plot.data.shrink,
           aes(x = naive,
               y = dimmery)) +
    geom_point(colour = "blue") +
    geom_abline(slope = 1, intercept = 0)

  plot.shrink.rosenman <-
    ggplot(plot.data.shrink,
           aes(x = naive,
               y = rosenman)) +
    geom_point(colour = "darkgreen") +
    geom_abline(slope = 1, intercept = 0)

  return(list(plot.shrink.dimmery, plot.shrink.rosenman))
}


