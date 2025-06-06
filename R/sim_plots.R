##################################################################
# plots
##################################################################

############################
# plot a single trajectory
############################

# burn.in = only plot values after the burn-in period
gen.mse.path.plot <- function(plot.data,
                              linetype.variable = "assignment",
                              burn.in = 100)
{
  # plot path over time
  plot.data <- plot.data %>%
    pivot_longer(!c(id, risk),
                 names_to = "type",
                 values_to = "mse") %>%
    # remove burn-in
    filter(id > burn.in) %>%
    # split out experiment type from estimator type
    mutate(assignment = substr(type, 8, 9),
           estimator = substr(type, 5, 6))


  mse.path.plot <-
    ggplot(plot.data, aes(x = id, y = mse,
                          colour = estimator,
                          linetype = !!as.name(linetype.variable))) +
    geom_line() +
    ggtitle("MSE trajectory") +
    xlab("ID") + ylab("MSE")

  return(mse.path.plot)
}

############################
# calculate a mean trajectory
# across multiple simulation runs
############################

calc.mean.trajectory <- function(exp.results)
{
  # take averages
  mean.data <- exp.results %>%
    dplyr::select(id, risk, starts_with("mse")) %>%
    group_by(id, risk) %>%
    summarise(mse.dm.rm.mean = mean(mse.dm.rm),
              mse.bk.rm.mean = mean(mse.bk.rm),
              mse.di.rm.mean = mean(mse.di.rm),
              mse.sm.rm.mean = mean(mse.sm.rm),
              mse.dm.cr.mean = mean(mse.dm.cr),
              mse.bk.cr.mean = mean(mse.bk.cr),
              mse.di.cr.mean = mean(mse.di.cr),
              mse.sm.cr.mean = mean(mse.sm.cr))

  return(mean.data)
}

calc.mean.trajectory.comparison <- function(exp.results)
{
  # take averages
  mean.data <- exp.results %>%
    dplyr::select(id, risk, starts_with("mse")) %>%
    group_by(id, risk) %>%
    summarise(mse.dm.rm.mean = mean(mse.dm.rm),
              mse.bk.rm.mean = mean(mse.bk.rm),
              mse.di.rm.mean = mean(mse.di.rm),
              mse.sm.rm.mean = mean(mse.sm.rm),
              mse.dm.cr.mean = mean(mse.dm.cr),
              mse.bk.cr.mean = mean(mse.bk.cr),
              mse.di.cr.mean = mean(mse.di.cr),
              mse.sm.cr.mean = mean(mse.sm.cr))

  return(mean.data)
}

