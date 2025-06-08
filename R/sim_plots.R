##################################################################
# plots
##################################################################

############################
# plot a single trajectory
############################

gen.plot.data.long <- function(plot.data.wide)
{
  # convert from wide to long
  plot.data.long <- plot.data.wide %>%
    pivot_longer(!c(id, risk),
                 names_to = "type",
                 values_to = "mse") %>%
    # split out experiment type from estimator type
    mutate(estimator = substr(type, 5, 6))

  return(plot.data.long)
}

# burn.in = only plot values after the burn-in period
gen.mse.path.plot <- function(plot.data.long,
                              linetype.variable = NA,
                              colour.variable = "estimator",
                              burn.in = 100)
{
  plot.data.long <- plot.data.long %>%
    # remove burn-in
    filter(id > burn.in)

  if(!is.na(linetype.variable))
  {
    mse.path.plot <-
      ggplot(plot.data.long, aes(x = id, y = mse,
                                 colour = !!as.name(colour.variable),
                                 linetype = !!as.name(linetype.variable))) +
      geom_line() +
      ggtitle("MSE trajectory") +
      xlab("ID") + ylab("MSE")
  } else
  {
    mse.path.plot <-
      ggplot(plot.data.long, aes(x = id, y = mse,
                                 colour = !!as.name(colour.variable))) +
      geom_line() +
      ggtitle("MSE trajectory") +
      xlab("ID") + ylab("MSE")
  }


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
    summarise(mse.dm.mean = mean(mse.dm),
              mse.bk.mean = mean(mse.bk),
              mse.di.mean = mean(mse.di),
              mse.sm.mean = mean(mse.sm))

  return(mean.data)
}

