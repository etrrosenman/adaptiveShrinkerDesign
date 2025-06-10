##################################################################
# plots
##################################################################

############################
# plot a single trajectory
############################

# burn.in = only plot values after the burn-in period
gen.mse.path.plot <- function(plot.data,
                              linetype.variable = "assignment",
                              burn.in = 100,
                              log = FALSE)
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

  # make the path plot
  mse.path.plot <-
    ggplot(plot.data, aes(x = id, y = mse,
                          colour = risk,
                          linetype = estimator)) +
    geom_line() +
    ggtitle("MSE Trajectory") +
    xlab("ID") + ylab("MSE") + xlab("Units in Trial") +
    labs(colour = "Assignment\nMethod") +
    labs(linetype = "Estimator")

    # ggplot(plot.data, aes(x = id, y = mse,
    #                       colour = !!as.name(linetype.variable)),
    #                       linetype = estimator) +
    # geom_line() +
    # ggtitle("MSE trajectory") +
    # xlab("ID") + ylab("MSE")

  if(log) {
    mse.path.plot <- mse.path.plot + scale_y_log10()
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
    dplyr::select(id, starts_with("mse")) %>%
    group_by(id) %>%
    summarise(mse.dm.rm1.mean = mean(mse.dm.rm1),
              mse.bk.rm1.mean = mean(mse.bk.rm1),
              mse.di.rm1.mean = mean(mse.di.rm1),
              mse.sm.rm1.mean = mean(mse.sm.rm1),
              mse.dm.rm2.mean = mean(mse.dm.rm2),
              mse.bk.rm2.mean = mean(mse.bk.rm2),
              mse.di.rm2.mean = mean(mse.di.rm2),
              mse.sm.rm2.mean = mean(mse.sm.rm2),
              mse.dm.cr.mean = mean(mse.dm.cr),
              mse.bk.cr.mean = mean(mse.bk.cr),
              mse.di.cr.mean = mean(mse.di.cr),
              mse.sm.cr.mean = mean(mse.sm.cr))

  return(mean.data)
}

