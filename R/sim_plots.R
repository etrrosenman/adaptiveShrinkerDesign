##################################################################
# plots
##################################################################

############################
# convert from wide data to long data
############################

gen.plot.data.long <- function(plot.data.wide)
{
  # convert from wide to long
  plot.data.long <- plot.data.wide %>%
    pivot_longer(!c(unit.id, risk),
                 names_to = "type",
                 values_to = "mse") %>%
    # split out risk function from estimator type
    mutate(estimator = substr(type, 5, 6))

  return(plot.data.long)
}


############################
# plot a single trajectory
############################

# burn.in = only plot values after the burn-in period
gen.mse.path.plot <- function(
    plot.data.long,
    linetype.variable = NA,
    colour.variable = "estimator",
    log.mse = FALSE,
    annotate.text = NULL,
    burn.in = 100
)
{
  plot.data.long <- plot.data.long %>%
    # remove burn-in
    filter(unit.id > burn.in)

  if (!is.na(linetype.variable))
  {
    if (!log.mse)
    {
      mse.path.plot <-
        ggplot(plot.data.long, aes(x = unit.id, y = mse,
                                   colour = !!as.name(colour.variable),
                                   linetype = !!as.name(linetype.variable)))
    } else
    {
      mse.path.plot <-
        ggplot(plot.data.long, aes(x = unit.id, y = log(mse),
                                   colour = !!as.name(colour.variable),
                                   linetype = !!as.name(linetype.variable)))
    }

    mse.path.plot <- mse.path.plot +
      geom_line() +
      ggtitle("MSE trajectory") +
      xlab("Unit") + ylab("MSE")
  } else
  {
    mse.path.plot <-
      ggplot(plot.data.long, aes(x = unit.id, y = mse,
                                 colour = !!as.name(colour.variable))) +
      geom_line() +
      ggtitle("MSE trajectory") +
      xlab("Unit") + ylab("MSE")
  }

  if (!is.null(annotate.text))
  {
    x.annotate <- quantile(plot.data.long$unit.id, 0.6)
    y.annotate <- quantile(log(plot.data.long$mse), 0.9, na.rm = TRUE)
    mse.path.plot <- mse.path.plot +
      annotate("text", x = x.annotate, y = y.annotate,
               label = annotate.text)

  }

  return(mse.path.plot)
}

############################
# calculate a mean trajectory
# across multiple iterations
############################

calc.mean.trajectory <- function(exp.results)
{
  # take averages
  mean.data <- exp.results %>%
    dplyr::select(unit.id, risk, starts_with("mse")) %>%
    group_by(unit.id, risk) %>%
    summarise(mse.dm.mean = mean(mse.dm),
              mse.bk.mean = mean(mse.bk),
              mse.di.mean = mean(mse.di),
              mse.sm.mean = mean(mse.sm))

  return(mean.data)
}

