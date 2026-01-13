##################################################################
# plots
##################################################################

plot.colors <- brewer.pal(3, "Dark2")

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
    linetype.variable = "estimator",
    color.variable = "risk",
    log.mse = FALSE,
    annotate.text = NULL,
    burn.in = 100
)
{
  # linetype.variable = "estimator"
  # color.variable = "risk"

  # remove burn-in
  plot.data.long <- plot.data.long %>%
    filter(unit.id > burn.in)

  if (!log.mse)
  {
    mse.path.plot <-
      ggplot(plot.data.long, aes(x = unit.id, y = mse,
                                 color = !!as.name(color.variable),
                                 linetype = !!as.name(linetype.variable)))
  } else
  {
    mse.path.plot <-
      ggplot(plot.data.long, aes(x = unit.id, y = log(mse),
                                 color = !!as.name(color.variable),
                                 linetype = !!as.name(linetype.variable)))
  }

  mse.path.plot <- mse.path.plot +
    geom_line() +
    ggtitle("MSE trajectory") +
    xlab("Unit in trial") + ylab("Mean Squared Error") +
    theme_minimal() +
    scale_linetype_manual(
      name = "Estimator",
      labels = c(expression(paste(hat(tau), " (Diff means)")),
                 expression(paste(hat(delta)[S], " (Shrinker)"))),
      values = c(1, 2)
    ) +
    scale_color_manual(
      name = "Assignment\nmethod",
      labels = c("Complete\nrandomization", "Neyman", "Stein min"),
      values = plot.colors)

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

