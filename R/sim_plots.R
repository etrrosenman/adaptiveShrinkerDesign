##################################################################
# plots
##################################################################

plot.colors <- brewer.pal(5, "Dark2")

# convert names to nice labels
risk.labels <- tibble(
  risk = c("stein.min", "bock", "dimmery",
           "neyman", "cr"),
  plot.label = c("Stein min", "Bock", "Dimmery",
                 "Neyman", "Complete\nrandomization")
)
estimator.labels <- tibble(
  estimator = c("dm", "sm", "bk", "di"),
  plot.label = c(expression(paste(hat(tau), " (Diff means)")),
                 expression(paste(hat(delta)[S], " (Stein)")),
                 expression(paste(hat(delta)[B], " (Bock)")),
                 expression(paste(hat(delta)[D], " (Dimmery)")))
)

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
# plot the mean trajectories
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

  # for nice labelling
  risk.functions <- sort(unique(plot.data.long$risk))
  estimators <- sort(unique(plot.data.long$estimator))

  risk.plot.labels <- risk.labels %>%
    filter(risk %in% risk.functions) %>%
    arrange(risk)

  estimator.plot.labels <- estimator.labels %>%
    filter(estimator %in% estimators) %>%
    arrange(estimator)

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
    xlab("Unit in trial") + ylab("Mean Squared Error") +
    theme_minimal() +
    scale_linetype_manual(
      name = "Estimator",
      labels = estimator.labels$plot.label,
      values = seq(1:length(estimators))
    ) +
    scale_color_manual(
      name = "Assignment\nmethod",
      labels = risk.plot.labels$plot.label,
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
# compare positive parts
############################

gen.mse.pos.plot <- function(
    plot.data.long,
    log.mse = FALSE,
    burn.in = 100
)
{

  # remove burn-in
  plot.data.long <- plot.data.long %>%
    filter(unit.id > burn.in)

  if (!log.mse)
  {
    mse.path.plot <-
      ggplot(plot.data.long, aes(x = unit.id, y = mse,
                                 color = estimator,
                                 linetype = pos.part))
  } else
  {
    mse.path.plot <-
      ggplot(plot.data.long, aes(x = unit.id, y = mse,
                                 color = estimator,
                                 linetype = pos.part))
  }

  mse.path.plot <- mse.path.plot +
    geom_line() +
    xlab("Unit in trial") + ylab("Mean Squared Error") +
    theme_minimal()

  return(mse.path.plot)
}


############################
# calculate a mean trajectory
# across multiple iterations
############################

calc.mean.trajectory <- function(exp.results)
{
  # take means across iterations
  mean.data <- exp.results %>%
    dplyr::select(unit.id, risk, starts_with("mse")) %>%
    group_by(unit.id, risk) %>%
    summarise(mse.dm.mean = mean(mse.dm),
              # positive parts
              mse.bk.pos.mean = mean(mse.bk.pos),
              mse.di.pos.mean = mean(mse.di.pos),
              mse.sm.pos.mean = mean(mse.sm.pos),
              # full parts
              mse.bk.ful.mean = mean(mse.bk.ful),
              mse.di.ful.mean = mean(mse.di.ful),
              mse.sm.ful.mean = mean(mse.sm.ful))
  return(mean.data)
}


############################
# construct column names to select based on positive part or full part
############################

construct.cols <- function(x, pos.part = FALSE)
{
  if (!pos.part)
  {
    cols <- paste("mse", x, "ful", "mean", sep = ".")
  } else
  {
    cols <- paste("mse", x, "pos", "mean", sep = ".")
  }
  return(cols)
}
