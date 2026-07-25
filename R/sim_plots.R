##################################################################
# plots
##################################################################

plot.colors <- brewer.pal(5, "Dark2")

# convert names to nice labels
risk.labels <- tibble(
  risk = c("stein.min", "bock", "dimmery",
           "neyman", "cr"),
  plot.label = c("SURE-min", "Bock", "Dimmery",
                 "Neyman", "Complete\nrandomization"),
  plot.color = c(plot.colors[3], plot.colors[4], plot.colors[5],
                 plot.colors[1], plot.colors[2])
)
estimator.labels <- tibble(
  estimator = c("sm", "bk", "di", "dm"),
  plot.label = c(expression(paste(hat(delta)[S], " (SURE-min)")),
                 expression(paste(hat(delta)[B], " (Bock)")),
                 expression(paste(hat(delta)[D], " (Dimmery)")),
                 expression(paste(hat(tau), " (Diff means)"))),
  plot.linetype = c(1, 1, 1, 2)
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

# warm.up = only plot values after the burn-in period
gen.mse.path.plot <- function(
    plot.data.long,
    log.mse = FALSE,
    max.y = NULL, min.y = NULL,
    annotate.text = NULL,
    warm.up = 100,
    burn.in = NULL
)
{
  # warm.up = 100

  # remove warm-up
  plot.data.long <- plot.data.long %>%
    filter(unit.id > warm.up)

  if (log.mse)
  {
    plot.data.long <- plot.data.long %>%
      filter(mse > 0)
  }

  # for nice labelling
  risk.functions <- sort(unique(plot.data.long$risk))
  estimators <- sort(unique(plot.data.long$estimator))
  risk.plot.labels <- risk.labels %>%
    filter(risk %in% risk.functions)
  estimator.plot.labels <- estimator.labels %>%
    filter(estimator %in% estimators)

  mse.path.plot <-
    ggplot(plot.data.long, aes(x = unit.id, y = mse,
                               color = risk,
                               linetype = estimator))
  ylab <- "Mean Squared Error"

  if (!is.null(burn.in))
  {
    mse.path.plot <- mse.path.plot +
      annotate("rect", xmin = 0, xmax = burn.in,
               ymin = -Inf, ymax = Inf,
               fill = "grey80", alpha = 0.35)
  }

  mse.path.plot <- mse.path.plot +
    geom_line() +
    xlab("Unit in trial") + ylab(ylab) +
    theme_minimal() +
    scale_color_manual(
      name = "Assignment\nmethod",
      labels = risk.plot.labels$plot.label,
      values = risk.plot.labels$plot.color,
      breaks = risk.plot.labels$risk
    ) +
    scale_linetype_manual(
      name = "Estimator",
      labels = estimator.plot.labels$plot.label,
      values = estimator.plot.labels$plot.linetype,
      breaks = estimator.plot.labels$estimator
    ) +
    guides(color = guide_legend(order = 1),
           linetype = guide_legend(order = 2))

  if (log.mse)
  {
    mse.path.plot <- mse.path.plot +
      scale_y_log10()
  }

  if (!is.null(min.y))
  {
    mse.path.plot <- mse.path.plot +
      coord_cartesian(ylim = c(min.y, max.y))
  }

  if (!is.null(annotate.text))
  {
    x.annotate <- quantile(plot.data.long$unit.id, 0.6)
    y.annotate <- quantile(plot.data.long$mse, 0.9, na.rm = TRUE)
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
    warm.up = 100
)
{

  # remove burn-in
  plot.data.long <- plot.data.long %>%
    filter(unit.id > warm.up)

  if (log.mse)
  {
    plot.data.long <- plot.data.long %>%
      filter(mse > 0)
  }

  mse.path.plot <-
    ggplot(plot.data.long, aes(x = unit.id, y = mse,
                               color = estimator,
                               linetype = pos.part))

  mse.path.plot <- mse.path.plot +
    geom_line() +
    xlab("Unit in trial") + ylab("Mean Squared Error") +
    theme_minimal()

  if (log.mse)
  {
    mse.path.plot <- mse.path.plot +
      scale_y_log10()
  }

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
              # base parts
              mse.bk.bas.mean = mean(mse.bk.bas),
              mse.di.bas.mean = mean(mse.di.bas),
              mse.sm.bas.mean = mean(mse.sm.bas),
              .groups = "drop")
  return(mean.data)
}


############################
# construct column names to select based on positive part or base part
############################

construct.cols <- function(x, pos.part = FALSE)
{
  if (!pos.part)
  {
    cols <- paste("mse", x, "bas", "mean", sep = ".")
  } else
  {
    cols <- paste("mse", x, "pos", "mean", sep = ".")
  }
  return(cols)
}

construct.plot.cols <- function(estimators, pos.part = TRUE)
{
  mse.cols <- unname(sapply(estimators, construct.cols, pos.part = pos.part))

  # no positive/base part distinction for difference in means
  if (pos.part)
  {
    mse.cols[mse.cols == "mse.dm.pos.mean"] <- "mse.dm.mean"
  } else
  {
    mse.cols[mse.cols == "mse.dm.bas.mean"] <- "mse.dm.mean"
  }

  return(mse.cols)
}
