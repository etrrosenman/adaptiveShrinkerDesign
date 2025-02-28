
gen.mse.path.plot <- function(exp.data, burn.in = 100)
{
  # plot path over time
  plot.data <- exp.data %>%
    dplyr::select(id, starts_with("mse")) %>%
    pivot_longer(!id,
                 names_to = "type",
                 values_to = "mse") %>%
    # remove burn-in
    filter(id > burn.in) %>%
    # split out experiment type from estimator type
    mutate(assignment = substr(type, 8, 9),
           estimator = substr(type, 5, 6))


  mse.path.plot <-
    ggplot(plot.data, aes(x = id, y = mse,
                          colour = estimator, linetype = assignment)) +
    geom_line()

  return(mse.path.plot)
}




