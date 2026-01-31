# output folder
out_dir <- "sim_alloc_plots"


# fixed simulation choices
N_fixed <- 1000
K_vals <- c(6, 12)

# Keep control regimes; drop hetero as a factor (fix at one level)
control_vals <- c("low", "high") #c("low", "balanced", "high")

# New kappa grid
kappa_vals <- rev(c(0, 3, 9)) #c(0, 2, 4, 8)

# Two tau shapes
tau_shapes <- c("sparse", "dense")

# Small replication so you can pick representative examples
n_rep <- 1

# Choose a single hetero level to hold fixed:
# - "low" gives near-homoscedastic active arms
# - "high" gives a realistic spread without making it a factor in the study
hetero_fixed <- "high"
