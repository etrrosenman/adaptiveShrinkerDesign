##################################################################
# FAB interval simulations
#
# Last updated: July 2026
##################################################################

##################################################
# Setup
# libraries
##################################################

library(expm)
library(here)
library(MASS)
library(pracma)
library(purrr)
library(tidyverse)
library(Rcpp)
library(RColorBrewer)

codedir <- Sys.getenv("codedir", unset = here::here())
outdirbase <- Sys.getenv("outdirbase", unset = here::here())
if (codedir == "") { codedir <- here::here() }
if (outdirbase == "") { outdirbase <- here::here() }
options(adaptiveShrinkerDesign.codedir = codedir)

##################################################
# Setup
# functions, files
##################################################

source(paste0(codedir, "/fab_intervals/fab_sim_functions.R"))
source(paste0(codedir, "/fab_intervals/fab_sim_helpers.R"))
source(paste0(codedir, "/R/sim_helpers_risk.R"))
sourceCpp(paste0(codedir, "/R/sim_helpers_risk.cpp"))

# load parameters
source(paste0(codedir, "/fab_intervals/fab_params.R"))

outgroup <- format(Sys.Date(), "%Y%m%d")
base.seed <- seed
fab.outdir <- file.path(outdirbase, "out", outgroup, "fab_intervals")
if (save.run && !dir.exists(fab.outdir)) dir.create(fab.outdir, recursive = TRUE)
all.coverage.tables <- list()
param.grid <- expand.grid(
  kappa = kappa.grid,
  taushape = taushape.grid,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
param.grid$seed.idx <- seq_len(nrow(param.grid))
param.grid <- param.grid[
  param.grid$kappa != 0 | param.grid$taushape == taushape.grid[1],
]
rownames(param.grid) <- NULL

for (param.idx in seq_len(nrow(param.grid)))
{
kappa <- param.grid$kappa[param.idx]
taushape <- param.grid$taushape[param.idx]

params.set <- paste0("K-", K, "_Kappa-", kappa,
                     "_Tau-", taushape, "_Hetero-", hetero,
                     "_V-", controlregime)

time.start <- Sys.time()
run <- format(time.start, format = '%Y%m%d_%H%M%S')
seed <- base.seed + param.grid$seed.idx[param.idx] - 1

N <- n.k * (K + 1)
V <- gen.V(K, hetero = hetero, control_regime = controlregime, seed = seed)
Omega <- diag(V, nrow = K + 1, ncol = K + 1)

n_neyman <- find.neyman.alloc(N = N, V = V, K = K)
mu <- gen.mu(V = V,
             n_neyman = n_neyman,
             K = K,
             kappa_target = kappa,
             tau_shape = taushape,
             seed = seed)
tau <- sapply(mu[2:(K + 1)], function(x){x - mu[1]})

print(paste("Case:", params.set))
print(paste("Compare positive part:", compare.pos.part))
print(paste("K:", K))
print(paste("Heterogeneity:", hetero))
print(paste("Control regime:", controlregime))
print(paste("kappa:", kappa))
print(paste("Taushape:", taushape))
print(paste("Tau:", paste(round(tau, 2), collapse = ", ")))
print(paste("Assignment allocation:",
            paste(names(riskFunctions), collapse = ", ")))
print(paste("Fast risk kernels:", use.fast.risk.functions))
print(paste("Parallel:", runParallel, "cores:", n.cores))
print(paste("Keep trajectories:", keep.trajectories))

##################################################
# Simulate
##################################################

# seed
set.seed(seed)

all.results <- vector("list", length(riskFunctions))
names(all.results) <- names(riskFunctions)
all.cis <- vector("list", length(riskFunctions))
names(all.cis) <- names(riskFunctions)

coverageRates <- lapply(1:length(riskFunctions), FUN = function(i) {

  print(names(riskFunctions)[i])

  # run experiment
  exp.results <- run.experiment(
    N, mu0, tau, Omega, b1, n.iters,
    riskFunction = riskFunctions[[i]],
    riskFunction.name = riskFunctionObjectNames[[names(riskFunctions)[i]]],
    keep.trajectories = keep.trajectories,
    parallel = runParallel,
    n.cores = n.cores,
    show.progress = TRUE,
    print.progress = FALSE
  )

  exp.results <- exp.results %>%
    add_column(risk = names(riskFunctions)[i], .before = "iter.id")

  # construct Wald CIs for each simulated trial
  ciComponents <- exp.results %>%
    group_by(iter.id, W) %>%
    summarize(n = n(),
              Ybar = mean(Yobs),
              sigmaSq_hat = var(Yobs),
              .groups = "drop_last") %>%
    mutate(sigma_over_n = sigmaSq_hat/n) %>%
    group_by(iter.id) %>%
    mutate(
      Ybar_control = Ybar[W == 0],
      sigma_over_n_control = sigma_over_n[W == 0]
    ) %>%
    filter(W != 0) %>%
    transmute(
      iter.id,
      W,
      tau_hat = Ybar - Ybar_control,
      var_tau_hat = sigma_over_n + sigma_over_n_control,
      sigma_over_n,
      sigma_over_n_control
    )

  shrinkage_estimates <- ciComponents %>%
    arrange(iter.id, W) %>%
    group_by(iter.id) %>%
    group_modify(function(.x, .y) {
      if (nrow(.x) != K || !all(.x$W == seq_len(K))) {
        return(tibble(
          W = .x$W,
          delta_b = NA_real_,
          delta_s = NA_real_,
          delta_d = NA_real_
        ))
      }

      Sigma.hat <- matrix(.x$sigma_over_n_control[1], nrow = K, ncol = K)
      diag(Sigma.hat) <- diag(Sigma.hat) + .x$sigma_over_n

      tibble(
        W = .x$W,
        delta_b = as.numeric(est.delta.b(.x$tau_hat, Sigma.hat, pos.part = TRUE)),
        delta_s = as.numeric(est.delta.s(.x$tau_hat, Sigma.hat, pos.part = TRUE)),
        delta_d = as.numeric(est.delta.d(.x$tau_hat, Sigma.hat, pos.part = TRUE))
      )
    }) %>%
    ungroup()

  # construct the fab intervals
  ciComponents <- ciComponents %>%
    group_by(iter.id) %>%
    mutate(
      fab.a = max(mean(tau_hat^2 / var_tau_hat) - 1, 1e-8)
    ) %>%
    ungroup()

  fab_out <- pmap_dfr(
    list(
      ciComponents$tau_hat,
      sqrt(ciComponents$var_tau_hat),
      ciComponents$fab.a
    ),
    function(x, se, a) {

      ci <- fab_ci_one(x, se, a = a, alpha = 0.05)

      tibble(
        fab_lower = ci["lower"],
        fab_upper = ci["upper"]
      )
    }
  )

  yh_fab_out <- ciComponents %>%
    arrange(iter.id, W) %>%
    group_by(iter.id) %>%
    group_modify(function(.x, .y) {
      if (nrow(.x) != K || !all(.x$W == seq_len(K))) {
        return(tibble(
          W = .x$W,
          yh_fab_lower = NA_real_,
          yh_fab_upper = NA_real_,
          yh_fab_mu = NA_real_,
          yh_fab_tau2 = NA_real_
        ))
      }

      yh_multigroup_fab_ci(
        x = .x$tau_hat,
        se = sqrt(.x$var_tau_hat),
        alpha = 0.05
      ) %>%
        mutate(W = .x$W)
    }) %>%
    ungroup()

  # aggregate results
  ci.results <- bind_cols(ciComponents, fab_out) %>%
    left_join(shrinkage_estimates, by = c("iter.id", "W")) %>%
    left_join(yh_fab_out, by = c("iter.id", "W")) %>%
    mutate(
      ci_lower = tau_hat - 1.96 * sqrt(var_tau_hat),
      ci_upper = tau_hat + 1.96 * sqrt(var_tau_hat),

      tau_true = tau[W],

      wald_covers = ci_lower <= tau_true & tau_true <= ci_upper,
      fab_covers  = fab_lower <= tau_true & tau_true <= fab_upper,
      yh_fab_covers = yh_fab_lower <= tau_true & tau_true <= yh_fab_upper,
      fab_contains_delta_b = fab_lower <= delta_b & delta_b <= fab_upper,
      fab_contains_delta_s = fab_lower <= delta_s & delta_s <= fab_upper,
      fab_contains_delta_d = fab_lower <= delta_d & delta_d <= fab_upper,
      yh_fab_contains_delta_b = yh_fab_lower <= delta_b & delta_b <= yh_fab_upper,
      yh_fab_contains_delta_s = yh_fab_lower <= delta_s & delta_s <= yh_fab_upper,
      yh_fab_contains_delta_d = yh_fab_lower <= delta_d & delta_d <= yh_fab_upper,

      wald_length = ci_upper - ci_lower,
      fab_length  = fab_upper - fab_lower,
      yh_fab_length = yh_fab_upper - yh_fab_lower
    )

  all.cis[[i]] <<- ci.results %>%
    mutate(risk = names(riskFunctions)[i], .before = "iter.id")

  ci.results %>%
    group_by(W) %>%
    summarize(
      wald_coverage = mean(wald_covers),
      fab_coverage = mean(fab_covers),
      yh_fab_coverage = mean(yh_fab_covers),
      delta_b_in_fab = mean(fab_contains_delta_b, na.rm = TRUE),
      delta_s_in_fab = mean(fab_contains_delta_s, na.rm = TRUE),
      delta_d_in_fab = mean(fab_contains_delta_d, na.rm = TRUE),
      delta_b_in_yh_fab = mean(yh_fab_contains_delta_b, na.rm = TRUE),
      delta_s_in_yh_fab = mean(yh_fab_contains_delta_s, na.rm = TRUE),
      delta_d_in_yh_fab = mean(yh_fab_contains_delta_d, na.rm = TRUE),
      avg_wald_length = mean(wald_length),
      avg_fab_length = mean(fab_length),
      avg_yh_fab_length = mean(yh_fab_length),
      .groups = "drop"
    ) %>%
    mutate(risk = names(riskFunctions)[i], .before = "W")
})

coverageRates <- bind_rows(coverageRates)
ci.results <- bind_rows(all.cis)

coverageRates <- coverageRates %>%
  mutate(
    params.set = params.set,
    K = K,
    kappa = kappa,
    taushape = taushape,
    hetero = hetero,
    controlregime = controlregime,
    .before = "risk"
  )

ci.results <- ci.results %>%
  mutate(
    params.set = params.set,
    K = K,
    kappa = kappa,
    taushape = taushape,
    hetero = hetero,
    controlregime = controlregime,
    .before = "risk"
  )

all.coverage.tables[[params.set]] <- coverageRates

coverageRates %>%
  select(risk, W, wald_coverage, fab_coverage, yh_fab_coverage) %>%
  pivot_wider(
    names_from = W,
    values_from = c(wald_coverage, fab_coverage, yh_fab_coverage)
  )

coverageRates %>%
  select(risk, W, delta_b_in_fab, delta_s_in_fab, delta_d_in_fab) %>%
  pivot_longer(
    cols = c(delta_b_in_fab, delta_s_in_fab, delta_d_in_fab),
    names_to = "estimator",
    values_to = "in_fab"
  ) %>%
  pivot_wider(names_from = risk, values_from = in_fab)

coverageRates %>%
  select(risk, W, delta_b_in_yh_fab, delta_s_in_yh_fab, delta_d_in_yh_fab) %>%
  pivot_longer(
    cols = c(delta_b_in_yh_fab, delta_s_in_yh_fab, delta_d_in_yh_fab),
    names_to = "estimator",
    values_to = "in_yh_fab"
  ) %>%
  pivot_wider(names_from = risk, values_from = in_yh_fab)

coverageRates %>%
  select(risk, W, avg_wald_length, avg_fab_length, avg_yh_fab_length) %>%
  pivot_wider(
    names_from = W,
    values_from = c(avg_wald_length, avg_fab_length, avg_yh_fab_length)
  )

coverageRates %>%
  group_by(risk) %>%
  summarize(
    min_wald_coverage = min(wald_coverage),
    avg_wald_length   = mean(avg_wald_length),

    min_fab_coverage  = min(fab_coverage),
    avg_fab_length    = mean(avg_fab_length),
    fab_delta = avg_fab_length/avg_wald_length,

    min_yh_fab_coverage = min(yh_fab_coverage),
    avg_yh_fab_length   = mean(avg_yh_fab_length),
    yh_fab_delta = avg_yh_fab_length/avg_wald_length,

    .groups = "drop"
  )

if (save.run)
{
  params <- list(
    seed = seed,
    n.iters = n.iters,
    K = K,
    n.k = n.k,
    N = N,
    b1 = b1,
    mu0 = mu0,
    tau = tau,
    Omega = Omega,
    kappa = kappa,
    hetero = hetero,
    controlregime = controlregime,
    taushape = taushape,
    keep.trajectories = keep.trajectories,
    use.fast.risk.functions = use.fast.risk.functions,
    risk.function.names = names(riskFunctions),
    estimators = estimators
  )

  saveRDS(params, file = file.path(fab.outdir, paste0(params.set, "_params_", run, ".rds")))
  saveRDS(coverageRates, file = file.path(fab.outdir, paste0(params.set, "_fab_coverage_", run, ".rds")))
  saveRDS(ci.results, file = file.path(fab.outdir, paste0(params.set, "_fab_ci_", run, ".rds")))
  readr::write_csv(coverageRates, file.path(fab.outdir, paste0(params.set, "_fab_coverage_", run, ".csv")))

  print(paste("FAB interval results saved:", fab.outdir))
}
}

if (save.run && length(all.coverage.tables) > 0)
{
  all.coverage <- bind_rows(all.coverage.tables)
  combined.run <- format(Sys.time(), format = '%Y%m%d_%H%M%S')

  saveRDS(all.coverage, file = file.path(fab.outdir, paste0("fab_coverage_all_", combined.run, ".rds")))
  readr::write_csv(all.coverage, file.path(fab.outdir, paste0("fab_coverage_all_", combined.run, ".csv")))

  print(paste("Combined FAB coverage table saved:", fab.outdir))
}
