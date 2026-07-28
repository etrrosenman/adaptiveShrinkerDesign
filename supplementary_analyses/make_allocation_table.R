# Regenerate the two allocation tables from a completed oracle-allocation run.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1) args[[1]] else "supplementary_analyses/sim_alloc_plots_paired_V"
output_dir <- if (length(args) >= 2) args[[2]] else input_dir

meta <- read_csv(file.path(input_dir, "metadata.csv"), show_col_types = FALSE)
alloc <- read_csv(file.path(input_dir, "allocations_long.csv"), show_col_types = FALSE)

scenario_order <- function(x) {
  x %>%
    mutate(
      regime_order = factor(control_regime, levels = c("high", "low")),
      shape_order = case_when(
        kappa == 0 ~ 0L,
        tau_shape == "dense" ~ 1L,
        TRUE ~ 2L
      )
    ) %>%
    arrange(K, regime_order, kappa, shape_order) %>%
    select(-regime_order, -shape_order)
}

fmt_pct <- function(x) paste0(round(x / 10), "\\%")
fmt_delta <- function(x, math = FALSE) {
  value <- round(x / 10)
  out <- ifelse(value == 0, "-", ifelse(value > 0, paste0("+", value), as.character(value)))
  if (math) paste0("$", out, "$") else out
}

control_rows <- scenario_order(meta) %>%
  transmute(
    K, control_regime, tau_shape, kappa,
    n0 = fmt_pct(neyman_n0),
    bock = fmt_delta(dn0_bock),
    sure = fmt_delta(dn0_suremin),
    dimmery = fmt_delta(dn0_dimmery)
  )

treatment_wide <- alloc %>%
  filter(arm == 1 | arm == K) %>%
  mutate(
    location = if_else(arm == 1, "n1", "nK"),
    method = recode(method, sure_min = "suremin")
  ) %>%
  select(K, control_regime, kappa, tau_shape, method, location, n) %>%
  pivot_wider(names_from = c(method, location), values_from = n)

treatment_rows <- scenario_order(meta) %>%
  select(K, control_regime, tau_shape, kappa) %>%
  left_join(treatment_wide, by = c("K", "control_regime", "kappa", "tau_shape")) %>%
  transmute(
    K, control_regime, tau_shape, kappa,
    n1 = fmt_pct(neyman_n1),
    bock1 = fmt_delta(bock_n1 - neyman_n1, math = TRUE),
    sure1 = fmt_delta(suremin_n1 - neyman_n1, math = TRUE),
    dimmery1 = fmt_delta(dimmery_n1 - neyman_n1, math = TRUE),
    nK = fmt_pct(neyman_nK),
    bockK = fmt_delta(bock_nK - neyman_nK, math = TRUE),
    sureK = fmt_delta(suremin_nK - neyman_nK, math = TRUE),
    dimmeryK = fmt_delta(dimmery_nK - neyman_nK, math = TRUE)
  )

shape_tex <- function(shape, kappa) {
  if (kappa == 0) "$-$" else shape
}

control_line <- function(r) {
  paste(
    r$K, r$control_regime, shape_tex(r$tau_shape, r$kappa), r$kappa,
    r$n0, r$bock, r$sure, r$dimmery, sep = " & "
  ) |> paste0(" \\\\")
}

treatment_line <- function(r) {
  paste(
    r$K, r$control_regime, shape_tex(r$tau_shape, r$kappa), r$kappa,
    r$n1, r$bock1, r$sure1, r$dimmery1,
    r$nK, r$bockK, r$sureK, r$dimmeryK, sep = " & "
  ) |> paste0(" \\\\")
}

control_tex <- c(
  "\\begin{table}[ht]",
  "\\centering",
  "\\begin{threeparttable}",
  "\\caption{Risk-minimizing allocations for $N = 1{,}000$: control share.}",
  "\\label{tab:simAll_control}",
  "",
  "\\small",
  "\\setlength{\\tabcolsep}{8pt}",
  "",
  "\\begin{tabular}{cccccrrr}",
  "\\toprule",
  "& & & & \\multicolumn{1}{c}{Neyman}",
  "& \\multicolumn{3}{c}{$\\Delta n_0/N$ (\\textit{pp})} \\\\",
  "\\cmidrule(lr){6-8}",
  "$K$ & $V_0$ regime & $\\bstau$ shape & $\\kappa$",
  "& $n_0^\\star/N$ (\\%)",
  "& Bock & SURE-min & Dimmery \\\\",
  "\\midrule",
  unlist(lapply(seq_len(nrow(control_rows)), function(i) {
    c(if (i %in% c(6, 11, 16)) "\\midrule" else character(0),
      control_line(control_rows[i, ]))
  })),
  "\\bottomrule",
  "\\end{tabular}",
  "",
  "\\footnotesize",
  "$\\Delta n_0$ represents the change in the proportion of units allocated to the",
  "control arm relative to the Neyman allocation $n_0^\\star$. The Neyman column reports",
  "percentages, while the remaining columns report percentage-point changes (\\textit{pp}).",
  "",
  "\\end{threeparttable}",
  "\\end{table}"
)

treatment_tex <- c(
  "\\begin{table}[ht]",
  "\\centering",
  "\\begin{threeparttable}",
  "\\caption{Risk-minimizing allocations for $N = 1{,}000$: treatment-arm shares.}",
  "\\label{tab:simAll_treatments}",
  "",
  "\\small",
  "\\setlength{\\tabcolsep}{8pt}",
  "",
  "\\begin{tabular}{ccccrrrrrrrr}",
  "\\toprule",
  "& & & &",
  "\\multicolumn{1}{c}{Neyman}",
  "& \\multicolumn{3}{c}{$\\Delta n_1/N$ (\\textit{pp})}",
  "& \\multicolumn{1}{c}{Neyman}",
  "& \\multicolumn{3}{c}{$\\Delta n_K/N$ (\\textit{pp})} \\\\",
  "\\cmidrule(lr){6-8} \\cmidrule(lr){10-12}",
  "$K$ & $V_0$ regime & $\\bstau$ shape & $\\kappa$",
  "& $n_1^\\star/N$ (\\%)",
  "& Bock & SURE-min & Dimmery",
  "& $n_K^\\star/N$ (\\%)",
  "& Bock & SURE-min & Dimmery \\\\",
  "\\midrule",
  unlist(lapply(seq_len(nrow(treatment_rows)), function(i) {
    c(if (i %in% c(6, 11, 16)) "\\midrule" else character(0),
      treatment_line(treatment_rows[i, ]))
  })),
  "\\bottomrule",
  "\\end{tabular}",
  "",
  "\\footnotesize",
  "$\\Delta n_1$ and $\\Delta n_K$ denote the change in the proportion of units allocated to",
  "treatment arms~1 and $K$, respectively, relative to the Neyman allocation values",
  "$n_1^\\star$ and $n_K^\\star$. The Neyman columns report percentages, while the",
  "remaining columns report percentage-point changes (\\textit{pp}). Positive values",
  "indicate reallocations toward the corresponding arm.",
  "\\end{threeparttable}",
  "\\end{table}"
)

writeLines(control_tex, file.path(output_dir, "risk_minimizing_allocations_control.tex"))
writeLines(treatment_tex, file.path(output_dir, "risk_minimizing_allocations_treatments.tex"))
writeLines(c(control_tex, "", treatment_tex),
           file.path(output_dir, "risk_minimizing_allocations_tables.tex"))
message("Wrote regenerated control and treatment tables to ", output_dir)
