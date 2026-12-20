#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 05_two_step_mediation_mr.R
# Two-Step Mendelian Randomization Mediation Analysis:
#   - Subproject A: Causal Protein -> Key Metabolite -> CKD / DKD
#   - Subproject B: eGFR / Kidney Function -> Plasma Protein/Metabolite -> Dementia / Brain MRI / HF
#
# Computes:
#   * Total effect (beta_total: Exposure -> Outcome)
#   * Step 1 effect (beta_1: Exposure -> Mediator)
#   * Step 2 effect (beta_2: Mediator -> Outcome)
#   * Indirect / Mediated effect (beta_med = beta_1 * beta_2)
#   * Sobel SE, 95% CI, P-value, and Mediation Proportion (%)
#
# Usage:
#   Rscript scripts/05_two_step_mediation_mr.R --dry_run
#   Rscript scripts/05_two_step_mediation_mr.R --beta_total 0.25 --se_total 0.05 --beta1 0.40 --se1 0.06 --beta2 0.22 --se2 0.04
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
})

parse_cli <- function(args) {
  opts <- list(
    beta_total = NA_real_,
    se_total = NA_real_,
    beta1 = NA_real_,
    se1 = NA_real_,
    beta2 = NA_real_,
    se2 = NA_real_,
    exposure = "eGFR",
    mediator = "Mediator_Protein",
    outcome = "Dementia",
    out_dir = "results/tables",
    dry_run = FALSE,
    help = FALSE
  )
  i <- 1
  while (i <= length(args)) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      opts$help <- TRUE
    } else if (arg == "--dry_run") {
      opts$dry_run <- TRUE
    } else if (grepl("^--", arg) && i < length(args)) {
      key <- sub("^--", "", arg)
      if (key %in% names(opts)) {
        i <- i + 1
        val <- args[i]
        if (is.numeric(opts[[key]])) val <- as.numeric(val)
        opts[[key]] <- val
      }
    }
    i <- i + 1
  }
  opts
}

compute_mediation_sobel <- function(beta_total, se_total, beta1, se1, beta2, se2,
                                    exposure = "Exposure", mediator = "Mediator", outcome = "Outcome") {
  beta_med <- beta1 * beta2
  # Sobel first-order variance approximation
  se_med <- sqrt((beta1^2 * se2^2) + (beta2^2 * se1^2))
  z_med <- beta_med / se_med
  p_med <- 2 * stats::pnorm(-abs(z_med))
  prop_med <- (beta_med / beta_total) * 100

  data.table(
    exposure = exposure,
    mediator = mediator,
    outcome = outcome,
    beta_total = beta_total,
    se_total = se_total,
    beta_step1_exp_to_med = beta1,
    se_step1 = se1,
    beta_step2_med_to_out = beta2,
    se_step2 = se2,
    beta_mediated = beta_med,
    se_mediated_sobel = se_med,
    ci95_low = beta_med - 1.96 * se_med,
    ci95_high = beta_med + 1.96 * se_med,
    pval_mediation = p_med,
    mediation_proportion_pct = prop_med
  )
}

main <- function() {
  opts <- parse_cli(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    cat("Usage: Rscript 05_two_step_mediation_mr.R [--dry_run] [--beta_total X --se_total X --beta1 X --se1 X --beta2 X --se2 X]\n")
    quit(status = 0)
  }

  dir.create(opts$out_dir, recursive = TRUE, showWarnings = FALSE)

  if (opts$dry_run) {
    res <- compute_mediation_sobel(
      beta_total = 0.28, se_total = 0.06,
      beta1 = 0.35, se1 = 0.05,
      beta2 = 0.20, se2 = 0.04,
      exposure = "Lower_eGFR", mediator = "Plasma_Protein_X", outcome = "Dementia"
    )
    out_file <- file.path(opts$out_dir, "dry_run_two_step_mediation_mr.csv")
    fwrite(res, out_file)
    cat("[DRY RUN] Two-step MR mediation verified ->", out_file, "\n")
    print(res)
    quit(status = 0)
  }

  if (any(is.na(c(opts$beta_total, opts$se_total, opts$beta1, opts$se1, opts$beta2, opts$se2)))) {
    stop("Provide --beta_total, --se_total, --beta1, --se1, --beta2, --se2, or use --dry_run.")
  }

  res <- compute_mediation_sobel(
    opts$beta_total, opts$se_total, opts$beta1, opts$se1, opts$beta2, opts$se2,
    opts$exposure, opts$mediator, opts$outcome
  )
  out_file <- file.path(opts$out_dir, paste0("mediation_", opts$exposure, "_via_", opts$mediator, "_to_", opts$outcome, ".csv"))
  fwrite(res, out_file)
  message("Saved two-step MR mediation result -> ", out_file)
}

main()
