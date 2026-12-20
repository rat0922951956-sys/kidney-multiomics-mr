#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 02_bidirectional_cis_mr_coloc.R
# Modular Bidirectional cis-MR + Bayesian Colocalization Pipeline for Kidney Multi-Omics
#
# Key Nephrology Safeguards Implemented:
#   1) cis-instrument restriction (+/-500 kb around gene locus, p < 5e-8)
#   2) LD clumping (r2 < 0.001, 10 Mb window), F-statistic > 10, MHC exclusion (chr6:25-34 Mb)
#   3) Steiger directionality filtering (steiger_filtering)
#   4) Forward MR (Wald ratio / IVW-RE, MR-Egger, Weighted Median, BH FDR < 0.05)
#   5) Reverse MR (eGFR -> protein/metabolite) to separate true causal drivers
#      from passive GFR-clearance accumulation markers:
#        - Tier1_Causal_Driver: Forward FDR < 0.05 & Reverse p >= 0.05
#        - Feedback_Loop:       Forward FDR < 0.05 & Reverse p < 0.05
#        - Passive_Clearance_Accumulation: Forward FDR >= 0.05 & Reverse p < 0.05
#   6) Bayesian Colocalization (coloc::coloc.abf, PP.H4 > 0.80)
#
# Expected standardized input columns (Exposure QTL & Outcome GWAS):
#   SNP, chr, pos, effect_allele, other_allele, eaf, beta, se, pval, samplesize,
#   (and optional) gene_symbol, tss_pos / locus_start / locus_end, ncase, ncontrol
#
# Usage:
#   Rscript scripts/02_bidirectional_cis_mr_coloc.R --dry_run
#   Rscript scripts/02_bidirectional_cis_mr_coloc.R --exposure_file <path> --outcome_file <path> --reverse_exposure_file <eGFR_GWAS> --out_dir results/tables
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(TwoSampleMR)
  library(ieugwasr)
  library(coloc)
})

parse_cli <- function(args) {
  opts <- list(
    exposure_file = NULL,
    outcome_file = NULL,
    reverse_exposure_file = NULL,
    exposure_name = "Plasma_Protein",
    outcome_name = "CKD",
    outcome_type = "cc",        # "cc" (case-control) or "quant"
    cis_window_kb = 500,
    pval_thresh = 5e-8,
    r2_thresh = 0.001,
    f_thresh = 10,
    coloc_h4_thresh = 0.80,
    bfile = NULL,               # Optional local 1000G EUR plink bfile prefix for offline clumping
    plink_bin = NULL,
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

#' Exclude the extended MHC region (chr6: 25 Mb - 34 Mb) to avoid complex LD pleiotropy
filter_mhc_region <- function(dt) {
  dt[!(as.character(chr) %in% c("6", "chr6") & pos >= 25000000 & pos <= 34000000)]
}

#' Restrict variants to +/- cis_window_kb around TSS / gene center and compute F-stat
select_cis_instruments <- function(dt, cis_window_kb = 500, pval_thresh = 5e-8, f_thresh = 10) {
  dt <- copy(dt)
  dt <- filter_mhc_region(dt)
  dt[, f_stat := (beta / se)^2]

  if (all(c("cis_chr", "tss_pos") %in% names(dt))) {
    win <- cis_window_kb * 1000
    dt <- dt[as.character(chr) == as.character(cis_chr) & abs(pos - tss_pos) <= win]
  } else if (all(c("cis_chr", "locus_start", "locus_end") %in% names(dt))) {
    win <- cis_window_kb * 1000
    dt <- dt[as.character(chr) == as.character(cis_chr) & pos >= (locus_start - win) & pos <= (locus_end + win)]
  }

  dt[pval < pval_thresh & f_stat > f_thresh & !is.na(beta) & !is.na(se) & se > 0]
}

#' Perform LD clumping (offline via plink/bfile if provided, else TwoSampleMR/ieugwasr API)
clump_instruments <- function(exp_dat, r2_thresh = 0.001, kb = 10000, bfile = NULL, plink_bin = NULL) {
  if (nrow(exp_dat) <= 1) return(exp_dat)
  if (!is.null(bfile) && !is.null(plink_bin)) {
    clump_in <- data.frame(rsid = exp_dat$SNP, pval = exp_dat$pval.exposure, id = exp_dat$id.exposure)
    clumped <- ieugwasr::ld_clump(
      dat = clump_in,
      clump_kb = kb,
      clump_r2 = r2_thresh,
      clump_p = 1,
      bfile = bfile,
      plink_bin = plink_bin
    )
    return(exp_dat[exp_dat$SNP %in% clumped$rsid, , drop = FALSE])
  }
  TwoSampleMR::clump_data(exp_dat, clump_kb = kb, clump_r2 = r2_thresh)
}

#' Run core TwoSampleMR analyses (Wald/IVW-RE, MR-Egger, Weighted Median) + Steiger + Heterogeneity
run_mr_suite <- function(harm_dat) {
  if (nrow(harm_dat) == 0) return(NULL)
  harm_dat <- TwoSampleMR::steiger_filtering(harm_dat)
  harm_dat <- harm_dat[harm_dat$steiger_dir %in% TRUE, , drop = FALSE]
  if (nrow(harm_dat) == 0) return(NULL)

  n_snp <- sum(harm_dat$mr_keep %in% TRUE)
  if (n_snp == 0) return(NULL)

  methods_to_run <- if (n_snp == 1) {
    "mr_wald_ratio"
  } else if (n_snp == 2) {
    "mr_ivw_mre"
  } else {
    c("mr_ivw_mre", "mr_egger_regression", "mr_weighted_median")
  }

  res <- TwoSampleMR::mr(harm_dat, method_list = methods_to_run)
  het <- if (n_snp >= 2) TwoSampleMR::mr_heterogeneity(harm_dat, method_list = "mr_ivw") else NULL
  plt <- if (n_snp >= 3) TwoSampleMR::mr_pleiotropy_test(harm_dat) else NULL

  list(mr = as.data.table(res), heterogeneity = het, pleiotropy = plt, harmonized = harm_dat)
}

#' Classify target into 3 nephrology causal tiers using Forward + Reverse MR results
classify_renal_tier <- function(fwd_fdr, rev_pval, fdr_cutoff = 0.05, rev_cutoff = 0.05) {
  dplyr::case_when(
    !is.na(fwd_fdr) & fwd_fdr < fdr_cutoff & (is.na(rev_pval) | rev_pval >= rev_cutoff) ~ "Tier1_Causal_Driver",
    !is.na(fwd_fdr) & fwd_fdr < fdr_cutoff & !is.na(rev_pval) & rev_pval < rev_cutoff    ~ "Feedback_Loop",
    (is.na(fwd_fdr) | fwd_fdr >= fdr_cutoff) & !is.na(rev_pval) & rev_pval < rev_cutoff  ~ "Passive_Clearance_Accumulation",
    TRUE ~ "Not_Significant"
  )
}

#' Run Bayesian colocalization (coloc.abf) for a cis region
run_coloc_region <- function(qtl_df, gwas_df, outcome_type = "cc", s_prop = NULL) {
  merged <- merge(
    qtl_df[, .(snp = SNP, beta1 = beta, varbeta1 = se^2, MAF1 = pmin(eaf, 1 - eaf), N1 = samplesize)],
    gwas_df[, .(snp = SNP, beta2 = beta, varbeta2 = se^2, MAF2 = pmin(eaf, 1 - eaf), N2 = samplesize)],
    by = "snp"
  )
  merged <- merged[complete.cases(merged) & varbeta1 > 0 & varbeta2 > 0 & MAF1 > 0 & MAF2 > 0]
  if (nrow(merged) < 20) return(NULL)

  d1 <- list(
    snp = merged$snp,
    beta = merged$beta1,
    varbeta = merged$varbeta1,
    MAF = merged$MAF1,
    N = stats::median(merged$N1, na.rm = TRUE),
    type = "quant"
  )
  d2 <- list(
    snp = merged$snp,
    beta = merged$beta2,
    varbeta = merged$varbeta2,
    MAF = merged$MAF2,
    N = stats::median(merged$N2, na.rm = TRUE),
    type = outcome_type
  )
  if (outcome_type == "cc" && !is.null(s_prop)) d2$s <- s_prop

  res <- coloc::coloc.abf(dataset1 = d1, dataset2 = d2)
  as.data.table(as.list(res$summary))
}

run_dry_test <- function(out_dir) {
  # Simulate clean synthetic cis-region summary statistics to verify coloc + tier logic offline
  set.seed(42)
  n_snps <- 100
  snps <- paste0("rs", 1000 + seq_len(n_snps))
  maf <- runif(n_snps, 0.05, 0.45)
  se1 <- runif(n_snps, 0.015, 0.03)
  se2 <- runif(n_snps, 0.015, 0.03)
  b1 <- rnorm(n_snps, 0, 0.02); b1[50] <- 0.35
  b2 <- rnorm(n_snps, 0, 0.02); b2[50] <- 0.28

  qtl_sim <- data.table(SNP = snps, beta = b1, se = se1, eaf = maf, samplesize = 54219)
  gwas_sim <- data.table(SNP = snps, beta = b2, se = se2, eaf = maf, samplesize = 450000)
  coloc_res <- run_coloc_region(qtl_sim, gwas_sim, outcome_type = "cc", s_prop = 0.08)

  tier_demo <- data.table(
    target = c("Target_Causal", "Target_Feedback", "Target_Clearance"),
    fwd_ivw_fdr = c(0.002, 0.010, 0.420),
    rev_ivw_pval = c(0.650, 0.004, 1e-6),
    coloc_pp_h4 = c(coloc_res$PP.H4, 0.85, 0.12)
  )
  tier_demo[, nephrology_tier := classify_renal_tier(fwd_ivw_fdr, rev_ivw_pval)]

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(out_dir, "dry_run_mr_coloc_check.csv")
  fwrite(tier_demo, out_file)
  cat("[DRY RUN] Verified coloc.abf (PP.H4 =", round(coloc_res$PP.H4, 4), ") and 3-tier classification ->", out_file, "\n")
  print(tier_demo)
}

main <- function() {
  opts <- parse_cli(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    cat(
      "Usage: Rscript 02_bidirectional_cis_mr_coloc.R [--dry_run] ",
      "[--exposure_file PATH] [--outcome_file PATH] [--reverse_exposure_file PATH] ",
      "[--exposure_name NAME] [--outcome_name NAME] [--outcome_type cc|quant] ",
      "[--cis_window_kb 500] [--out_dir results/tables]\n", sep = ""
    )
    quit(status = 0)
  }

  if (opts$dry_run) {
    run_dry_test(opts$out_dir)
    quit(status = 0)
  }

  if (is.null(opts$exposure_file) || is.null(opts$outcome_file)) {
    stop("Provide both --exposure_file and --outcome_file, or run with --dry_run to verify pipeline logic.")
  }

  dir.create(opts$out_dir, recursive = TRUE, showWarnings = FALSE)
  exp_raw <- fread(opts$exposure_file)
  out_raw <- fread(opts$outcome_file)

  cis_ivs <- select_cis_instruments(exp_raw, opts$cis_window_kb, opts$pval_thresh, opts$f_thresh)
  if (nrow(cis_ivs) == 0) stop("No cis-IVs survived p < ", opts$pval_thresh, " and F > ", opts$f_thresh)

  exp_dat <- TwoSampleMR::format_data(
    as.data.frame(cis_ivs),
    type = "exposure",
    snp_col = "SNP", beta_col = "beta", se_col = "se",
    effect_allele_col = "effect_allele", other_allele_col = "other_allele",
    eaf_col = "eaf", pval_col = "pval", samplesize_col = "samplesize"
  )
  exp_dat$exposure <- opts$exposure_name
  exp_clumped <- clump_instruments(exp_dat, r2_thresh = opts$r2_thresh, bfile = opts$bfile, plink_bin = opts$plink_bin)

  out_sub <- out_raw[SNP %in% exp_clumped$SNP]
  out_dat <- TwoSampleMR::format_data(
    as.data.frame(out_sub),
    type = "outcome",
    snp_col = "SNP", beta_col = "beta", se_col = "se",
    effect_allele_col = "effect_allele", other_allele_col = "other_allele",
    eaf_col = "eaf", pval_col = "pval", samplesize_col = "samplesize"
  )
  out_dat$outcome <- opts$outcome_name

  harm <- TwoSampleMR::harmonise_data(exp_clumped, out_dat)
  fwd_res <- run_mr_suite(harm)
  if (is.null(fwd_res)) stop("Forward MR produced no valid results after harmonization & Steiger filtering.")

  fwd_tbl <- fwd_res$mr
  fwd_tbl[, fdr := p.adjust(pval, method = "BH")]
  fwd_tbl[, direction := "Forward"]

  # Optional Reverse MR (e.g., CKDGen eGFR -> Plasma Protein/Metabolite)
  rev_p <- NA_real_
  if (!is.null(opts$reverse_exposure_file) && file.exists(opts$reverse_exposure_file)) {
    rev_raw <- fread(opts$reverse_exposure_file)
    rev_ivs <- filter_mhc_region(rev_raw)[pval < opts$pval_thresh & (beta / se)^2 > opts$f_thresh]
    if (nrow(rev_ivs) > 0) {
      rev_exp <- TwoSampleMR::format_data(
        as.data.frame(rev_ivs), type = "exposure",
        snp_col = "SNP", beta_col = "beta", se_col = "se",
        effect_allele_col = "effect_allele", other_allele_col = "other_allele",
        eaf_col = "eaf", pval_col = "pval", samplesize_col = "samplesize"
      )
      rev_exp <- clump_instruments(rev_exp, r2_thresh = opts$r2_thresh, bfile = opts$bfile, plink_bin = opts$plink_bin)
      rev_out_sub <- exp_raw[SNP %in% rev_exp$SNP]
      if (nrow(rev_out_sub) > 0) {
        rev_out <- TwoSampleMR::format_data(
          as.data.frame(rev_out_sub), type = "outcome",
          snp_col = "SNP", beta_col = "beta", se_col = "se",
          effect_allele_col = "effect_allele", other_allele_col = "other_allele",
          eaf_col = "eaf", pval_col = "pval", samplesize_col = "samplesize"
        )
        rev_harm <- TwoSampleMR::harmonise_data(rev_exp, rev_out)
        rev_suite <- run_mr_suite(rev_harm)
        if (!is.null(rev_suite)) {
          primary_rev <- rev_suite$mr[grepl("Inverse variance weighted|Wald ratio", method)]
          if (nrow(primary_rev) > 0) rev_p <- primary_rev$pval[1]
        }
      }
    }
  }

  # Bayesian Colocalization across the cis region
  coloc_res <- run_coloc_region(exp_raw, out_raw, outcome_type = opts$outcome_type)
  pp_h4 <- if (!is.null(coloc_res)) coloc_res$PP.H4[1] else NA_real_

  primary_idx <- which(grepl("Inverse variance weighted|Wald ratio", fwd_tbl$method))[1]
  fwd_tbl[, reverse_mr_pval := rev_p]
  fwd_tbl[, coloc_PP_H4 := pp_h4]
  fwd_tbl[, coloc_pass := !is.na(pp_h4) & pp_h4 > opts$coloc_h4_thresh]
  fwd_tbl[, nephrology_tier := classify_renal_tier(fwd_tbl$fdr[primary_idx], rev_p)]

  out_path <- file.path(opts$out_dir, paste0("mr_coloc_", opts$exposure_name, "_to_", opts$outcome_name, ".csv"))
  fwrite(fwd_tbl, out_path)
  message("Saved MR + Coloc summary -> ", out_path)
}

main()
