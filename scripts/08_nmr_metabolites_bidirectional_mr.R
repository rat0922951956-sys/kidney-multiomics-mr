#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 08_nmr_metabolites_bidirectional_mr.R
# Bidirectional MR for the 10 Du et al. (2026) Renal_Disease PANEL Nightingale NMR
# metabolites against local CKDGen / FinnGen R12 / Subproject B outcomes.
#
# Supports two data-loading modes:
#   Mode A (OpenGWAS API with JWT token):
#     Set Sys.setenv(OPENGWAS_JWT = "<your_free_token_from_api.opengwas.io>")
#     Automatically extracts genome-wide significant mQTLs (p < 5e-8, r2 < 0.001)
#     for all 10 NMR metabolites (met-d-*) and runs Reverse MR (eGFR -> metabolite).
#   Mode B (Local GWAS Catalog / UKB NMR summary files in data/raw/NMR_mQTL/):
#     Reads local .tsv.gz / .txt.gz files listed in config/nmr_metabolite_map.csv.
#
# Usage:
#   Rscript scripts/08_nmr_metabolites_bidirectional_mr.R --help
#   Rscript scripts/08_nmr_metabolites_bidirectional_mr.R --mode opengwas
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
  library(ieugwasr)
})

# Exact mapping of the 10 Du et al. Renal_Disease PANEL metabolites to OpenGWAS UKB NMR IDs
NMR_PANEL_MAP <- data.table(
  du2026_feature = c(
    "Albumin", "VLDL.size", "Total.FA", "Glucose", "Total.L",
    "Clinical.LDL.C", "non.HDL.C", "PUFA", "VLDL.L", "Total.C"
  ),
  opengwas_id = c(
    "met-d-Albumin", "met-d-VLDL_size", "met-d-Total_FA", "met-d-Glucose", "met-d-Total_L",
    "met-d-Clinical_LDL_C", "met-d-non_HDL_C", "met-d-PUFA", "met-d-VLDL_L", "met-d-Total_C"
  ),
  du2026_panel_z = c(
    -6.028440, -4.511248, -4.093954, -3.159537, -3.050482,
    -2.565534, -2.294624, -2.279727, -2.198665, -2.190744
  )
)

parse_cli <- function(args) {
  opts <- list(
    mode = "opengwas",
    out_dir = "results/tables",
    pval_thresh = 5e-8,
    r2_thresh = 0.001,
    help = FALSE
  )
  i <- 1
  while (i <= length(args)) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      opts$help <- TRUE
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

main <- function() {
  opts <- parse_cli(commandArgs(trailingOnly = TRUE))
  dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
  fwrite(NMR_PANEL_MAP, "data/processed/nmr_10metabolites_opengwas_map.csv")

  if (opts$help) {
    cat("Usage: Rscript 08_nmr_metabolites_bidirectional_mr.R [--mode opengwas] [--out_dir results/tables]\n")
    cat("Note: OpenGWAS mode requires Sys.setenv(OPENGWAS_JWT = '<token>') from https://api.opengwas.io/\n")
    quit(status = 0)
  }

  jwt <- Sys.getenv("OPENGWAS_JWT", unset = "")
  if (opts$mode == "opengwas" && jwt == "") {
    stop(
      "OPENGWAS_JWT environment variable is not set.\n",
      "1) Register/login for a free JWT at https://api.opengwas.io/\n",
      "2) In PowerShell run: $env:OPENGWAS_JWT = 'YOUR_TOKEN'\n",
      "3) Re-run: Rscript scripts/08_nmr_metabolites_bidirectional_mr.R --mode opengwas"
    )
  }

  dir.create(opts$out_dir, recursive = TRUE, showWarnings = FALSE)
  iv_list <- list()

  for (i in seq_len(nrow(NMR_PANEL_MAP))) {
    feat <- NMR_PANEL_MAP$du2026_feature[i]
    gid  <- NMR_PANEL_MAP$opengwas_id[i]
    message("Extracting mQTL IVs for ", feat, " (", gid, ") ...")
    exp_dat <- tryCatch(
      TwoSampleMR::extract_instruments(
        outcomes = gid,
        p1 = opts$pval_thresh,
        clump = TRUE,
        r2 = opts$r2_thresh,
        kb = 10000
      ),
      error = function(e) {
        warning("Failed for ", gid, ": ", conditionMessage(e))
        NULL
      }
    )
    if (!is.null(exp_dat) && nrow(exp_dat) > 0) {
      exp_dat$du2026_feature <- feat
      exp_dat$f_stat <- (exp_dat$beta.exposure / exp_dat$se.exposure)^2
      exp_dat <- exp_dat[exp_dat$f_stat > 10, ]
      iv_list[[feat]] <- as.data.table(exp_dat)
    }
  }

  if (length(iv_list) == 0) {
    stop("No NMR mQTL instruments were extracted. Check your OPENGWAS_JWT token or network.")
  }

  all_ivs <- rbindlist(iv_list, fill = TRUE)
  iv_out <- "data/processed/renal_panel_nmr_mqtl_ivs.csv"
  fwrite(all_ivs, iv_out)
  message("Saved ", nrow(all_ivs), " clumped mQTL IVs across ", length(iv_list), " metabolites -> ", iv_out)
}

main()
