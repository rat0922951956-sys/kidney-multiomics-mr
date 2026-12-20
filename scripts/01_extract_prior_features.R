#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 01_extract_prior_features.R
# Parse Du et al. (Nature Communications 2026) Supplementary Data tables to:
#   1) Extract Renal_Disease PANEL-adjusted top omics features (|z| > 1.96);
#   2) Highlight known renal/fibrosis & efferocytosis anchors (HAVCR1, FAP, ITGAM);
#   3) Partition renal-specific vs cross-organ shared features (Dementia r=0.396,
#      Liver Disease r=0.360, Heart Failure r=0.281, PAD r=0.297, AFib r=0.288).
#
# Usage:
#   Rscript scripts/01_extract_prior_features.R --raw_dir data/raw --out_dir data/processed
#   Rscript scripts/01_extract_prior_features.R --demo --out_dir data/processed
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

parse_cli <- function(args) {
  opts <- list(
    raw_dir = "data/raw",
    out_dir = "data/processed",
    z_thresh = 1.96,
    demo = FALSE,
    help = FALSE
  )
  i <- 1
  while (i <= length(args)) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      opts$help <- TRUE
    } else if (arg == "--demo") {
      opts$demo <- TRUE
    } else if (arg == "--raw_dir" && i < length(args)) {
      i <- i + 1; opts$raw_dir <- args[i]
    } else if (arg == "--out_dir" && i < length(args)) {
      i <- i + 1; opts$out_dir <- args[i]
    } else if (arg == "--z_thresh" && i < length(args)) {
      i <- i + 1; opts$z_thresh <- as.numeric(args[i])
    }
    i <- i + 1
  }
  opts
}

read_table_flex <- function(path) {
  if (grepl("\\.xlsx?$", path, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("Package 'readxl' is needed to read Excel files: ", path)
    }
    sheets <- readxl::excel_sheets(path)
    # Prefer sheets mentioning Renal, PANEL, or combined; otherwise read first non-README sheet
    target_sheet <- sheets[1]
    hit <- grep("renal|panel|combined|feature|importance", sheets, ignore.case = TRUE, value = TRUE)
    if (length(hit) > 0) target_sheet <- hit[1]
    as.data.table(readxl::read_excel(path, sheet = target_sheet))
  } else {
    fread(path)
  }
}

build_demo_anchors <- function() {
  # Verified anchors explicitly reported in Du et al. (Nat Commun 2026) main text & Fig 4
  anchors <- data.table(
    feature = c("HAVCR1", "FAP", "ITGAM"),
    omics_layer = c("Proteomics", "Proteomics", "Proteomics"),
    panel_z_score = c(2.96, NA_real_, NA_real_),
    reported_role = c(
      "Confirmed renal proximal tubule injury marker (KIM-1, z=2.96 in PANEL model)",
      "Shared renal-liver fibrosis and tissue remodeling driver",
      "Shared renal-liver inflammatory immune cell recruitment driver (CD11b)"
    ),
    pathway_module = c(
      "Renal_Tubular_Injury",
      "Renal_Liver_Fibrosis_Axis",
      "Renal_Liver_Immune_Fibrosis_Axis"
    ),
    cross_organ_anchor = c(
      "Renal_Specific_Highlight",
      "Liver_Disease (r=0.360)",
      "Liver_Disease (r=0.360)"
    )
  )

  cross_organ_corr <- data.table(
    trait_pair = c(
      "Renal_Disease__Dementia",
      "Renal_Disease__Liver_Disease",
      "Renal_Disease__PAD",
      "Renal_Disease__Atrial_Fibrillation",
      "Renal_Disease__COPD",
      "Renal_Disease__Heart_Failure",
      "Renal_Disease__CHD",
      "Renal_Disease__T2_Diabetes"
    ),
    pearson_r_fig4 = c(0.396, 0.360, 0.297, 0.288, 0.288, 0.281, 0.211, 0.203),
    subproject_relevance = c("B", "A", "B", "B", "Reference", "B", "B", "C")
  )

  list(anchors = anchors, cross_organ = cross_organ_corr)
}

normalize_supp_cols <- function(dt) {
  nm <- tolower(names(dt))
  setnames(dt, names(dt), nm)

  # Harmonize common column variants across Supplementary Data files
  rename_map <- list(
    feature = c("feature", "protein", "metabolite", "gene", "symbol", "omics_feature", "assay"),
    trait   = c("trait", "disease", "endpoint", "outcome"),
    model   = c("baseline", "adjustment", "covariate_set", "model"),
    omics   = c("omics", "omics_layer", "block", "modality", "type"),
    zscore  = c("z", "z_score", "zscore", "normalized_importance", "normalized_importance_score", "importance_z")
  )

  for (std_col in names(rename_map)) {
    if (!std_col %in% names(dt)) {
      hit <- intersect(rename_map[[std_col]], names(dt))
      if (length(hit) > 0) setnames(dt, hit[1], std_col)
    }
  }
  dt
}

main <- function() {
  opts <- parse_cli(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    cat("Usage: Rscript 01_extract_prior_features.R [--raw_dir data/raw] [--out_dir data/processed] [--z_thresh 1.96] [--demo]\n")
    quit(status = 0)
  }

  dir.create(opts$out_dir, recursive = TRUE, showWarnings = FALSE)
  demo_data <- build_demo_anchors()
  fwrite(demo_data$cross_organ, file.path(opts$out_dir, "prior_cross_organ_correlations_fig4.csv"))

  if (opts$demo) {
    fwrite(demo_data$anchors, file.path(opts$out_dir, "prior_renal_features_panel_z196.csv"))
    cat("[DEMO] Wrote verified Du et al. renal anchors & Fig 4 cross-organ table to:", opts$out_dir, "\n")
    quit(status = 0)
  }

  supp_files <- list.files(
    opts$raw_dir,
    pattern = "(supp|supplementary|data_?7|data_?8|data_?9|source_?data).*\\.(csv|tsv|txt|xlsx?)$",
    full.names = TRUE,
    ignore.case = TRUE
  )

  if (length(supp_files) == 0) {
    fwrite(demo_data$anchors, file.path(opts$out_dir, "prior_renal_anchors_starter.csv"))
    message(
      "No Du et al. Supplementary Data files detected in '", opts$raw_dir, "'.\n",
      "Starter anchor file written to '", file.path(opts$out_dir, "prior_renal_anchors_starter.csv"), "'.\n",
      "Place Supplementary Data 7-9 / Source Data into '", opts$raw_dir, "' and re-run."
    )
    quit(status = 0)
  }

  all_extracted <- list()
  for (f in supp_files) {
    message("Reading: ", basename(f))
    dt <- tryCatch(read_table_flex(f), error = function(e) NULL)
    if (is.null(dt) || nrow(dt) == 0) next
    dt <- normalize_supp_cols(dt)

    if (!all(c("feature", "zscore") %in% names(dt))) next
    if ("trait" %in% names(dt)) {
      renal_dt <- dt[grepl("renal|kidney", trait, ignore.case = TRUE)]
    } else {
      renal_dt <- dt
    }
    if ("model" %in% names(dt)) {
      panel_dt <- renal_dt[grepl("panel", model, ignore.case = TRUE)]
      if (nrow(panel_dt) > 0) renal_dt <- panel_dt
    }

    renal_dt[, zscore := suppressWarnings(as.numeric(zscore))]
    renal_sig <- renal_dt[!is.na(zscore) & abs(zscore) > opts$z_thresh]
    if (nrow(renal_sig) > 0) {
      renal_sig[, source_file := basename(f)]
      all_extracted[[basename(f)]] <- renal_sig
    }
  }

  if (length(all_extracted) == 0) {
    fwrite(demo_data$anchors, file.path(opts$out_dir, "prior_renal_anchors_starter.csv"))
    stop("Found files in raw_dir, but none matched expected columns (feature, zscore). Check column names.")
  }

  out_dt <- rbindlist(all_extracted, fill = TRUE)
  out_dt[, is_known_paper_anchor := feature %in% c("HAVCR1", "FAP", "ITGAM")]
  setorder(out_dt, -abs(zscore))

  out_path <- file.path(opts$out_dir, "prior_renal_features_panel_z196.csv")
  fwrite(out_dt, out_path)
  message("Extracted ", nrow(out_dt), " renal features (|z| > ", opts$z_thresh, ") -> ", out_path)
}

main()
