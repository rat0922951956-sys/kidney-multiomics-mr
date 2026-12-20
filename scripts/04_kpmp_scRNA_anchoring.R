#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 04_kpmp_scRNA_anchoring.R
# Anchor Tier-1 causal renal proteins into the KPMP Human Kidney Single-Cell Atlas:
#   1) Cell-type specificity DotPlot across Healthy, AKI, CKD, and DKD
#   2) Differential expression across disease severity (Healthy -> AKI -> CKD/DKD)
#   3) Optional CellChat ligand-receptor communication around aPT, MyoF (FAP+),
#      and Macrophages (ITGAM+)
#
# Usage:
#   Rscript scripts/04_kpmp_scRNA_anchoring.R --seurat_rds data/raw/kpmp_kidney.rds --genes HAVCR1,FAP,ITGAM
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

parse_cli <- function(args) {
  opts <- list(
    seurat_rds = "data/raw/kpmp_kidney.rds",
    genes = "HAVCR1,FAP,ITGAM",
    celltype_col = "celltype",
    condition_col = "disease_category",
    out_dir = "results",
    run_cellchat = FALSE,
    help = FALSE
  )
  i <- 1
  while (i <= length(args)) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      opts$help <- TRUE
    } else if (arg == "--run_cellchat") {
      opts$run_cellchat <- TRUE
    } else if (grepl("^--", arg) && i < length(args)) {
      key <- sub("^--", "", arg)
      if (key %in% names(opts)) {
        i <- i + 1
        opts[[key]] <- args[i]
      }
    }
    i <- i + 1
  }
  opts
}

main <- function() {
  opts <- parse_cli(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    cat("Usage: Rscript 04_kpmp_scRNA_anchoring.R --seurat_rds PATH --genes HAVCR1,FAP,ITGAM [--celltype_col celltype] [--condition_col disease_category] [--run_cellchat]\n")
    quit(status = 0)
  }

  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("Package 'Seurat' is required. Install with: install.packages('Seurat')")
  }
  if (!file.exists(opts$seurat_rds)) {
    stop("KPMP Seurat RDS not found: ", opts$seurat_rds, "\nDownload from https://atlas.kpmp.org/repository and place into data/raw/")
  }

  dir.create(file.path(opts$out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(opts$out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

  obj <- readRDS(opts$seurat_rds)
  genes <- trimws(unlist(strsplit(opts$genes, ",")))
  genes_present <- intersect(genes, rownames(obj))
  if (length(genes_present) == 0) stop("None of the requested genes were found in Seurat object.")

  Seurat::Idents(obj) <- opts$celltype_col
  p_dot <- Seurat::DotPlot(obj, features = genes_present) +
    Seurat::RotatedAxis() +
    ggtitle("KPMP Human Kidney Single-Cell Anchoring of Causal Targets")
  ggsave(file.path(opts$out_dir, "figures", "kpmp_target_dotplot.pdf"), p_dot, width = 9, height = 5)

  # Disease-stage expression summary (Healthy vs AKI vs CKD/DKD)
  if (opts$condition_col %in% colnames(obj@meta.data)) {
    avg_expr <- Seurat::AverageExpression(obj, features = genes_present, group.by = c(opts$celltype_col, opts$condition_col))$RNA
    avg_dt <- as.data.table(as.matrix(avg_expr), keep.rownames = "gene_symbol")
    fwrite(avg_dt, file.path(opts$out_dir, "tables", "kpmp_avg_expression_by_celltype_disease.csv"))
  }

  if (opts$run_cellchat) {
    if (!requireNamespace("CellChat", quietly = TRUE)) {
      warning("CellChat not installed; skipping cell-cell communication analysis.")
    } else {
      cc <- CellChat::createCellChat(object = obj, group.by = opts$celltype_col)
      cc@DB <- CellChat::CellChatDB.human
      cc <- CellChat::subsetData(cc)
      cc <- CellChat::identifyOverExpressedGenes(cc)
      cc <- CellChat::identifyOverExpressedInteractions(cc)
      cc <- CellChat::computeCommunProb(cc)
      cc <- CellChat::filterCommunication(cc, min.cells = 10)
      cc <- CellChat::computeCommunProbPathway(cc)
      cc <- CellChat::aggregateNet(cc)
      saveRDS(cc, file.path(opts$out_dir, "tables", "kpmp_cellchat_object.rds"))
    }
  }

  message("KPMP single-cell anchoring completed -> ", opts$out_dir)
}

main()
