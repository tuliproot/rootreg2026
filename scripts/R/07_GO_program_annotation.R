#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.At.tair.db)
  library(dplyr)
})

top_file <- "outputs/tables/v1_5_module_top50_genes.csv"
out_tab <- "outputs/tables"

top50 <- read.csv(top_file, stringsAsFactors = FALSE)

all_bp <- list()
all_mf <- list()
all_cc <- list()

for (m in sort(unique(top50$module))) {

  genes <- unique(top50$gene[top50$module == m])

  run_go <- function(ont_type) {
    tryCatch({
      enrichGO(
        gene = genes,
        OrgDb = org.At.tair.db,
        keyType = "TAIR",
        ont = ont_type,
        pAdjustMethod = "BH",
        pvalueCutoff = 0.2,
        qvalueCutoff = 0.2,
        readable = FALSE
      )
    }, error = function(e) NULL)
  }

  bp <- run_go("BP")
  mf <- run_go("MF")
  cc <- run_go("CC")

  if (!is.null(bp) && nrow(as.data.frame(bp)) > 0) {
    x <- as.data.frame(bp)
    x$module <- m
    all_bp[[m]] <- x
  }

  if (!is.null(mf) && nrow(as.data.frame(mf)) > 0) {
    x <- as.data.frame(mf)
    x$module <- m
    all_mf[[m]] <- x
  }

  if (!is.null(cc) && nrow(as.data.frame(cc)) > 0) {
    x <- as.data.frame(cc)
    x$module <- m
    all_cc[[m]] <- x
  }
}

if (length(all_bp) > 0)
  write.csv(bind_rows(all_bp), file.path(out_tab, "v1_7_GO_BP_all_modules.csv"), row.names = FALSE)

if (length(all_mf) > 0)
  write.csv(bind_rows(all_mf), file.path(out_tab, "v1_7_GO_MF_all_modules.csv"), row.names = FALSE)

if (length(all_cc) > 0)
  write.csv(bind_rows(all_cc), file.path(out_tab, "v1_7_GO_CC_all_modules.csv"), row.names = FALSE)

cat("Done\n")
