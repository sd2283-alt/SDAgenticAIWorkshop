# Check that every downloaded sample loads in Seurat; writes a summary table.
# Run from the repo root:  Rscript scripts/03_check_load.R
suppressPackageStartupMessages(library(Seurat))

samples <- list.dirs("data/visium", recursive = FALSE, full.names = FALSE)
res <- do.call(rbind, lapply(samples, function(s) {
  obj <- Load10X_Spatial(file.path("data/visium", s, "outs"))
  data.frame(sample = s, spots = ncol(obj), genes = nrow(obj),
             median_umi = median(obj$nCount_Spatial))
}))
print(res)
dir.create("results", showWarnings = FALSE)
write.csv(res, "results/sample_summary.csv", row.names = FALSE)
cat("Total spots:", sum(res$spots), "\n")   # expect ~2,000 per sample (MGH258: 2,397)
