# 核查 Jiang 2025 的 Seurat 对象：维度、是否有原始计数、元数据字段、细胞系与扰动的构成
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
args <- commandArgs(trailingOnly = TRUE); f <- args[1]; out <- args[2]
sink(out, split = TRUE)
cat("FILE", basename(f), "\nSeurat", as.character(packageVersion("Seurat")), "\n")
o <- readRDS(f)
cat("class", class(o), "\n"); print(o)
for (a in Assays(o)) {
  A <- o[[a]]; cat("\nASSAY", a, class(A), "\n")
  lays <- tryCatch(Layers(A), error = function(e) c("counts", "data"))
  for (l in lays) {
    m <- tryCatch(GetAssayData(o, assay = a, layer = l), error = function(e) tryCatch(GetAssayData(o, assay = a, slot = l), error = function(e) NULL))
    if (is.null(m) || prod(dim(m)) == 0) { cat("  layer", l, "empty\n"); next }
    x <- if (inherits(m, "sparseMatrix")) m@x[seq_len(min(2e6, length(m@x)))] else as.numeric(m[, 1:min(50, ncol(m))])
    cat(sprintf("  layer %s dim %d x %d | integer %s | max %.2f | class %s\n", l, nrow(m), ncol(m), all(x == round(x)), max(x), class(m)[1]))
    if (l == "counts" && inherits(m, "sparseMatrix")) { cs <- colSums(m); cat(sprintf("  UMI/cell median %.0f  genes/cell median %.0f\n", median(cs), median(colSums(m > 0)))) }
  }
}
md <- o@meta.data; cat("\nMETA columns:", paste(colnames(md), collapse = ", "), "\n")
for (cn in colnames(md)) {
  v <- md[[cn]]
  if (is.numeric(v)) cat(sprintf("  %s numeric: min %.3g median %.3g max %.3g NA %d\n", cn, min(v, na.rm = TRUE), median(v, na.rm = TRUE), max(v, na.rm = TRUE), sum(is.na(v))))
  else { t <- sort(table(as.character(v), useNA = "ifany"), decreasing = TRUE); cat(sprintf("  %s: %d levels | %s\n", cn, length(t), paste(sprintf("%s=%d", names(t)[1:min(12, length(t))], t[1:min(12, length(t))]), collapse = "; "))) }
}
cat("\nreductions:", paste(Reductions(o), collapse = ","), "\nDONE\n")
