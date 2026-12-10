# 列出 R 格式签名文件的内容：每个对象的元素名和基因数
d <- commandArgs(trailingOnly = TRUE)[1]; j <- commandArgs(trailingOnly = TRUE)[2]
show <- function(nm, x) {
  if (is.list(x) && !is.data.frame(x)) { cat(sprintf("%s: list of %d | ", nm, length(x))); cat(paste(sprintf("%s=%d", names(x), lengths(x)), collapse = "; "), "\n")
  } else if (is.matrix(x) || is.data.frame(x)) { cat(sprintf("%s: %s %d x %d | cols: %s\n", nm, class(x)[1], nrow(x), ncol(x), paste(head(colnames(x), 45), collapse = "; ")))
  } else cat(sprintf("%s: %s length %d\n", nm, class(x)[1], length(x))) }
for (f in list.files(d, pattern = "\\.rda$", full.names = TRUE)) { e <- new.env(); load(f, envir = e); for (n in ls(e)) show(paste0(basename(f), "::", n), get(n, e)) }
show("gavish2023_MP_list.RDS.gz", readRDS(gzcon(file(file.path(d, "gavish2023_MP_list.RDS.gz"), "rb"))))
for (f in c("Pathway_genelist.rds", "Pathway_Exclusive_genelist.rds", "HClust_Pathway_celltype_specific_genelist.rds")) { x <- readRDS(file.path(j, f)); show(f, x)
  if (is.list(x) && is.list(x[[1]])) for (n in names(x)) show(paste0("  ", n), x[[n]]) }
