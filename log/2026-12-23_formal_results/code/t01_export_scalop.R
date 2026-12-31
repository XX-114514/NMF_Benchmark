# 把 scalop 的 H3-K27M / IDH-A / IDH-O 签名导出成长表（签名, 顺序, 基因），保留原对象里的顺序
d <- "<NMFBENCH_ROOT>/data/external/literature_g4/signatures/"
e <- new.env(); load(paste0(d, "scalop_SignaturesList.rda"), envir = e); L <- e$SignaturesList
L <- L[grep("^(H3_K27M|IDH_A|IDH_O)_", names(L))]
out <- do.call(rbind, lapply(names(L), function(n) data.frame(signature = n, rank = seq_along(L[[n]]), gene = as.character(L[[n]]))))
write.table(out, "<NMFBENCH_ROOT>/ext_pilot/data/truth/source/scalop_long.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
for (n in names(L)) cat(n, length(L[[n]]), "alphabetical:", !is.unsorted(L[[n]]), "|", head(as.character(L[[n]]), 12), "\n")
