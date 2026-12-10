# g3_jiang_export.R —— 从 Jiang 2025 的 Seurat 对象里按 细胞系 × 靶基因 分层抽样，导出原始计数（全部基因）
# 抽样规则与 g3_build.py 相同：每层上限 c 相同，取使总数 ≤ 10000 的最大 c；种子 0。
# 用法：Rscript g3_jiang_export.R <通路：TGFB|IFNG|IFNB|TNFA|INS>
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
p <- commandArgs(trailingOnly = TRUE)[1]
B <- "<NMFBENCH_ROOT>"
out <- file.path(B, "ext_pilot/data/raw", paste0("jiang_", p))
if (dir.exists(out)) stop("已存在，不覆盖：", out)
o <- readRDS(file.path(B, "data/external/perturb_g3/jiang2025_pathway_zenodo14518762", sprintf("Seurat_object_%s_Perturb_seq.rds", p)))
md <- o@meta.data
ok <- !is.na(md$gene) & !is.na(md$cell_type)
strata <- paste(md$cell_type, md$gene, sep = "|")
n <- table(strata[ok]); MAXC <- 10000
cap <- max(which(sapply(seq_len(max(n)), function(c) sum(pmin(n, c))) <= MAXC))
set.seed(0)
idx <- unlist(lapply(split(which(ok), strata[ok]), function(i) if (length(i) > cap) sample(i, cap) else i))
idx <- sort(idx)
cat(sprintf("[抽样] %s：%d 个细胞中 %d 层，每层上限 %d → %d 个细胞\n", p, sum(ok), length(n), cap, length(idx)))
m <- GetAssayData(o, assay = "RNA", layer = "counts")[, idx]
dir.create(out, recursive = TRUE)
writeMM(m, file.path(out, "counts_genes_x_cells.mtx"))
writeLines(rownames(m), file.path(out, "genes.txt"))
write.table(md[idx, c("cell_type", "gene", "guide", "mixscale_score", "Batch_info", "percent.mito")], file.path(out, "cell_meta.tsv"), sep = "\t", quote = FALSE, col.names = NA)
cat("[保存]", out, "\n")
