# run_genenmf.R —— GeneNMF（Andreatta & Carmona）：每个样本单独做 NMF，再聚成跨样本的"元程序"（MP）
#
# 原理轴上的位置（A7 多样本结构）：逐样本分解 + 跨样本聚合（late integration）。
#   第 1 步 multiNMF：在每个样本内、每个 k ∈ 3..12 分别做 NMF（底层是 RcppML 0.3.x，Frobenius 损失），
#                    得到大量"样本内程序"；
#   第 2 步 getMetaPrograms：按程序之间的相似度做层次聚类，聚成 nprograms 个元程序，每个元程序取前 50 个基因。
# GeneNMF 只输出元程序的基因（及权重），不输出每个细胞的使用度 H。
#
# 完全按 CanSig 的做法运行（读源码核实：scripts/metasigs/genenmf/get_tumour_programs.R 与 genenmf.R）：
#   - 输入：预处理后的全部恶性细胞（不只 G1），Seurat 的 counts = 计数，data = log2(1e5 归一 + 1)；
#   - multiNMF(k = 3:12, nfeatures = 8000, max.exp = 100000)；
#   - 对目标 n_cluster：从 nprograms = n_cluster 开始逐个增加（最多 +10），
#     直到"细胞周期基因少于 10 个的元程序"数量 ≥ n_cluster；然后只保留这些元程序。
#   - GeneNMF 版本 0.4.0（与 CanSig 的 Docker 镜像相同）。
#
# v2（2026-12-07）两个变体：
#   cansig   （方法名 GeneNMF）        参数全部抄自 CanSig，用于复现 CanSig 的结果；
#   default  （方法名 GeneNMF_default） GeneNMF 0.4.0 自己的默认值：multiNMF(k = 5:6, nfeatures = 2000, max.exp = 3)，
#            getMetaPrograms(max.genes = 200, min.confidence = 0.2)。CanSig 的"去掉细胞周期元程序"规则两个变体都保留，
#            因为它属于 CanSig 的评测口径，不是 GeneNMF 的参数。
#
# 用法：Rscript run_genenmf.R <场景> <n_cluster 列表，如 4,5,6> <种子> <输出目录> [cansig|default]

args <- commandArgs(trailingOnly = TRUE)
scenario <- args[1]; n_clusters <- as.integer(strsplit(args[2], ",")[[1]])
seed <- as.integer(args[3]); out_dir <- args[4]
variant <- if (length(args) >= 5) args[5] else "cansig"
.libPaths(c("<NMFBENCH_ROOT>/envs/rlib_genenmf", .libPaths()))
suppressPackageStartupMessages({ library(Matrix); library(Seurat); library(GeneNMF); library(jsonlite) })

# ---- 参数 ----
PARAMS <- if (variant == "cansig") {
  list(k = 3:12, nfeatures = 8000L, max.exp = 100000, min.confidence = 0.0, max.genes = 50L,   # 全部抄自 CanSig
       cc_genes_threshold = 10L, max_extra_programs = 10L)
} else {
  list(k = 5:6, nfeatures = 2000L, max.exp = 3, min.confidence = 0.2, max.genes = 200L,        # GeneNMF 0.4.0 默认值
       cc_genes_threshold = 10L, max_extra_programs = 10L)
}
stopifnot(utils::packageVersion("RcppML") < "1.0")   # GeneNMF 0.4.0 需要 RcppML 0.3.x

# 1) 读数据（s02c 导出）
d <- file.path("<NMFBENCH_ROOT>/ext_pilot/data/inputs_genenmf", scenario)
genes <- readLines(file.path(d, "genes.txt")); cells <- readLines(file.path(d, "cells.txt"))
counts <- as(readMM(file.path(d, "counts.mtx")), "CsparseMatrix"); dimnames(counts) <- list(genes, cells)
logdata <- as(readMM(file.path(d, "logdata.mtx")), "CsparseMatrix"); dimnames(logdata) <- list(genes, cells)
meta <- read.delim(file.path(d, "cell_meta.tsv"), row.names = 1)
cat(sprintf("[输入] %d 个基因 × %d 个细胞（全部周期），%d 个样本\n", nrow(counts), ncol(counts), length(unique(meta$sample))))

# 2) 构造输入：每个样本一个 Seurat 对象（与 CanSig 的 SplitObject(split.by = "sample") 等价）
obj <- CreateSeuratObject(counts = counts, meta.data = meta)
obj <- SetAssayData(obj, layer = "data", new.data = logdata)
obj.list <- SplitObject(obj, split.by = "sample")

# 3) 调用方法
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(seed)
t0 <- Sys.time()
prog_file <- file.path(out_dir, "genenmf_sample_programs.rds")
if (file.exists(prog_file)) {
  # 已经做过 multiNMF（同一场景、同一种子）：直接读入，只重算元程序（用于把 n_cluster 扩到 2–12）
  programs <- readRDS(prog_file); t_multi <- NA
  cat(sprintf("[multiNMF] 读入已有结果 %s（%d 个样本内程序）\n", prog_file, length(programs)))
} else {
  programs <- multiNMF(obj.list, k = PARAMS$k, max.exp = PARAMS$max.exp, nfeatures = PARAMS$nfeatures, seed = seed)
  t_multi <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  saveRDS(programs, prog_file)   # 原始输出：全部样本内程序
  cat(sprintf("[multiNMF] 得到 %d 个样本内程序，耗时 %.1f 秒\n", length(programs), t_multi))
}
old_info <- if (file.exists(file.path(out_dir, "run_info.json"))) jsonlite::fromJSON(file.path(out_dir, "run_info.json")) else NULL
if (!is.null(old_info) && is.na(t_multi)) t_multi <- old_info$seconds_multiNMF
n_clusters <- n_clusters[!file.exists(file.path(out_dir, sprintf("n%d", n_clusters), "metasigs.csv"))]

cc_genes <- c(Seurat::cc.genes$s.genes, Seurat::cc.genes$g2m.genes)
summary <- list()
for (n_cluster in n_clusters) {
  for (i in seq(n_cluster, n_cluster + PARAMS$max_extra_programs)) {
    res <- getMetaPrograms(programs, nprograms = i, min.confidence = PARAMS$min.confidence, max.genes = PARAMS$max.genes)
    n_cc <- sapply(res$metaprograms.genes, function(g) length(intersect(g, cc_genes)))
    if (sum(n_cc < PARAMS$cc_genes_threshold) >= n_cluster) break
  }
  keep <- names(res$metaprograms.genes)[n_cc < PARAMS$cc_genes_threshold]
  cat(sprintf("[元程序] n_cluster = %d：nprograms = %d，去掉细胞周期元程序后保留 %d 个\n", n_cluster, i, length(keep)))
  sub <- file.path(out_dir, sprintf("n%d", n_cluster)); dir.create(sub, showWarnings = FALSE)
  saveRDS(res, file.path(sub, "getMetaPrograms_result.rds"))          # 原始输出：完整结果
  mp <- res$metaprograms.genes[keep]
  metasigs <- as.data.frame(lapply(mp, function(x) { length(x) <- max(lengths(mp)); x }))
  colnames(metasigs) <- sprintf("Sig. %d", seq_along(mp))
  write.csv(metasigs, file.path(sub, "metasigs.csv"), row.names = FALSE)   # 与 CanSig 相同格式
  w <- res$metaprograms.genes.weights[keep]                                 # 每个元程序的基因权重
  saveRDS(w, file.path(sub, "metaprogram_gene_weights.rds"))
  summary[[as.character(n_cluster)]] <- list(nprograms_used = i, n_kept = length(keep),
                                             n_cc_genes = as.list(n_cc), metrics = as.list(res$metaprograms.metrics))
}
info <- list(method = if (variant == "cansig") "GeneNMF" else "GeneNMF_default", variant = variant, scenario = scenario, seed = seed, package = paste("GeneNMF", packageVersion("GeneNMF")),
             RcppML = as.character(packageVersion("RcppML")), params = PARAMS, n_clusters = n_clusters,
             seconds_multiNMF = t_multi, seconds_total = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
             input_space = "每个样本：Seurat data = log2(1e5 归一 + 1)，全部恶性细胞（含周期细胞）",
             note = "GeneNMF 只输出元程序基因，没有细胞使用度 H；做法与 CanSig 相同", per_n_cluster = summary)
# 第一次运行写 run_info.json；之后扩展 n_cluster 时另写一个文件，不覆盖原来的记录
info_file <- if (is.null(old_info)) "run_info.json" else sprintf("run_info_extend_n%s.json", paste(n_clusters, collapse = "-"))
writeLines(toJSON(info, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"), file.path(out_dir, info_file))
cat("[完成]\n")
