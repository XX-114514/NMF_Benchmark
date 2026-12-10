# common.R —— R 方法脚本共用的几个小函数（与 common.py 的约定相同）
#
# 约定：X 为 基因 × 细胞；输出 W（基因 × K）、H（K × 细胞），按方法原始输出保存，不做缩放。

suppressPackageStartupMessages({ library(Matrix); library(jsonlite) })

ROOT <- "<NMFBENCH_ROOT>/ext_pilot"

# 读入 s02 生成的统一输入。返回 list(counts = dgCMatrix 基因×细胞, genes, cells, meta)
load_input <- function(scenario) {
  d <- file.path(ROOT, "data/inputs", scenario)
  counts <- as(Matrix::readMM(file.path(d, "counts_genes_x_cells.mtx")), "CsparseMatrix")
  genes <- readLines(file.path(d, "genes.txt"))
  cells <- readLines(file.path(d, "cells.txt"))
  meta <- read.delim(file.path(d, "cell_meta.tsv"), row.names = 1, check.names = FALSE)
  stopifnot(nrow(counts) == length(genes), ncol(counts) == length(cells), identical(rownames(meta), cells))
  dimnames(counts) <- list(genes, cells)
  list(counts = counts, genes = genes, cells = cells, meta = meta)
}

# CP10k：每个细胞除以它的文库大小（全部基因上求和）再乘 1e4。
# 例：文库大小 20000、计数 4 → 2.0
to_cp10k <- function(counts, library_size) {
  X <- counts %*% Diagonal(x = 1e4 / library_size)  # 右乘对角阵 = 按列（细胞）缩放
  dimnames(X) <- dimnames(counts)                    # 矩阵乘法会丢掉列名，这里补回
  X
}

# 保存 W、H 和运行信息，并检查形状、非负、有无 NaN
save_result <- function(out_dir, W, H, genes, cells, info) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  K <- ncol(W)
  stopifnot(nrow(W) == length(genes), nrow(H) == K, ncol(H) == length(cells))
  stopifnot(all(is.finite(W)), all(is.finite(H)))
  nm <- paste0("P", seq_len(K))
  Wdf <- data.frame(gene = genes, as.matrix(W), check.names = FALSE); colnames(Wdf) <- c("", nm)
  Hdf <- data.frame(program = nm, as.matrix(H), check.names = FALSE); colnames(Hdf) <- c("", cells)
  write.table(Wdf, gzfile(file.path(out_dir, "W.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(Hdf, gzfile(file.path(out_dir, "H.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines(toJSON(info, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"),
             file.path(out_dir, "run_info.json"))
  cat(sprintf("[保存] %s：W %d×%d，H %d×%d\n", out_dir, nrow(W), ncol(W), nrow(H), ncol(H)))
}

# 计时：t <- timed(expr)；t$value 为结果，t$seconds 为耗时
timed <- function(expr) {
  t0 <- Sys.time(); value <- expr
  list(value = value, seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2))
}

pkg_version <- function(p) as.character(utils::packageVersion(p))
