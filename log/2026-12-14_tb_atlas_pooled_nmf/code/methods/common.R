# common.R —— R 方法脚本共用的几个小函数（与 common.py 的约定相同）
#
# 约定：X 为 基因 × 细胞；输出 W（基因 × K）、H（K × 细胞），按方法原始输出保存，不做缩放。

suppressPackageStartupMessages({ library(Matrix); library(jsonlite) })

ROOT <- "<NMFBENCH_ROOT>/tb_atlas"

# 读入 s02 生成的统一输入。返回 list(counts = dgCMatrix 基因×细胞, genes, cells, meta)
load_input <- function(scenario) {
  d <- file.path(ROOT, "data/inputs", scenario)
  # tb_atlas 版：HDF5 里存的是 CSR（细胞 × 基因）；同一组数组按 CSC 解读就是 基因 × 细胞，不需要转置
  f <- file.path(d, "counts_cells_x_genes.h5")
  shp <- as.numeric(rhdf5::h5read(f, "shape"))                      # c(细胞数, 基因数)
  counts <- new("dgCMatrix", i = as.integer(rhdf5::h5read(f, "indices")),
                p = as.integer(rhdf5::h5read(f, "indptr", bit64conversion = "double")),
                x = as.numeric(rhdf5::h5read(f, "data")), Dim = as.integer(c(shp[2], shp[1])))
  genes <- readLines(file.path(d, "genes.txt"))
  cells <- readLines(file.path(d, "cells.txt"))
  meta <- as.data.frame(data.table::fread(file.path(d, "cell_meta.tsv"), sep = "\t", quote = "", data.table = FALSE))
  rownames(meta) <- meta$cell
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
  # tb_atlas 版：H 存成"细胞 × K"的长表（每行一个细胞），6 位有效数字
  Hdf <- data.table::data.table(cell = cells, signif(t(as.matrix(H)), 6)); data.table::setnames(Hdf, c("cell", nm))
  write.table(Wdf, gzfile(file.path(out_dir, "W.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
  data.table::fwrite(Hdf, file.path(out_dir, "H_cells_x_K.tsv.gz"), sep = "\t", quote = FALSE, compress = "gzip")
  info <- c(info, list(peak_rss_mb = peak_rss_mb(), host = Sys.info()[["nodename"]], slurm_job = Sys.getenv("SLURM_JOB_ID"),
                       slurm_array_job = Sys.getenv("SLURM_ARRAY_JOB_ID"), slurm_array_task = Sys.getenv("SLURM_ARRAY_TASK_ID"),
                       threads = Sys.getenv("OMP_NUM_THREADS"), cpus_allocated = Sys.getenv("SLURM_CPUS_PER_TASK"),
                       n_genes = length(genes), n_cells = length(cells), finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")))
  writeLines(toJSON(info, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"),
             file.path(out_dir, "run_info.json"))
  cat(sprintf("[保存] %s：W %d×%d，H %d×%d\n", out_dir, nrow(W), ncol(W), nrow(H), ncol(H)))
}

# 本进程的峰值内存（MB），读 /proc/self/status 的 VmHWM
peak_rss_mb <- function() {
  s <- tryCatch(readLines("/proc/self/status"), error = function(e) character())
  v <- grep("^VmHWM", s, value = TRUE)
  if (length(v)) round(as.numeric(gsub("[^0-9]", "", v)) / 1024, 1) else NA
}

# 计时：t <- timed(expr)；t$value 为结果，t$seconds 为耗时
timed <- function(expr) {
  t0 <- Sys.time(); value <- expr
  list(value = value, seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2))
}

pkg_version <- function(p) as.character(utils::packageVersion(p))
