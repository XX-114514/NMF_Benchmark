# run_log1pnmf.R —— log1pNMF（泊松模型 + log1p 链接）
#
# 原理轴上的位置（A3 链接函数）：
#   计数 y ~ Poisson(λ)，并假设  log(1 + λ / cc) = Σ_k L_ck F_gk  （L、F 非负）。
#   也就是说，程序在 log1p 尺度上相加，回到计数尺度后是近似"相乘"的关系。
#   这与其他方法的 X ≈ W H（在计数或 CP10k 尺度上相加）不同。
# 因此导出的 W = F 是"链接尺度上的载荷"，可以比较基因排序和程序方向，
# 但 W H 不是对输入计数的重构，不能拿来算重构误差。
#
# 用法：Rscript run_log1pnmf.R <场景> <K> <种子> <输出目录>

args <- commandArgs(trailingOnly = TRUE)
scenario <- args[1]; K <- as.integer(args[2]); seed <- as.integer(args[3]); out_dir <- args[4]
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "common.R"))
suppressPackageStartupMessages(library(log1pNMF))

# ---- 参数（每项都注明来源）----
PARAMS <- list(
  cc = 1,                  # log1pNMF 默认值
  init_method = "random",  # 沿用 T/NK 预实验
  maxiter = 200L           # 沿用 T/NK 预实验
)

# 1) 读数据；2) 构造输入：原始计数，细胞 × 基因（log1pNMF 的约定），保持稀疏
d <- load_input(scenario)
Y <- as(t(d$counts), "CsparseMatrix")
cat(sprintf("[输入] 原始计数，%d 个细胞 × %d 个基因（稀疏）\n", nrow(Y), ncol(Y)))

# 3) 调用方法
set.seed(seed)
fit <- timed(fit_poisson_log1p_nmf(Y, K = K, cc = PARAMS$cc, init_method = PARAMS$init_method,
                                   control = list(maxiter = PARAMS$maxiter, verbose = FALSE, threads = 1)))
m <- fit$value
cat(sprintf("[拟合] maxiter = %d，耗时 %.1f 秒；返回的字段：%s\n", PARAMS$maxiter, fit$seconds,
            paste(names(m), collapse = ", ")))

# 4) 导出：FF 为 基因 × K，LL 为 细胞 × K（转置成 K × 细胞）
W <- m$FF[d$genes, , drop = FALSE]
H <- t(m$LL[d$cells, , drop = FALSE])
info <- list(method = "log1pNMF", scenario = scenario, K = K, seed = seed,
             package = paste("log1pNMF", pkg_version("log1pNMF")), input_space = "raw_counts",
             params = PARAMS, n_iter = NULL, converged = NULL,
             objective_name = "（链接模型，不与其他方法比较目标值）", objective = NULL, seconds = fit$seconds,
             factor_model = "log1p_link：W H 不是输入的重构",
             W_scale = "FF 原样（链接尺度）", H_scale = "LL 原样（链接尺度）")
save_result(out_dir, W, H, d$genes, d$cells, info)
