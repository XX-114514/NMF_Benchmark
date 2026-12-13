# run_log1pnmf.R —— log1pNMF（泊松模型 + log1p 链接）
#
# 原理轴上的位置（A3 链接函数）：
#   计数 y ~ Poisson(λ)，并假设  log(1 + λ / cc) = Σ_k L_ck F_gk  （L、F 非负）。
#   也就是说，程序在 log1p 尺度上相加，回到计数尺度后是近似"相乘"的关系。
#   这与其他方法的 X ≈ W H（在计数或 CP10k 尺度上相加）不同。
# 因此导出的 W = F 是"链接尺度上的载荷"，可以比较基因排序和程序方向，
# 但 W H 不是对输入计数的重构，不能拿来算重构误差。
#
# v2（2026-12-07）：全部用 log1pNMF 0.1.6 的默认值：cc = 1、init_method = "rank1"、loglik = "default"
#   （cc ≥ 1 时为二次近似）、maxiter = 100、tol = 1e-8、num_ccd_iter = 3。v1 用的是随机初始化 + 200 次迭代，作废。
# 三个变体：
#   log1pNMF           纯默认（rank1 初始化是确定性的，每个 K 只跑种子 1）
#   log1pNMF_randinit  只把初始化改成 "random"，用于多种子实验
#   log1pNMF_long      只把 maxiter 从 100 提到 1000，检查默认的迭代上限是否足够
#
# 用法：Rscript run_log1pnmf.R <场景> <K> <种子> <输出目录> [default|randinit|long]

args <- commandArgs(trailingOnly = TRUE)
scenario <- args[1]; K <- as.integer(args[2]); seed <- as.integer(args[3]); out_dir <- args[4]
variant <- if (length(args) >= 5) args[5] else "default"
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "common.R"))
suppressPackageStartupMessages(library(log1pNMF))

# ---- 参数（每项都注明来源）----
# tb_atlas 版：线程数取环境变量 METHOD_THREADS（默认 1），只决定并行的线程数。
NC <- as.integer(Sys.getenv("METHOD_THREADS", "1"))
PARAMS <- list(
  cc = 1,                                                        # log1pNMF 默认值
  init_method = if (variant == "randinit") "random" else "rank1",  # 默认 "rank1"
  maxiter = if (variant == "long") 1000L else 100L               # 默认 100
)

# 1) 读数据；2) 构造输入：原始计数，细胞 × 基因（log1pNMF 的约定），保持稀疏
d <- load_input(scenario)
Y <- as(t(d$counts), "CsparseMatrix")
cat(sprintf("[输入] 原始计数，%d 个细胞 × %d 个基因（稀疏）\n", nrow(Y), ncol(Y)))

# 3) 调用方法
set.seed(seed)
fit <- timed(fit_poisson_log1p_nmf(Y, K = K, cc = PARAMS$cc, init_method = PARAMS$init_method,
                                   control = list(maxiter = PARAMS$maxiter, verbose = FALSE, threads = NC)))
m <- fit$value
tr <- m$objective_trace
n_iter <- length(tr) - 1L
rel_last <- abs(tr[length(tr)] - tr[length(tr) - 1]) / abs(tr[length(tr)])
cat(sprintf("[拟合] 迭代 %d 次（上限 %d），包返回 converged = %s，最后一步目标值相对变化 %.3g，耗时 %.1f 秒\n",
            n_iter, PARAMS$maxiter, m$converged, rel_last, fit$seconds))

# 4) 导出：FF 为 基因 × K，LL 为 细胞 × K（转置成 K × 细胞）
W <- m$FF[d$genes, , drop = FALSE]
H <- t(m$LL[d$cells, , drop = FALSE])
method_name <- c(default = "log1pNMF", randinit = "log1pNMF_randinit", long = "log1pNMF_long")[[variant]]
info <- list(method = method_name, scenario = scenario, K = K, seed = seed,
             package = paste("log1pNMF", pkg_version("log1pNMF")), input_space = "raw_counts",
             params = PARAMS, n_iter = n_iter, converged = isTRUE(m$converged), final_rel_change = rel_last,
             objective_name = "log1pNMF 目标值（链接模型，不与其他方法比较）", objective = tr[length(tr)], seconds = fit$seconds,
             factor_model = "log1p_link：W H 不是输入的重构",
             W_scale = "FF 原样（链接尺度）", H_scale = "LL 原样（链接尺度）")
save_result(out_dir, W, H, d$genes, d$cells, info)
