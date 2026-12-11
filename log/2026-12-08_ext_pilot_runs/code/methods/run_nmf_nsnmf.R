# run_nmf_nsnmf.R —— R 包 NMF 的 nsNMF（non-smooth NMF，Pascual-Montano et al. 2006）
#
# 原理轴上的位置：KL 散度 + 一个"平滑矩阵" S：X ≈ W S H，S = (1-θ) I + (θ/K) 1 1ᵀ。
# θ 越大，S 把各程序"抹平"得越厉害，为了仍能重构 X，W 和 H 被迫变得更稀疏。
# 所以 nsNMF 是"通过平滑矩阵诱导稀疏"的正则化方法（原理轴 A4）。
#
# 导出时把 S 并入 W（W_out = W S），这样 X ≈ W_out H 与其他方法的形式一致。
# 并入前先核对：包给出的拟合值 fitted(m) 是否等于 W S H（避免把 S 乘两次）。
#
# 用法：Rscript run_nmf_nsnmf.R <场景> <K> <种子> <输出目录>

args <- commandArgs(trailingOnly = TRUE)
scenario <- args[1]; K <- as.integer(args[2]); seed <- as.integer(args[3]); out_dir <- args[4]
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "common.R"))
suppressPackageStartupMessages(library(NMF))

# ---- 参数（每项都注明来源）----
# v2（2026-12-07）：NMF 包 0.28 的默认值是 nrun = 1、seed = "random"（这里传整数种子，仍是随机初始化）、
# maxIter = 2000、停止准则 = connectivity（连续 40 次检查连通矩阵不变）。
# v1 用默认的 2000 次时多数任务用满上限（未收敛）。迭代上限只升不降：提到 10000，停止仍由默认准则决定。
PARAMS <- list(
  nrun = 1L,          # NMF 包默认值
  maxIter = 10000L    # 默认 2000；为了收敛提高到 10000
)

# 1) 读数据；2) 构造输入：CP10k，稠密
d <- load_input(scenario)
X <- as.matrix(to_cp10k(d$counts, d$meta$library_size_allgenes))
cat(sprintf("[输入] CP10k，%d 个基因 × %d 个细胞\n", nrow(X), ncol(X)))

# 3) 调用方法
fit <- timed(nmf(X, K, method = "nsNMF", nrun = PARAMS$nrun, seed = seed,
                 maxIter = PARAMS$maxIter, .options = "v0"))
m <- fit$value
n_iter <- as.integer(niter(m)); converged <- n_iter < PARAMS$maxIter
theta <- fit(m)@theta
cat(sprintf("[拟合] θ = %.2f，迭代 %d 次，%s，耗时 %.1f 秒\n", theta, n_iter,
            ifelse(converged, "已收敛", "未收敛（用满迭代上限）"), fit$seconds))

# 4) 导出：把平滑矩阵 S 并入 W
W <- basis(m); H <- coef(m)
S <- smoothing(fit(m))                                   # K × K 平滑矩阵
ref <- fitted(m)                                         # 包给出的 X 的拟合值
err_WSH <- max(abs(W %*% S %*% H - ref)) / max(abs(ref)) # 若 fitted = W S H，这个应接近 0
err_WH  <- max(abs(W %*% H - ref)) / max(abs(ref))
cat(sprintf("[核对] 相对误差：fitted vs W S H = %.2e；fitted vs W H = %.2e\n", err_WSH, err_WH))
if (err_WSH < 1e-6) {
  W_out <- W %*% S; absorbed <- "W_out = W S（已核对 fitted = W S H）"
} else if (err_WH < 1e-6) {
  W_out <- W; absorbed <- "basis 已含 S（核对 fitted = W H）"
} else stop("无法确定 S 是否已包含在 basis 中，停止，请人工检查")

info <- list(method = "NMF_nsNMF", scenario = scenario, K = K, seed = seed,
             package = paste("NMF", pkg_version("NMF")), input_space = "cp10k",
             params = PARAMS, theta = theta, n_iter = n_iter, converged = converged,
             objective_name = "NMF deviance", objective = deviance(m), seconds = fit$seconds,
             W_scale = absorbed, H_scale = "原样", rel_err_WSH = err_WSH, rel_err_WH = err_WH)
save_result(out_dir, W_out, H, d$genes, d$cells, info)
