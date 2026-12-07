# run_fasttopics.R —— fastTopics 的泊松 NMF（Carbonetto et al. 2023）
#
# 原理轴上的位置：泊松似然（等价于 KL 散度，β = 1），输入原始计数，
# 用序贯坐标下降（SCD）+ 外推加速求解。泊松 NMF 与多项式主题模型等价（归一化后）。
# 与 sklearn_kl / brunet 的目标函数同族，但直接用原始计数而不是 CP10k。
#
# 用法：Rscript run_fasttopics.R <场景> <K> <种子> <输出目录>

args <- commandArgs(trailingOnly = TRUE)
scenario <- args[1]; K <- as.integer(args[2]); seed <- as.integer(args[3]); out_dir <- args[4]
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "common.R"))
suppressPackageStartupMessages(library(fastTopics))

# ---- 参数（每项都注明来源）----
PARAMS <- list(
  numiter = 200L,        # 外层迭代次数。沿用 T/NK 预实验
  method = "scd",        # 沿用 T/NK 预实验（fastTopics 推荐）
  extrapolate = TRUE,    # 沿用 T/NK 预实验
  inner_numiter = 4L     # 沿用 T/NK 预实验
)

# 1) 读数据；2) 构造输入：原始计数，细胞 × 基因
d <- load_input(scenario)
Y <- as(t(d$counts), "CsparseMatrix")
cat(sprintf("[输入] 原始计数，%d 个细胞 × %d 个基因（稀疏）\n", nrow(Y), ncol(Y)))

# 3) 调用方法：先随机初始化，再迭代拟合
set.seed(seed)
fit <- timed({
  fit0 <- init_poisson_nmf(Y, k = K, init.method = "random")
  fit_poisson_nmf(Y, fit0 = fit0, numiter = PARAMS$numiter, method = PARAMS$method,
                  control = list(extrapolate = PARAMS$extrapolate, numiter = PARAMS$inner_numiter, nc = 1L),
                  verbose = "none")
})
m <- fit$value
pr <- m$progress
delta <- pr$loglik[nrow(pr)] - pr$loglik[nrow(pr) - 1]   # 最后一次迭代对数似然的增量，越小越接近收敛
cat(sprintf("[拟合] %d 次迭代，最终对数似然 %.6g，最后一步增量 %.3g，耗时 %.1f 秒\n",
            PARAMS$numiter, pr$loglik[nrow(pr)], delta, fit$seconds))

# 4) 导出：F 为 基因 × K，L 为 细胞 × K（转置成 K × 细胞）。Y ≈ L Fᵀ
W <- m$F[d$genes, , drop = FALSE]
H <- t(m$L[d$cells, , drop = FALSE])
info <- list(method = "fastTopics", scenario = scenario, K = K, seed = seed,
             package = paste("fastTopics", pkg_version("fastTopics")), input_space = "raw_counts",
             params = PARAMS, n_iter = PARAMS$numiter, converged = NULL, final_delta_loglik = delta,
             objective_name = "泊松对数似然（越大越好）", objective = pr$loglik[nrow(pr)], seconds = fit$seconds,
             W_scale = "F 原样", H_scale = "L 原样（未归一成主题比例）",
             note = "固定迭代次数，不判定是否收敛；最后一步的对数似然增量供参考")
save_result(out_dir, W, H, d$genes, d$cells, info)
