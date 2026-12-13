# run_fasttopics.R —— fastTopics 的泊松 NMF（Carbonetto et al. 2023）
#
# 原理轴上的位置：泊松似然（等价于 KL 散度，β = 1），输入原始计数。
# 泊松 NMF 与多项式主题模型等价（归一化后）。与 sklearn_kl / brunet 的目标函数同族，但直接用原始计数。
#
# v2（2026-12-07）：按 fastTopics 0.7.38 推荐入口 fit_topic_model() 的默认流程，逐步照做：
#   初始化 init.method = "topicscore"（默认）→ 100 次 EM（control numiter = 4）
#   → 100 次 SCD + 外推（control numiter = 4, extrapolate = TRUE）。
#   这里不直接调 fit_topic_model()，只是因为它最后会把结果换算成多项式主题模型；
#   我们要保留泊松 NMF 的 F、L，与其他方法的 W、H 形式一致。三步的参数与 fit_topic_model 的默认值完全相同。
#   v1 用的是 200 次 SCD + 随机初始化（T/NK 预实验的设置），作废。
# 两个变体：
#   fastTopics           默认初始化 topicscore（基本是确定性的，每个 K 只跑种子 1）
#   fastTopics_randinit  只把初始化改成 init.method = "random"，其余相同，用于多种子实验
#
# 用法：Rscript run_fasttopics.R <场景> <K> <种子> <输出目录> [topicscore|random]

args <- commandArgs(trailingOnly = TRUE)
scenario <- args[1]; K <- as.integer(args[2]); seed <- as.integer(args[3]); out_dir <- args[4]
init_method <- if (length(args) >= 5) args[5] else "topicscore"
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "common.R"))
suppressPackageStartupMessages(library(fastTopics))

# ---- 参数（全部是 fit_topic_model 的默认值）----
# tb_atlas 版：线程数取环境变量 METHOD_THREADS（默认 1）。fastTopics 的 nc 只决定并行的线程数，不改变算法。
NC <- as.integer(Sys.getenv("METHOD_THREADS", "1"))
PARAMS <- list(
  init.method = init_method,      # 默认 "topicscore"
  numiter.main = 100L,   method.main = "em",    control.main = list(numiter = 4, nc = NC),
  numiter.refine = 100L, method.refine = "scd", control.refine = list(numiter = 4, extrapolate = TRUE, nc = NC)
)

# 1) 读数据；2) 构造输入：原始计数，细胞 × 基因
d <- load_input(scenario)
Y <- as(t(d$counts), "CsparseMatrix")
cat(sprintf("[输入] 原始计数，%d 个细胞 × %d 个基因（稀疏）；初始化 = %s\n", nrow(Y), ncol(Y), init_method))

# 3) 调用方法：初始化 → EM → SCD + 外推
set.seed(seed)
fit <- timed({
  fit0 <- init_poisson_nmf(Y, k = K, init.method = PARAMS$init.method, verbose = "none")
  fit1 <- fit_poisson_nmf(Y, fit0 = fit0, numiter = PARAMS$numiter.main, method = PARAMS$method.main,
                          control = PARAMS$control.main, verbose = "none")
  fit_poisson_nmf(Y, fit0 = fit1, numiter = PARAMS$numiter.refine, method = PARAMS$method.refine,
                  control = PARAMS$control.refine, verbose = "none")
})
m <- fit$value
pr <- m$progress
n <- nrow(pr)
delta <- pr$loglik[n] - pr$loglik[n - 1]   # 最后一次迭代对数似然的增量，越小越接近收敛
max_res <- pr$res[n]                       # KKT 条件的最大残差，fastTopics 文档建议 < 0.01 视为接近收敛
cat(sprintf("[拟合] 共 %d 次迭代，最终对数似然 %.6g，最后一步增量 %.3g，KKT 最大残差 %.3g，耗时 %.1f 秒\n",
            n, pr$loglik[n], delta, max_res, fit$seconds))

# 4) 导出：F 为 基因 × K，L 为 细胞 × K（转置成 K × 细胞）。Y ≈ L Fᵀ
W <- m$F[d$genes, , drop = FALSE]
H <- t(m$L[d$cells, , drop = FALSE])
method_name <- if (init_method == "topicscore") "fastTopics" else "fastTopics_randinit"
info <- list(method = method_name, scenario = scenario, K = K, seed = seed,
             package = paste("fastTopics", pkg_version("fastTopics")), input_space = "raw_counts",
             params = PARAMS, n_iter = n, converged = isTRUE(max_res < 0.01),
             final_delta_loglik = delta, final_max_kkt_residual = max_res,
             objective_name = "泊松对数似然（越大越好）", objective = pr$loglik[n], seconds = fit$seconds,
             W_scale = "F 原样（泊松 NMF）", H_scale = "L 原样（未归一成主题比例）",
             note = "固定迭代次数（默认流程）；converged = KKT 最大残差 < 0.01")
save_result(out_dir, W, H, d$genes, d$cells, info)
write.table(pr, gzfile(file.path(out_dir, "fasttopics_progress.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
