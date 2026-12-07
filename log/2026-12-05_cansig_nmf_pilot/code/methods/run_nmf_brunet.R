# run_nmf_brunet.R —— R 包 NMF 的 brunet 算法（Brunet et al. 2004）
#
# 原理轴上的位置：KL 散度（β = 1，泊松似然）+ 乘法更新；输入 CP10k，不加权，无正则。
# 与 sklearn_kl 的目标函数相同，区别在实现（R 包 NMF）和初始化方式。
#
# 用法：Rscript run_nmf_brunet.R <场景> <K> <种子> <输出目录>

args <- commandArgs(trailingOnly = TRUE)
scenario <- args[1]; K <- as.integer(args[2]); seed <- as.integer(args[3]); out_dir <- args[4]
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "common.R"))
suppressPackageStartupMessages(library(NMF))

# ---- 参数（每项都注明来源）----
PARAMS <- list(
  nrun = 1L,         # 沿用 T/NK 预实验：只跑 1 个起点（NMF 包的 nrun > 1 会自动取最优）
  maxIter = 2000L    # 沿用 T/NK 预实验；T/NK 中多数任务在 2000 次内未收敛，结果单独标注
)

# 1) 读数据
d <- load_input(scenario)

# 2) 构造输入：CP10k。NMF 包要求稠密矩阵
X <- as.matrix(to_cp10k(d$counts, d$meta$library_size_allgenes))
cat(sprintf("[输入] CP10k，%d 个基因 × %d 个细胞（稠密，约 %.0f MB）\n", nrow(X), ncol(X), object.size(X) / 1e6))

# 3) 调用方法。.options = "v0" 关闭进度输出；seed 传给 NMF 包，用于随机初始化
fit <- timed(nmf(X, K, method = "brunet", nrun = PARAMS$nrun, seed = seed,
                 maxIter = PARAMS$maxIter, .options = "v0"))
m <- fit$value
n_iter <- as.integer(niter(m))
converged <- n_iter < PARAMS$maxIter
cat(sprintf("[拟合] 迭代 %d 次，%s，耗时 %.1f 秒\n", n_iter, ifelse(converged, "已收敛", "未收敛（用满迭代上限）"), fit$seconds))

# 4) 导出：basis(m) 是 基因 × K，coef(m) 是 K × 细胞
info <- list(method = "NMF_brunet", scenario = scenario, K = K, seed = seed,
             package = paste("NMF", pkg_version("NMF")), input_space = "cp10k",
             params = PARAMS, n_iter = n_iter, converged = converged,
             objective_name = "NMF deviance（KL）", objective = deviance(m), seconds = fit$seconds,
             W_scale = "原样", H_scale = "原样")
save_result(out_dir, basis(m), coef(m), d$genes, d$cells, info)
