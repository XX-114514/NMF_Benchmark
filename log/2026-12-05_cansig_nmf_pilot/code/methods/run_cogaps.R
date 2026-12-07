# run_cogaps.R —— CoGAPS（Fertig et al.；贝叶斯非负分解）
#
# 原理轴上的位置：
#   - 观测模型：高斯，每个元素按其不确定度加权（默认不确定度 = 0.1 × 表达值，下限 0.1）；
#   - 先验：W、H 上的"原子"先验（稀疏的伽马分布原子），用 MCMC（吉布斯采样）推断；
#   - 输入：log1p(CP10k)，即在对数尺度上做线性分解（原理轴 A3：log 输入）。
#
# 用法：Rscript run_cogaps.R <场景> <K> <种子> <输出目录>

args <- commandArgs(trailingOnly = TRUE)
scenario <- args[1]; K <- as.integer(args[2]); seed <- as.integer(args[3]); out_dir <- args[4]
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "common.R"))
suppressPackageStartupMessages(library(CoGAPS))

# ---- 参数（每项都注明来源）----
PARAMS <- list(
  nIterations = 2000L   # 沿用 T/NK 预实验（CoGAPS 默认 50000，这里为省时大幅减少，结果单独标注）
)

# 1) 读数据；2) 构造输入：log1p(CP10k)，稠密
d <- load_input(scenario)
X <- as.matrix(log1p(to_cp10k(d$counts, d$meta$library_size_allgenes)))
cat(sprintf("[输入] log1p(CP10k)，%d 个基因 × %d 个细胞\n", nrow(X), ncol(X)))

# 3) 调用方法
fit <- timed(suppressMessages(CoGAPS(X, nPatterns = K, nIterations = PARAMS$nIterations, seed = seed,
                                     messages = FALSE, nThreads = 1L,
                                     checkpointOutFile = file.path(tempdir(), "cogaps.ckpt"))))
m <- fit$value
chisq <- m@metadata$chisq
cat(sprintf("[拟合] %d 次迭代，最终 chi² = %.4g，耗时 %.1f 秒\n", PARAMS$nIterations, min(chisq), fit$seconds))

# 4) 导出：featureLoadings 为 基因 × K；sampleFactors 为 细胞 × K，转置成 K × 细胞
W <- m@featureLoadings[d$genes, , drop = FALSE]
H <- t(m@sampleFactors[d$cells, , drop = FALSE])
info <- list(method = "CoGAPS", scenario = scenario, K = K, seed = seed,
             package = paste("CoGAPS", pkg_version("CoGAPS")), input_space = "log1p_cp10k",
             params = PARAMS, n_iter = PARAMS$nIterations, converged = NULL,
             objective_name = "CoGAPS 最小 chi²", objective = min(chisq), seconds = fit$seconds,
             W_scale = "featureLoadings 原样（对数尺度上的线性载荷）", H_scale = "sampleFactors 原样",
             note = "CoGAPS 不提供可判定的收敛标准")
save_result(out_dir, W, H, d$genes, d$cells, info)
