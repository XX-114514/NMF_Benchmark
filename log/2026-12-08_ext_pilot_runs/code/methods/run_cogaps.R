# run_cogaps.R —— CoGAPS（Fertig et al.；贝叶斯非负分解）
#
# 原理轴上的位置：
#   - 观测模型：高斯，每个元素按其不确定度加权（默认不确定度 = 0.1 × 表达值，下限 0.1）；
#   - 先验：W、H 上的"原子"先验（稀疏的伽马分布原子），用 MCMC（吉布斯采样）推断；
#   - 输入：log1p(CP10k)，即在对数尺度上做线性分解（原理轴 A3：log 输入）。
#
# v2（2026-12-07）：全部用 CoGAPS 3.33.2 的默认值（核对自 CogapsParams 的 initialize 方法）：
#   nIterations = 50000、alphaA = alphaP = 0.01、maxGibbsMassA = maxGibbsMassP = 100、
#   sparseOptimization = FALSE、uncertainty = NULL、单线程、不做分布式。
#   v1 只跑了 2000 次迭代（默认值的 1/25），MCMC 远未充分混合，v1 的 CoGAPS 结果作废。
# 50000 次迭代单次要 1–4 天。这个版本的 CoGAPS 编译时关闭了检查点功能（实测：读检查点时报
# "CoGAPS was built with checkpoints disabled"），所以不能断点续跑，放在 long 分区一次跑完。
#
# 用法：Rscript run_cogaps.R <场景> <K> <种子> <输出目录> [nIterations，仅用于试跑]

args <- commandArgs(trailingOnly = TRUE)
scenario <- args[1]; K <- as.integer(args[2]); seed <- as.integer(args[3]); out_dir <- args[4]
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "common.R"))
suppressPackageStartupMessages(library(CoGAPS))

# ---- 参数（每项都注明来源）----
PARAMS <- list(
  nIterations = 50000L         # CoGAPS 默认值
)
if (length(args) >= 5) PARAMS$nIterations <- as.integer(args[5])          # 只用于玩具数据试跑

# 1) 读数据；2) 构造输入：log1p(CP10k)，稠密
d <- load_input(scenario)
X <- as.matrix(log1p(to_cp10k(d$counts, d$meta$library_size_allgenes)))
cat(sprintf("[输入] log1p(CP10k)，%d 个基因 × %d 个细胞\n", nrow(X), ncol(X)))

# 3) 调用方法。其余参数全部取 CogapsParams 的默认值
params <- CogapsParams(nPatterns = K, nIterations = PARAMS$nIterations, seed = seed)
fit <- timed(CoGAPS(X, params = params, messages = TRUE, outputFrequency = 5000L, nThreads = 1L,
                    checkpointOutFile = file.path(tempdir(), "cogaps.ckpt")))
m <- fit$value
chisq <- m@metadata$meanChiSq   # 采样期的平均 chi²（CoGAPS 3.33 只返回这一个数）
cat("[返回的 metadata 字段] ", paste(names(m@metadata), collapse = ", "), "\n")
cat(sprintf("[拟合] %d 次迭代，采样期平均 chi² = %.4g，耗时 %.1f 秒\n", PARAMS$nIterations, chisq, fit$seconds))

# 4) 导出：featureLoadings 为 基因 × K；sampleFactors 为 细胞 × K，转置成 K × 细胞
W <- m@featureLoadings[d$genes, , drop = FALSE]
H <- t(m@sampleFactors[d$cells, , drop = FALSE])
info <- list(method = "CoGAPS", scenario = scenario, K = K, seed = seed,
             package = paste("CoGAPS", pkg_version("CoGAPS")), input_space = "log1p_cp10k",
             params = c(PARAMS, list(alphaA = params@alphaA, alphaP = params@alphaP,
                                     maxGibbsMassA = params@maxGibbsMassA, maxGibbsMassP = params@maxGibbsMassP,
                                     sparseOptimization = params@sparseOptimization)),
             n_iter = PARAMS$nIterations, converged = NULL,
             objective_name = "CoGAPS 采样期平均 chi²", objective = chisq, seconds = fit$seconds,
             W_scale = "featureLoadings 原样（对数尺度上的线性载荷）", H_scale = "sampleFactors 原样",
             note = "CoGAPS 不提供可判定的收敛标准；迭代次数为默认的 50000（平衡期和采样期各 50000 次）")
save_result(out_dir, W, H, d$genes, d$cells, info)
