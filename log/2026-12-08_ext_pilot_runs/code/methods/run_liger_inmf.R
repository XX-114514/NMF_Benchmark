# run_liger_inmf.R —— LIGER 的整合 NMF（iNMF，Welch et al. 2019；RcppPlanc 实现）
#
# 原理轴上的位置（A7 多样本结构）：每个样本 g 一个矩阵 E_g，
#   E_g ≈ (W + V_g) H_g，
# W 是所有样本共享的程序，V_g 是样本 g 特有的偏移；λ 越大，越强迫 V_g 变小（更"共享"）。
# 这是把"患者特异信号"显式放进模型的做法：理想情况下患者特异的表达进入 V_g，W 只保留共享程序。
# 这里导出共享的 W 作为程序（V_g 另存为附件）。
#
# 输入处理按 LIGER 的约定：每个样本内按细胞归一（除以文库大小），再按基因缩放到单位方差（不中心化）。
# 注意：这里用全部基因上的文库大小做细胞归一，基因的标准差在**每个样本内**分别计算。
#
# 用法：Rscript run_liger_inmf.R <场景> <K> <种子> <输出目录>

args <- commandArgs(trailingOnly = TRUE)
scenario <- args[1]; K <- as.integer(args[2]); seed <- as.integer(args[3]); out_dir <- args[4]
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "common.R"))
suppressPackageStartupMessages(library(RcppPlanc))

# ---- 参数（每项都注明来源）----
PARAMS <- list(
  lambda = 5,      # LIGER 默认值，也沿用 T/NK 预实验
  niter = 30L      # LIGER 默认值，也沿用 T/NK 预实验
)

# 1) 读数据
d <- load_input(scenario)
samples <- d$meta$sample
groups <- split(seq_along(d$cells), factor(samples, levels = unique(samples)))
cat(sprintf("[分组] 按样本分成 %d 组，每组细胞数：%s\n", length(groups), paste(lengths(groups), collapse = ", ")))

# 2) 构造输入：每个样本内 细胞归一 → 基因缩放到单位方差（不中心化）
scale_not_center <- function(M) {
  sd_g <- sqrt(pmax(Matrix::rowMeans(M^2) - Matrix::rowMeans(M)^2, 0))
  sd_g[sd_g == 0] <- 1
  Diagonal(x = 1 / sd_g) %*% M
}
norm <- d$counts %*% Diagonal(x = 1 / d$meta$library_size_allgenes)
mats <- lapply(groups, function(idx) as(scale_not_center(norm[, idx, drop = FALSE]), "CsparseMatrix"))

# 3) 调用方法
set.seed(seed)   # 注意：RcppPlanc 是否使用 R 的随机数生成器尚未核实，种子是否生效需检查结果
fit <- timed(inmf(mats, k = K, lambda = PARAMS$lambda, niter = PARAMS$niter, nCores = 1L))
m <- fit$value
cat(sprintf("[拟合] %d 次迭代，目标值 %.4g，耗时 %.1f 秒\n", PARAMS$niter, m$objErr, fit$seconds))

# 4) 导出：W 为 基因 × K（共享）；每组的 H_g 为 细胞 × K，拼回原来的细胞顺序
W <- m$W
H <- matrix(0, K, length(d$cells))
for (gi in seq_along(groups)) H[, groups[[gi]]] <- t(m$H[[gi]])
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(setNames(m$V, names(groups)), file.path(out_dir, "inmf_V_per_sample.rds"))   # 附件：样本特有的 V_g

info <- list(method = "LIGER_iNMF", scenario = scenario, K = K, seed = seed,
             package = paste("RcppPlanc", pkg_version("RcppPlanc")),
             input_space = "每个样本内：细胞归一 → 基因缩放到单位方差（不中心化）",
             groups = "sample", n_groups = length(groups), params = PARAMS,
             n_iter = PARAMS$niter, converged = NULL, objective_name = "iNMF 目标值（RcppPlanc objErr）",
             objective = m$objErr, seconds = fit$seconds,
             W_scale = "共享 W 原样（不含 V_g）", H_scale = "各样本 H_g 原样拼接",
             note = "种子是否影响 RcppPlanc 的初始化尚未核实")
save_result(out_dir, W, H, d$genes, d$cells, info)
