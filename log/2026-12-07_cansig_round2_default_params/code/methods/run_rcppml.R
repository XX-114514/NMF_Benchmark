# run_rcppml.R —— RcppML::nmf（DeBruine et al.）
#
# 原理轴上的位置：Frobenius 损失（β = 2）+ 交替非负最小二乘（坐标下降），输入 CP10k，不加权。
# 与 sklearn_fro 的目标函数相同，区别在求解器和尺度处理。
#
# RcppML 的输出是 X ≈ w · diag(d) · h：w 的每列、h 的每行都被归一化，尺度放在 d 里。
# 导出时把 d 并入 W（W = w diag(d)），使 X ≈ W H 与其他方法一致。
# v2：默认单个起点；Frobenius 误差在本脚本里直接计算，不依赖包内部的数值。
#
# 用法：Rscript run_rcppml.R <场景> <K> <种子> <输出目录>

args <- commandArgs(trailingOnly = TRUE)
scenario <- args[1]; K <- as.integer(args[2]); seed <- as.integer(args[3]); out_dir <- args[4]
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "common.R"))
suppressPackageStartupMessages(library(RcppML))

# ---- 参数（每项都注明来源）----
# v2（2026-12-07）：RcppML 1.0.0 的默认值是 tol = 1e-4、maxit = 100、单个起点、loss = "mse"、无正则。
# 迭代上限只升不降：maxit 提到 5000，停止由默认的 tol 决定。
PARAMS <- list(
  n_restarts = 1L,   # 默认：单个起点（v1 用了 2 个起点取最优）
  tol = 1e-4,        # RcppML 默认值（v1 用了 1e-5）
  maxit = 5000L      # 默认 100；为了收敛提高到 5000
)

# Frobenius 误差 ||X - W H||² 的稀疏写法：||X||² - 2 tr(Wᵀ X Hᵀ) + tr((WᵀW)(H Hᵀ))
fro_loss <- function(X, W, H) {
  sum(X@x^2) - 2 * sum(W * (X %*% t(H))) + sum((crossprod(W)) * (H %*% t(H)))
}

# 1) 读数据；2) 构造输入：CP10k（保持稀疏，RcppML 支持稀疏矩阵）
d <- load_input(scenario)
X <- to_cp10k(d$counts, d$meta$library_size_allgenes)
cat(sprintf("[输入] CP10k，%d 个基因 × %d 个细胞（稀疏）\n", nrow(X), ncol(X)))

# 3) 调用方法：每个起点用不同的种子（seed*100 + r），取误差最小的那个
best <- NULL; losses <- c(); t0 <- Sys.time()
for (r in seq_len(PARAMS$n_restarts)) {
  m <- RcppML::nmf(X, K, tol = PARAMS$tol, maxit = PARAMS$maxit, verbose = FALSE, seed = seed * 100L + r)
  W <- m@w %*% diag(m@d, nrow = K)                     # 把尺度 d 并入 W
  H <- m@h
  loss <- fro_loss(X, W, H); losses <- c(losses, loss)
  iter <- m@misc$iter
  cat(sprintf("[起点 %d] 迭代 %s 次，Frobenius 误差 %.4g\n", r, as.character(iter), loss))
  if (is.null(best) || loss < best$loss) best <- list(W = W, H = H, loss = loss, iter = iter, r = r)
}
secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2)

# 4) 导出
info <- list(method = "RcppML", scenario = scenario, K = K, seed = seed,
             package = paste("RcppML", pkg_version("RcppML")), input_space = "cp10k", params = PARAMS,
             n_iter = best$iter, converged = isTRUE(best$iter < PARAMS$maxit), chosen_restart = best$r,
             restart_losses = losses, objective_name = "||X - W H||_F^2（本脚本计算）",
             objective = best$loss, seconds = secs, W_scale = "W = w diag(d)", H_scale = "h（每行已被 RcppML 归一）")
save_result(out_dir, best$W, best$H, d$genes, d$cells, info)
