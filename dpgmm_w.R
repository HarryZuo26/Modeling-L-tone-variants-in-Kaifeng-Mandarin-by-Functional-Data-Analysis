# ============================================
# DP-GMM on (s1,s2) with gamma grid search for variance-weighting
# ============================================

need_pkgs <- c("readr","dplyr","dirichletprocess","cluster","ggplot2","tibble")
to_install <- setdiff(need_pkgs, rownames(installed.packages()))
if (length(to_install)) install.packages(to_install, repos = "https://cloud.r-project.org")
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(dirichletprocess)
  library(cluster); library(ggplot2); library(tibble)
})

set.seed(20251028)

pc_path      <- "path of input csv"
zscore_path  <- "path of output csv"

pc_out_path      <- sub("\\.csv$", "_with_dpgmm.csv", pc_path)
zscore_out_path  <- sub("\\.csv$", "_with_dpgmm.csv", zscore_path)
eval_out_path    <- sub("\\.csv$", "_dpgmm_gamma_search.csv", pc_path)
scatter_out_path <- sub("\\.csv$", "_s1s2_scatter_dpgmm.png", pc_path)

# ---------- 可调参数 ----------
# 已知的解释方差占比（若不确定可设为 NA，脚本会用样本方差近似）
prop_var_manual <- c(s1 = 0.561, s2 = 0.233)   # <- 你的数值
use_manual_prop <- FALSE                        # TRUE=用上面的占比；FALSE=用样本方差近似

gamma_grid <- c(0, 0.5, 1, 1.5, 2)              # 网格
dp_its     <- 3000                               # DP-GMM 迭代次数（可加大以更稳）
min_weight <- 1e-6                               # 数值稳定的最小权重

# ---------- 读数据 ----------
pc <- read_csv(pc_path, show_col_types = FALSE)
req <- c("curveId","s1","s2")
miss <- setdiff(req, names(pc))
if (length(miss)) stop("缺少列：", paste(miss, collapse = ", "))

pc <- pc %>%
  mutate(s1 = suppressWarnings(as.numeric(s1)),
         s2 = suppressWarnings(as.numeric(s2)))
xy <- as.matrix(pc[, c("s1","s2")])
ok <- stats::complete.cases(xy)

if (sum(ok) < 2) stop("有效 (s1,s2) 行数不足，无法聚类。")

# ---------- 解释方差 → 基础权重 ----------
if (use_manual_prop && all(is.finite(prop_var_manual))) {
  # 用人工给定的解释方差占比
  base_prop <- prop_var_manual
} else {
  # 用样本方差近似比例
  v <- apply(xy[ok, , drop = FALSE], 2, var)
  base_prop <- v / sum(v)
}
# 避免 0 权重
base_prop <- pmax(base_prop, min_weight)

# ---------- 封装：给定 gamma → 缩放 → DP-GMM → 指标 ----------
fit_one_gamma <- function(gamma, X, ok_idx, base_prop, its = 1000) {
  w_raw <- base_prop ^ gamma
  w <- w_raw / mean(w_raw)   # 规范化到均值=1，避免尺度过大
  # 列缩放（等价于带权欧氏距离）
  Xw <- X
  Xw[,1] <- Xw[,1] * sqrt(w[1])
  Xw[,2] <- Xw[,2] * sqrt(w[2])
  
  # DP-GMM
  dp <- DirichletProcessMvnormal(Xw[ok_idx, , drop = FALSE])
  dp <- Fit(dp, its = its)
  
  labs <- tryCatch(dp$clusterLabels,
                   error = function(e) tryCatch(ClusterLabels(dp),
                                                error = function(e2) stop("无法从 DP 模型中提取标签")))
  labs <- as.integer(labs)
  
  # 轮廓系数（至少两类可计算）
  k_eff <- length(unique(labs))
  sil_mean <- NA_real_
  if (k_eff >= 2) {
    D <- dist(Xw[ok_idx, , drop = FALSE], method = "euclidean")
    sil_mean <- mean(silhouette(labs, D)[, "sil_width"])
  }
  list(labels = labs, weights = w, k = k_eff, sil = sil_mean)
}

# ---------- 网格搜索 ----------
eval_list <- vector("list", length(gamma_grid))
names(eval_list) <- paste0("gamma_", gamma_grid)

for (i in seq_along(gamma_grid)) {
  g <- gamma_grid[i]
  res <- fit_one_gamma(gamma = g, X = xy, ok_idx = ok, base_prop = base_prop, its = dp_its)
  eval_list[[i]] <- list(gamma = g, k = res$k, sil = res$sil, weights = res$weights, labels = res$labels)
  message(sprintf("gamma=%.2f -> k=%d, silhouette=%s, weights=(%.3f, %.3f)",
                  g, res$k, ifelse(is.na(res$sil), "NA", sprintf("%.3f", res$sil)),
                  res$weights[1], res$weights[2]))
}

# 评估表
eval_tbl <- tibble::tibble(
  gamma = sapply(eval_list, `[[`, "gamma"),
  k     = sapply(eval_list, `[[`, "k"),
  sil   = sapply(eval_list, `[[`, "sil"),
  w_s1  = sapply(eval_list, function(x) x$weights[1]),
  w_s2  = sapply(eval_list, function(x) x$weights[2])
) %>% arrange(desc(sil), k)  # 优先最大平均轮廓，若并列可按 k 次序

# 选择最佳 gamma（最大 sil；若全 NA，则取 k 最大者/或 gamma 最小）
if (all(is.na(eval_tbl$sil))) {
  best_row <- eval_tbl[order(-eval_tbl$k, eval_tbl$gamma), ][1, ]
  warning("所有 gamma 的 silhouette 都不可用（可能仅产生单簇）；已按最大 k 选择。")
} else {
  best_row <- eval_tbl[which.max(eval_tbl$sil), ]
}
best_gamma <- best_row$gamma
message(sprintf(">>> 选定最佳 gamma=%.2f (k=%d, silhouette=%s)",
                best_gamma, best_row$k, ifelse(is.na(best_row$sil), "NA", sprintf("%.3f", best_row$sil))))

# 保存评估表
write_csv(eval_tbl, eval_out_path)
message("已写出评估表：", eval_out_path)

# ---------- 用最佳 gamma 重新拟合并写回结果 ----------
best_res <- eval_list[[which(gamma_grid == best_gamma)]]
labels <- rep(NA_integer_, nrow(pc))
labels[ok] <- best_res$labels
pc[["DP-GMM"]] <- labels
pc[["DPGMM_gamma"]] <- best_gamma
pc[["DPGMM_k"]]     <- best_res$k
pc[["DPGMM_w_s1"]]  <- best_res$weights[1]
pc[["DPGMM_w_s2"]]  <- best_res$weights[2]

write_csv(pc, pc_out_path)
message("已写出含 DP-GMM 的文件：", pc_out_path)

# ---------- 映射到 zscore 文件 ----------
zs <- read_csv(zscore_path, show_col_types = FALSE)
if (!"curveId" %in% names(zs)) stop("zscore 文件缺少 curveId 列")
zs2 <- zs %>% left_join(pc %>% select(curveId, `DP-GMM`), by = "curveId")
write_csv(zs2, zscore_out_path)
message("已写出映射文件：", zscore_out_path)

# ---------- 可视化：s1-s2 按 DP-GMM 着色 ----------
plot_df <- pc %>% filter(complete.cases(s1, s2)) %>% mutate(`DP-GMM` = factor(`DP-GMM`))
p <- ggplot(plot_df, aes(x = s1, y = s2, color = `DP-GMM`)) +
  geom_point(alpha = 0.7, size = 2) +
  labs(
    title = sprintf("DP-GMM on (s1,s2)  |  best gamma = %.2f (k=%d)", best_gamma, best_row$k),
    x = "s1 (fPC1 score)", y = "s2 (fPC2 score)", color = "Cluster"
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave(scatter_out_path, p, width = 7, height = 6, dpi = 300)
message("已保存散点图：", scatter_out_path)

# ---------- 简报 ----------
cat("\n聚类规模：\n")
print(table(pc[["DP-GMM"]], useNA = "no"))
cat("\n网格搜索结果（前 6 行）：\n")
print(head(read_csv(eval_out_path, show_col_types = FALSE)))