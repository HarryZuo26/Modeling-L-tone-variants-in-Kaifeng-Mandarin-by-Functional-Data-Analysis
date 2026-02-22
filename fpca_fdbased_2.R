# ---- Packages ----
library(fda)
library(tidyverse)
library(emmeans)
library(mgcv)
library(itsadug)
library(devtools)

# ---- Theme & paths ----
mytheme <- theme_light() + theme(text = element_text(size = 16))
Subject.colors <- c(S01 = "red", S02 = "orange", S03 = "yellow", S04 = "green",
                    S05 = "blue", S06 = "lightblue", S07 = "brown", S08 = "purple")

plots_dir <- "/Users/apple/Desktop/UCL/202508开封话/result_1"
data_path <- "/Users/apple/Desktop/UCL/202508开封话/data_zscore.csv"
if (!dir.exists(plots_dir)) dir.create(plots_dir, recursive = TRUE)

# ---- Load & basic checks ----
curves <- read.csv(data_path) %>%
  mutate(across(c(curveId, Word, Subject, Repetition), ~ factor(.x))) %>%
  mutate(across(c(Normtime, f0), as.numeric)) %>%
  filter(Subject %in% c("S01", "S02", "S03","S04","S05","S06","S07","S08")) 
  # %>% filter(!Word %in% c("辣", "麦", "蜜","木","纳","腻","叶"))

nCurves <- curves %>% distinct(curveId) %>% nrow()
cat("Number of unique curves:", nCurves, "\n")

# 每个 curveId 的时间点数
curve_check <- curves %>%
  group_by(curveId, Subject) %>%
  summarise(time_count = n_distinct(Normtime), .groups = "drop")
print(curve_check)

# ---- 可视化少量原始曲线（可选）----
subset_curveId <- curves %>% ungroup() %>% distinct(curveId) %>% slice_sample(n = 100)
ggplot(curves %>% inner_join(subset_curveId, by = "curveId")) +
  aes(x = Normtime, y = f0, group = curveId, color = Subject) +
  geom_line(linewidth = 0.8) +
  scale_color_manual(values = Subject.colors) +
  mytheme + theme(legend.position = "bottom")

# ---- 宽格式矩阵：时间为行、每列一条曲线 ----
# 需要统一的时间网格
#  用 GCV 选择 norder/nbasis/lambda

tgrid <- sort(unique(curves$Normtime))

# 宽表 y 矩阵（行=时间点，列=曲线）
wide_df <- curves %>%
  select(curveId, Normtime, f0) %>%
  arrange(Normtime) %>%
  tidyr::pivot_wider(names_from = curveId, values_from = f0) %>%
  arrange(Normtime)

curve_ids <- setdiff(colnames(wide_df), "Normtime")
ymat <- as.matrix(wide_df[, curve_ids, drop = FALSE])

# 处理偶发缺失：对每列线性插值
if (anyNA(ymat)) {
  for (j in seq_len(ncol(ymat))) {
    yj <- ymat[, j]
    if (anyNA(yj)) {
      ok <- !is.na(yj)
      ymat[, j] <- approx(x = tgrid[ok], y = yj[ok], xout = tgrid, rule = 2)$y
    }
  }
}

# 候选集合（可按数据复杂度适当加密/放宽）
norder_set  <- c(4)                               # 通常固定为三次样条
nbasis_set  <- seq(12, 40, by = 4)                # 基函数个数
lambda_set  <- 10^seq(-8, -2, length.out = 10)    # 平滑强度（越大越平滑）

best <- list(score = Inf, norder = NA, nbasis = NA, lambda = NA, fdobj = NULL, smth = NULL)

for (norder in norder_set) {
  for (nbasis in nbasis_set) {
    if (nbasis <= norder) next                     # B 样条要求 nbasis > norder
    basis  <- create.bspline.basis(range(tgrid), nbasis = nbasis, norder = norder)
    fdParo <- fdPar(basis, Lfdobj = 2, lambda = 0) # 先占位，lambda 循环里改
    for (lambda in lambda_set) {
      fdParo$lambda <- lambda
      smth <- smooth.basis(argvals = tgrid, y = ymat, fdParobj = fdParo)
      # smooth.basis 返回每条曲线的 gcv，取平均
      score <- mean(smth$gcv, na.rm = TRUE)
      if (!is.finite(score)) next
      if (score < best$score) {
        best <- list(score = score, norder = norder, nbasis = nbasis,
                     lambda = lambda, fdobj = smth$fd, smth = smth)
      }
    }
  }
}

cat("GCV 选择结果：\n",
    "  norder =", best$norder, "\n",
    "  nbasis =", best$nbasis, "\n",
    "  lambda =", signif(best$lambda, 3), "\n",
    "  mean GCV =", signif(best$score, 4), "\n")

# 拿到最优的 fd 对象
fdobj <- best$fdobj
smth  <- best$smth

nharm <- min(10, ncol(ymat) - 1)
pca   <- pca.fd(fdobj, nharm = nharm, centerfns = TRUE)

# eigenvalues（协方差算子的特征值）
eigvals <- as.numeric(pca$values)
npc     <- length(eigvals)
cat("Number of PCs (computed):", npc, "\n")

# 累计方差比例（PEV）
pev <- round(100 * eigvals / sum(eigvals), 1)
names(pev) <- paste0("s", seq_len(npc))
PC_labels <- setNames(stringr::str_glue("PC{seq_along(pev)} ({pev}%)"), seq_along(pev))

# ---- 主成分“形状”可视化（均值 ± c * sd * PC_k）----
# 在同一 tgrid 上评估 mean 与 harmonic
# ---- 用致密网格评估并绘制 PC 形状（平滑版）----

# 更密的时间网格
dense_t <- seq(min(tgrid), max(tgrid), length.out = 200)

# 在致密网格上评估均值与谐波（主成分函数）
mu_dense    <- drop(eval.fd(dense_t, pca$meanfd))        # 长度 200
harm_dense  <- eval.fd(dense_t, pca$harmonics)           # 200 × nharm
sdFun       <- sqrt(eigvals)                             # 每个 PC 的标准差
nPC         <- min(2, ncol(harm_dense))                  # 仍画前两条

# 生成绘图数据：均值 ± c * sd * PC_k
frac_seq <- seq(-1, 1, by = .25)  

build_pc_df <- function(k) {
  map_dfr(frac_seq, function(fr) {
    tibble(
      PC = k,
      fractionOfStDev = fr,
      Normtime = dense_t,
      f0 = mu_dense + fr * sdFun[k] * harm_dense[, k]
    )
  })
}

PCcurves <- map_dfr(1:nPC, build_pc_df)

# 标签
pev <- round(100 * eigvals / sum(eigvals), 1)
PC_labels <- setNames(
  glue::glue("PC{seq_along(pev)} ({pev}%)"),
  seq_along(pev)
)

# 画图
ggplot(PCcurves) +
  aes(x = Normtime, y = f0, group = fractionOfStDev, color = fractionOfStDev) +
  geom_line(linewidth = 1) +
  scale_color_gradient2(low = "blue", mid = "grey", high = "orangered", breaks = c(-1, 0 , 1)) +
  facet_wrap(~ PC, nrow = 1, labeller = labeller(PC = as_labeller(PC_labels))) +
  labs(color = expression(frac(s[k], sigma[k]))) +
  xlab("normalized time") +
  geom_line(data = PCcurves %>% filter(fractionOfStDev == 0),
            color = 'black', linewidth = 1.2) +
  mytheme +
  theme(legend.position = "bottom")

scores_mat <- pca$scores
# 有时 nharm=1 时返回的是向量；强制成矩阵
if (is.null(dim(scores_mat))) scores_mat <- matrix(scores_mat, ncol = 1)
scores_mat <- as.matrix(scores_mat)

npc <- ncol(scores_mat)  # 以实际列数为准
colnames(scores_mat) <- paste0("s", seq_len(npc))

# （可选）用同样的 npc 截断 eigenvalues 以保持一致
eigvals <- as.numeric(pca$values)
if (length(eigvals) > npc) eigvals <- eigvals[seq_len(npc)]

# 组装 PCscores 数据框
PCscores <- as_tibble(scores_mat) %>%
  bind_cols(tibble(curveId = curve_ids)) %>%
  relocate(curveId) %>%
  left_join(curves %>% distinct(curveId, Subject), by = "curveId")

if (npc < 2) {
  stop("有效主成分少于 2 个，无法绘制 s1 vs s2 或导出 s1/s2。请检查平滑参数或数据变异度。")
}

# ---- s1 vs s2 散点图 ----
ggplot(PCscores) +
  aes(x = s1, y = s2, color = Subject) +
  geom_point() +
  scale_color_manual(values = Subject.colors) +
  mytheme + theme(legend.position = "right")

# ---- 用 fd 在致密网格上重建并画部分曲线（平滑）----
dense_t <- seq(min(tgrid), max(tgrid), length.out = 200)
Y_dense <- eval.fd(dense_t, fdobj)          # 200 × nCurves 矩阵

# 随机抽 100 条曲线
subset_ids <- sample(curve_ids, size = min(100, length(curve_ids)))
idx <- match(subset_ids, curve_ids)

curves_smooth_long <- tibble(
  Normtime = rep(dense_t, times = length(idx)),
  f0       = as.vector(Y_dense[, idx]),
  curveId  = rep(subset_ids, each = length(dense_t))
) %>%
  left_join(curves %>% distinct(curveId, Subject), by = "curveId")

ggplot(curves_smooth_long) +
  aes(x = Normtime, y = f0, group = curveId, color = Subject) +
  geom_line(linewidth = 0.8) +
  scale_color_manual(values = Subject.colors) +
  mytheme +
  theme(legend.position = "bottom")

# # 若要箱线图（按 Subject 分布的 scores），可以打开下面代码：
# PCscores_long <- PCscores %>%
#   pivot_longer(cols = starts_with("s"), names_to = "PC", values_to = "score") %>%
#   mutate(PC = factor(PC, levels = names(pev),
#                      labels = stringr::str_glue("{names(pev)} ({pev}%)")))
# PCscores_long %>%
#   filter(PC %in% levels(PCscores_long$PC)[1:2]) %>%
#   ggplot(aes(x = Subject, y = score, color = Subject)) +
#   geom_boxplot() +
#   facet_wrap(~ PC) +
#   scale_color_manual(values = Subject.colors) +
#   mytheme + theme(legend.position = "bottom")

# ---- 导出每个 curveId 的 s1/s2 到 CSV（保持原文件名与目录）----
if (!all(c("s1", "s2") %in% colnames(PCscores))) {
  stop("FPCA 的主成分不足两个，无法导出 s1 和 s2。")
}

scores_out <- PCscores %>%
  transmute(curveId = as.character(curveId),
            s1 = as.numeric(s1),
            s2 = as.numeric(s2)) %>%
  arrange(curveId)

out_csv <- file.path(plots_dir, "pc_scores_s1_s2_bys.csv")
readr::write_csv(scores_out, out_csv)
cat("已导出 PC 分数到：", out_csv, "\n")