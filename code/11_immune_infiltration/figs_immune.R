
# figs_immune.R — 4 张免疫浸润图 (Arial 300dpi)
suppressMessages({library(ggplot2); library(gridExtra)})
base <- "D:/openclaw-autoclaw/workspace/PFOA_NAFLD_研究方案"
adir <- file.path(base, "04_analysis", "cibersort")
fdir <- file.path(base, "05_figures")
dir.create(fdir, showWarnings = FALSE, recursive = TRUE)
windowsFonts(Arial = windowsFont("Arial"))
theme_set(theme_classic(base_size = 12) + theme(text = element_text(family="Arial")))

cells28 <- c("Activated B cell","Activated CD4 T cell","Activated CD8 T cell","Activated dendritic cell",
 "CD56bright natural killer cell","CD56dim natural killer cell","Central memory CD4 T cell",
 "Central memory CD8 T cell","Effector memory CD4 T cell","Effector memory CD8 T cell",
 "Eosinophil","Gamma delta T cell","Immature  B cell","Immature dendritic cell","MDSC","Macrophage",
 "Mast cell","Memory B cell","Monocyte","Natural killer T cell","Natural killer cell","Neutrophil",
 "Plasmacytoid dendritic cell","Regulatory T cell","T follicular helper cell","Type 1 T helper cell",
 "Type 17 T helper cell","Type 2 T helper cell")

read_ss <- function(lab) {
  d <- read.csv(file.path(adir, paste0("ssgsea_", lab, ".csv")), row.names = 1, check.names = FALSE)
  d$group <- factor(d$group, levels = c("HC","NAFL","NASH"))
  d
}
d1 <- read_ss("GSE48452"); d2 <- read_ss("GSE89632"); d3 <- read_ss("GSE126848")

## Fig A: GSE48452 显著细胞箱线图
sig_cells <- c("CD56bright natural killer cell","Activated dendritic cell","Natural killer T cell",
               "Central memory CD4 T cell","Activated CD4 T cell","Gamma delta T cell",
               "Immature  B cell","Mast cell")
pA <- do.call(rbind, lapply(sig_cells, function(ct)
  data.frame(cell=ct, group=d1$group, score=d1[[ct]])))
pA$cell <- factor(pA$cell, levels = sig_cells)
ggA <- ggplot(pA, aes(group, score, fill = group)) +
  geom_boxplot(outlier.size = 0.8, linewidth = 0.3) +
  facet_wrap(~cell, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = c("HC"="#4DAF4A","NAFL"="#FF7F00","NASH"="#E41A1C")) +
  labs(title = "GSE48452: ssGSEA immune infiltration (NASH vs Control, p<0.05)",
       x = NULL, y = "ssGSEA enrichment score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        strip.text = element_text(size = 8.5), legend.position = "none")

## Fig B: 三队列方向一致性热图 (log2FC NASH/HC)
wt <- read.csv(file.path(adir, "wilcoxon_ssgsea_3cohorts.csv"))
wt$med1 <- as.numeric(wt$median_g1); wt$med2 <- as.numeric(wt$median_g2)
# 近似效应量: 用中位数差
lfc <- wt[wt$comp == "NASH vs HC", ]
lfc$delta <- lfc$med1 - lfc$med2
lfc$dataset <- factor(lfc$dataset, levels = c("GSE48452","GSE89632","GSE126848"),
                      labels = c("GSE48452 (n=73)","GSE89632 (n=63)","GSE126848 (n=57)"))
lfc$cell <- factor(lfc$cell, levels = rev(cells28))
ggB <- ggplot(lfc, aes(dataset, cell, fill = delta)) +
  geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       name = expression(Delta~score)) +
  geom_point(data = subset(lfc, p < 0.05), shape = 8, size = 1.6, color = "black") +
  labs(title = "Immune cell shifts (NASH vs Control) across 3 cohorts",
       subtitle = "star = nominal p<0.05 (Wilcoxon)",
       x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        axis.text.y = element_text(size = 7.5))

save_fig <- function(p, name, w, h) {
  ggsave(file.path(fdir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(fdir, paste0(name, ".tiff")), p, width = w, height = h, dpi = 300,
         bg = "white", compression = "lzw")
}
save_fig(ggA, "Fig_immune_A_GSE48452_boxplot", 9, 5.5)
save_fig(ggB, "Fig_immune_B_3cohort_heatmap", 7.2, 9)
cat("FIGS DONE\n")
