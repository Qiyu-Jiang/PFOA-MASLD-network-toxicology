# dca_run.R — 决策曲线分析 (训练 + 外部 GSE126848)
suppressMessages({library(rms); library(dcurves); library(ggplot2)})
base <- "D:/openclaw-autoclaw/workspace/PFOA_NAFLD_研究方案"
fdir <- file.path(base, "05_figures")
genes <- c("EPHA2","FMO1","MYC","PHLDA1","WNT5A")
rd <- function(f) { m<-read.delim(f,row.names=1,check.names=FALSE); as.matrix(m)[genes,,drop=FALSE] }
X1 <- rd(file.path(base,"02_data_raw/CIBERSORT/expr_GSE89632.txt"))
g1 <- read.csv(file.path(base,"03_data_processed/GSE89632_sample_groups.csv"), fileEncoding="UTF-8-BOM", colClasses="character")
y1 <- g1$GroupInferred[match(colnames(X1), g1$GSM)]
y1[grepl("liver_HC_", g1$Title[match(colnames(X1), g1$GSM)])] <- "HC"
y1 <- factor(ifelse(y1=="HC","Control","Disease"), levels=c("Control","Disease"))
Z1 <- t(scale(t(X1))); df1 <- data.frame(t(Z1), y=y1)
dd1 <- datadist(df1); options(datadist="dd1")
fit <- lrm(y ~ EPHA2+FMO1+MYC+PHLDA1+WNT5A, data=df1, x=TRUE, y=TRUE)
df1$pred <- predict(fit, type="fitted")

X3 <- rd(file.path(base,"02_data_raw/CIBERSORT/expr_GSE126848_log2CPM.txt"))
g3 <- read.csv(file.path(base,"04_analysis/cohort_GSE126848/gse126848_score_per_sample.csv"), colClasses="character")
y3 <- g3$group[match(colnames(X3), g3$sample)]
keep3 <- y3 %in% c("NASH","Normal-weight")
Z3 <- t(scale(t(X3)))[,keep3,drop=FALSE]
df3 <- data.frame(t(Z3), y=factor(ifelse(y3[keep3]=="NASH","Disease","Control"), levels=c("Control","Disease")))
df3$pred <- predict(fit, newdata=df3, type="fitted")

d1 <- dcurves::dca(y ~ pred, data=df1, thresholds=seq(0.01,0.99,0.01),
                   label=list(pred="5-gene nomogram"))
p1 <- as_tibble(d1)
d3 <- dcurves::dca(y ~ pred, data=df3, thresholds=seq(0.01,0.99,0.01),
                   label=list(pred="5-gene nomogram"))
p3 <- as_tibble(d3)

tb <- rbind(cbind(cohort="Training (GSE89632)", p1), cbind(cohort="External (GSE126848)", p3))
tb$cohort <- factor(tb$cohort, levels=c("Training (GSE89632)","External (GSE126848)"))
tb$label <- factor(tb$label, levels=c("Treat All","Treat None","5-gene nomogram"))

p <- ggplot(tb, aes(threshold, net_benefit, color=label, linetype=label)) +
  geom_line(linewidth=0.6) +
  facet_wrap(~cohort, scales="free_y") +
  coord_cartesian(ylim=c(-0.05,1), xlim=c(0,1)) +
  scale_color_manual(values=c("Treat All"="#888888","Treat None"="#000000","5-gene nomogram"="#B2182B")) +
  labs(x="Threshold probability", y="Net benefit",
       title="Decision curve analysis for the five-gene nomogram",
       color=NULL, linetype=NULL) +
  theme_classic(base_size=11) + theme(text=element_text(family="sans"))
ggsave(file.path(fdir,"Fig_DCA.png"), p, width=8.5, height=4.2, dpi=300, bg="white")
ggsave(file.path(fdir,"Fig_DCA.tiff"), p, width=8.5, height=4.2, dpi=300, bg="white", compression="lzw")
cat("DCA DONE\n")
