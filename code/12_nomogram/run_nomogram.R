suppressMessages({library(rms)})
base <- "D:/openclaw-autoclaw/workspace/PFOA_NAFLD_研究方案"
fdir <- file.path(base, "05_figures")
genes <- c("EPHA2","FMO1","MYC","PHLDA1","WNT5A")
m <- read.delim(file.path(base,"02_data_raw/CIBERSORT/expr_GSE89632.txt"), row.names=1, check.names=FALSE)
m <- as.matrix(m); X1 <- m[genes,,drop=FALSE]
g1 <- read.csv(file.path(base,"03_data_processed/GSE89632_sample_groups.csv"), fileEncoding="UTF-8-BOM", colClasses="character")
y1 <- g1$GroupInferred[match(colnames(X1), g1$GSM)]
y1[grepl("liver_HC_", g1$Title[match(colnames(X1), g1$GSM)])] <- "HC"
y1 <- factor(ifelse(y1=="HC","Control","Disease"), levels=c("Control","Disease"))
Z1 <- t(scale(t(X1)))
df1 <- data.frame(t(Z1), y=y1)
dd1 <- datadist(df1); options(datadist="dd1")
fit <- lrm(y ~ EPHA2+FMO1+MYC+PHLDA1+WNT5A, data=df1, x=TRUE, y=TRUE)
lp.at <- seq(-90, 210, by=30)
png(file.path(fdir,"Fig_nomogram.png"), width=3600, height=2400, res=300, bg="white")
nom <- nomogram(fit, lp=TRUE, lp.at=lp.at)
plot(nom, xfrac=0.35, cex.axis=0.8, cex.var=0.9, tcl=0.6, lmgp=0.3,
     points.label="Points", total.points.label="Total Points")
dev.off()
tiff(file.path(fdir,"Fig_nomogram.tiff"), width=3600, height=2400, res=300, bg="white", compression="lzw")
plot(nom, xfrac=0.35, cex.axis=0.8, cex.var=0.9, tcl=0.6, lmgp=0.3,
     points.label="Points", total.points.label="Total Points")
dev.off()
# lp->prob 对照表
lpv <- seq(-90, 210, 30)
write.csv(data.frame(Linear_predictor=lpv, Probability_of_MASLD=round(plogis(lpv),5)),
          file.path(base,"04_analysis/nomogram/lp_to_prob.csv"), row.names=FALSE)
cat("NOMO4 DONE lp.at covers full range\n")
