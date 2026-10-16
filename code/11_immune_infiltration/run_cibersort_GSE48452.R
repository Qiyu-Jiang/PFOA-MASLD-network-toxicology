base <- "D:/openclaw-autoclaw/workspace/PFOA_NAFLD_研究方案"
adir <- file.path(base, "04_analysis", "cibersort")
dir.create(adir, showWarnings = FALSE, recursive = TRUE)
setwd(file.path(base, "02_data_raw", "CIBERSORT"))
source("CIBERSORT.R")

raw <- CIBERSORT("LM22.txt", "expr_GSE48452.txt", perm = 1000, QN = TRUE)
# 从 Results 文件直接读, 避免 matrix 降级/行名丢失问题
res_all <- read.delim("CIBERSORT-Results.txt", check.names = FALSE)
mixnames <- as.character(res_all[[1]])
raw <- as.matrix(res_all[, -1])
if (is.null(dim(raw))) { rn <- mixnames; raw <- t(raw); rownames(raw) <- rn } else { rownames(raw) <- mixnames }
lm22 <- read.delim("LM22.txt", nrows = 1, check.names = FALSE)
cts <- colnames(lm22)[-1]
colnames(raw) <- c(cts, "P-value", "Correlation", "RMSE")
cat("P<0.05:", sum(as.numeric(raw[, "P-value"]) < 0.05), "/", nrow(raw), "\n")

grp <- read.csv(file.path(base, "03_data_processed", "GSE48452_sample_groups.csv"),
                stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
gi <- match(rownames(raw), grp$GSM)
stopifnot(!any(is.na(gi)))
gvec <- grp$GroupInferred[gi]
map <- c("Control"="HC","NAFL"="NAFL","NASH"="NASH")  # 分组文件已将 Healthy obese 并入 Control
gsim <- unname(map[gvec]); stopifnot(!any(is.na(gsim)))
print(table(gsim))

res <- raw[, 1:22, drop = FALSE]
out <- data.frame(group = gsim, res, P = as.numeric(raw[, "P-value"]), Corr = as.numeric(raw[, "Correlation"]))
write.csv(out, file.path(adir, "cibersort_GSE48452.csv"), row.names = TRUE)

pwc <- function(g1, g2) {
  i1 <- which(gsim == g1); i2 <- which(gsim == g2)
  do.call(rbind, lapply(cts, function(ct) {
    w <- suppressWarnings(wilcox.test(as.numeric(res[i1, ct]), as.numeric(res[i2, ct])))
    data.frame(cell = ct, comp = paste(g1, "vs", g2),
               median_g1 = round(median(as.numeric(res[i1, ct])), 4),
               median_g2 = round(median(as.numeric(res[i2, ct])), 4),
               n1 = length(i1), n2 = length(i2),
               p = signif(w$p.value, 3), stringsAsFactors = FALSE)
  }))
}
wt <- do.call(rbind, list(pwc("NASH","HC"), pwc("NAFL","HC")))
wt$padj <- p.adjust(wt$p, method = "BH")
wt <- wt[order(wt$comp, wt$p), ]
write.csv(wt, file.path(adir, "wilcoxon_GSE48452.csv"), row.names = FALSE)
cat("\n=== NASH vs HC (padj<0.05) ===\n"); print(wt[wt$comp=="NASH vs HC" & wt$padj<0.05, ])
cat("\n=== NAFL vs HC (padj<0.05) ===\n"); print(wt[wt$comp=="NAFL vs HC" & wt$padj<0.05, ])
cat("\n=== NASH vs HealthyObese (padj<0.05) ===\n"); print(wt[wt$comp=="NASH vs HealthyObese" & wt$padj<0.05, ])
cat("DONE\n")
