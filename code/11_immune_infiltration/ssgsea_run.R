# ssgsea_run.R — 三队列 ssGSEA 免疫浸润 (Charoentong 2017 28 种免疫细胞基因集)
suppressMessages(library(GSVA))
base <- "D:/openclaw-autoclaw/workspace/PFOA_NAFLD_研究方案"
adir <- file.path(base, "04_analysis", "cibersort")
dir.create(adir, showWarnings = FALSE, recursive = TRUE)

## Charoentong 2017 (Cell Rep) 28 种免疫细胞 marker 基因集 (标准 ssGSEA 免疫集)
# 来源: Charoentong et al. 2017, 补充表 S7 — 常用开源镜像内嵌于多个包; 此处用 yunshi-lab/xisBenMark 内嵌集合的公开副本
gs_file <- file.path(base, "02_data_raw", "CIBERSORT", "charoentong_28.gmt")
stopifnot(file.exists(gs_file))
# 读 gmt
lines <- readLines(gs_file)
gmt <- lapply(lines, function(l) {
  p <- strsplit(l, "\t")[[1]]
  p[-(1:2)] })
names(gmt) <- sapply(lines, function(l) strsplit(l, "\t")[[1]][1])
cat("gene sets:", length(gmt), " sizes:", paste(range(sapply(gmt, length)), collapse="-"), "\n")

run_ssgsea <- function(expr_file, groups_csv, label, use_gsm = TRUE) {
  m <- read.delim(expr_file, row.names = 1, check.names = FALSE)
  m <- as.matrix(m)
  # 基因集基因在矩阵中的覆盖
  cov <- sapply(gmt, function(g) sum(g %in% rownames(m)))
  cat(label, "gene set coverage: min", min(cov), "median", median(cov), "\n")
  # ssGSEA (GSVA >= 1.50 用 ssgseaParam)
  par <- ssgseaParam(m, gmt, minSize = 5, maxSize = 1000)
  es <- gsva(par)
  # es: gene sets x samples -> 转置
  es <- t(es)
  # 分组
  grp <- read.csv(groups_csv, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM",
                  colClasses = "character")
  gkey <- if (use_gsm) grp$GSM else grp$sample
  gi <- match(rownames(es), gkey)
  stopifnot(!any(is.na(gi)))
  gcol <- if ("GroupInferred" %in% names(grp)) "GroupInferred" else "group"
  gvec <- grp[[gcol]][gi]
  if ("Title" %in% names(grp)) gvec[grepl("liver_HC_", grp$Title[gi])] <- "HC"
  # 统一命名: Control/Normal-weight -> HC
  gvec[gvec %in% c("Control","Normal-weight")] <- "HC"
  out <- cbind(group = gvec, es)
  write.csv(out, file.path(adir, paste0("ssgsea_", label, ".csv")))
  list(es = es, grp = gvec, label = label)
}

map <- function(g, m) unname(m[g])

r1 <- run_ssgsea(file.path(base, "02_data_raw", "CIBERSORT", "expr_GSE48452.txt"),
                 file.path(base, "03_data_processed", "GSE48452_sample_groups.csv"),
                 "GSE48452", TRUE)
# GSE89632: UNK -> HC
r2 <- run_ssgsea(file.path(base, "02_data_raw", "CIBERSORT", "expr_GSE89632.txt"),
                 file.path(base, "03_data_processed", "GSE89632_sample_groups.csv"),
                 "GSE89632", TRUE)
r3 <- run_ssgsea(file.path(base, "02_data_raw", "CIBERSORT", "expr_GSE126848_log2CPM.txt"),
                 file.path(base, "04_analysis", "cohort_GSE126848", "gse126848_score_per_sample.csv"),
                 "GSE126848", FALSE)

## Wilcoxon 各队列 NASH vs HC (+ NAFL vs HC)
allw <- data.frame()
for (r in list(r1, r2, r3)) {
  for (pair in list(c("NASH","HC"), c("NAFL","HC"))) {
    g1 <- pair[1]; g2 <- pair[2]
    i1 <- which(r$grp == g1); i2 <- which(r$grp == g2)
    if (length(i1) < 3 || length(i2) < 3) next
    for (ct in colnames(r$es)) {
      w <- suppressWarnings(wilcox.test(as.numeric(r$es[i1, ct]), as.numeric(r$es[i2, ct])))
      allw <- rbind(allw, data.frame(dataset = r$label, cell = ct, comp = paste(g1, "vs", g2),
        median_g1 = round(median(as.numeric(r$es[i1, ct])), 4),
        median_g2 = round(median(as.numeric(r$es[i2, ct])), 4),
        n1 = length(i1), n2 = length(i2), p = w$p.value))
    }
  }
}
allw$padj <- ave(allw$p, allw$dataset, allw$comp, FUN = function(x) p.adjust(x, "BH"))
allw <- allw[order(allw$dataset, allw$comp, allw$p), ]
write.csv(allw, file.path(adir, "wilcoxon_ssgsea_3cohorts.csv"), row.names = FALSE)

cat("\n=== 各队列 NASH vs HC 显著细胞 (p<0.05) ===\n")
sig <- allw[allw$comp == "NASH vs HC" & allw$p < 0.05, c("dataset","cell","median_g1","median_g2","p","padj")]
print(sig, row.names = FALSE)
cat("\n=== 方向一致性: 3 队列同向的细胞 (NASH vs HC, p<0.1 任一队列) ===\n")
w <- reshape(allw[allw$comp=="NASH vs HC", c("dataset","cell","median_g1","median_g2","p")],
             idvar="cell", timevar="dataset", direction="wide")
if (nrow(w) == 0 || !all(c("median_g1.GSE48452","median_g1.GSE89632","median_g1.GSE126848") %in% names(w))) {
  cat("reshape incomplete - skip consistency table
")
} else {
  w$dir <- sign(w$median_g1.GSE48452 - w$median_g2.GSE48452) +
           sign(w$median_g1.GSE89632 - w$median_g2.GSE89632) +
           sign(w$median_g1.GSE126848 - w$median_g2.GSE126848)
  cand <- w[abs(w$dir)==3 & apply(w[,grepl("^p[.]", names(w))], 1, min) < 0.1, ]
  print(cand[, c("cell","median_g1.GSE48452","median_g1.GSE89632","median_g1.GSE126848",
                 "p.GSE48452","p.GSE89632","p.GSE126848","dir")], row.names = FALSE)
}
cat("DONE
")
