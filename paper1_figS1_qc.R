## =============================================================================
## paper1_figS1_qc.R — 用分析實際使用的物件重畫 Fig. S1（QC）
##
## 原因：現在的 Fig. S1 是由 objects/immune_annotated_group2.rds（7 月的舊物件）畫的，
##       percent.mt 到 25%、基因數下緣約 500；但分析用的 paper1_immune_annotated.rds
##       （v17f 第 4 節）是 201–6,793 個基因、percent.mt ≤ 20%，與 Methods 一致。
## 只讀物件，不改任何檔案；輸出到 ~/scRNA_paper2/report_figS1，並壓成 zip。
## 用法：RStudio Console → source(file.choose(), encoding = "UTF-8")。約 1–3 分鐘。
## 跑完上傳：~/scRNA_paper2/paper1_figS1_report.zip
## =============================================================================
local({
  suppressPackageStartupMessages(library(ggplot2))
  f <- Sys.getenv("P1_OBJ", path.expand("~/Documents/scRNA/SUBMISSION_7v6/objects/paper1_immune_annotated.rds"))
  if (!file.exists(f)) {
    message("找不到 paper1_immune_annotated.rds，請在視窗裡選它（SUBMISSION_7v6/objects/）。")
    f <- file.choose()
  }
  OUT <- path.expand(Sys.getenv("P1_OUT", "~/scRNA_paper2")); REP <- file.path(OUT, "report_figS1")
  unlink(REP, recursive = TRUE); dir.create(REP, recursive = TRUE)
  cat("讀取：", f, "\n"); obj <- readRDS(f)
  md <- obj@meta.data
  if (!"percent.mt" %in% names(md)) stop("物件沒有 percent.mt 欄位")
  if (!"dataset" %in% names(md)) stop("物件沒有 dataset 欄位")
  md$dataset <- factor(md$dataset, levels = intersect(c("Huang2023", "Tan2022", "Fonseca2023"), unique(md$dataset)))

  sm <- do.call(rbind, lapply(split(md, md$dataset), function(d) data.frame(
    dataset = d$dataset[1], cells = nrow(d),
    genes_min = min(d$nFeature_RNA), genes_median = median(d$nFeature_RNA), genes_max = max(d$nFeature_RNA),
    umi_min = min(d$nCount_RNA), umi_median = median(d$nCount_RNA), umi_max = max(d$nCount_RNA),
    mt_min = round(min(d$percent.mt), 2), mt_median = round(median(d$percent.mt), 2), mt_max = round(max(d$percent.mt), 2))))
  bad <- sum(md$nFeature_RNA <= 200 | md$nFeature_RNA >= 7500 | md$percent.mt >= 20)
  print(sm, row.names = FALSE)
  cat(sprintf("\n總細胞 %d；不符合 Methods 門檻（>200、<7,500 基因；<20%% 粒線體）的細胞：%d\n", nrow(md), bad))
  utils::write.table(sm, file.path(REP, "qc_summary_by_dataset.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines(c(sprintf("object: %s", f), sprintf("cells: %d", nrow(md)), sprintf("cells outside Methods thresholds: %d", bad)),
             file.path(REP, "00_SUMMARY.txt"))

  long <- rbind(data.frame(dataset = md$dataset, metric = "Genes detected per cell", value = md$nFeature_RNA),
                data.frame(dataset = md$dataset, metric = "UMI counts per cell", value = md$nCount_RNA),
                data.frame(dataset = md$dataset, metric = "Mitochondrial transcripts (%)", value = md$percent.mt))
  long$metric <- factor(long$metric, levels = c("Genes detected per cell", "UMI counts per cell", "Mitochondrial transcripts (%)"))
  thr <- data.frame(metric = factor(c("Genes detected per cell", "Genes detected per cell", "Mitochondrial transcripts (%)"),
                                    levels = levels(long$metric)), y = c(200, 7500, 20))
  p <- ggplot(long, aes(dataset, value)) +
    geom_violin(fill = "grey80", colour = "grey30", scale = "width", trim = TRUE, linewidth = 0.3) +
    geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", linewidth = 0.3) +
    geom_hline(data = thr, aes(yintercept = y), linetype = 2, colour = "grey40") +
    facet_wrap(~ metric, scales = "free_y") +
    labs(x = NULL, y = NULL) + theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"))
  ggsave(file.path(REP, "Figure_S1_QC.png"), p, width = 11, height = 4, dpi = 300)
  ggsave(file.path(REP, "Figure_S1_QC.pdf"), p, width = 11, height = 4)
  zf <- file.path(OUT, "paper1_figS1_report.zip"); if (file.exists(zf)) file.remove(zf)
  old <- setwd(OUT); on.exit(setwd(old), add = TRUE)
  zp <- Sys.which("zip"); if (nzchar(zp)) utils::zip(basename(zf), "report_figS1", flags = "-r9Xq", zip = zp)
  cat("完成。請上傳：", if (file.exists(zf)) zf else REP, "\n")
})
