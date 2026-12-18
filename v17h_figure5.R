## =============================================================================
## v17h_figure5.R  （2026-11-01）—— Figure 5 定稿
##
## v17g 把 GSE130435 的分組拆開後露出兩個與稿件不符的地方：
##   (a) GSE130435 的 comparison 欄有三組，第三組是「M1+M2 combined」。
##       稿件 Methods 只寫 M1（3v5）與 M2（4v6），圖說也只寫 M1- and M2-defined，
##       combined 從未出現過 → 預設不畫。
##   (b) 圖上有八個基因，但 DPA1／DPB1 只有 Huang 有資料——因為 Methods 寫明
##       外部資料集只跑「six prespecified class II-related genes」。
##       → 預設只畫那六個，讓三個資料集的基因集一致。
##
## 兩個選擇都放在下面，要改回去只要改這兩行。
##
## 用法：在跑完 v17 + v17e 的同一個 session 裡執行
##     source(file.choose(), encoding = "UTF-8")
## =============================================================================

GENES_SIX_ONLY   <- TRUE   # TRUE = 只畫 Methods 寫的六個基因；FALSE = 連 DPA1／DPB1 一起畫
DROP_COMBINED    <- TRUE   # TRUE = 不畫 GSE130435 的 M1+M2 combined

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
BASE <- Sys.getenv("PAPER1_BASE", getwd())
if (!exists("OUT")) OUT <- file.path("SUBMISSION_7v6", "v17_outputs")
while (sink.number() > 0) sink()
sink(file.path(OUT, "v17h_log.txt"), split = TRUE)
cat("v17h_figure5.R 開始時間:", format(Sys.time()), "\n")
cat("設定：只畫六個基因 =", GENES_SIX_ONLY, "；排除 M1+M2 combined =", DROP_COMBINED, "\n")

find_file <- function(fn) {
  h <- list.files(BASE, pattern = paste0("^", gsub("\\.", "\\\\.", fn), "$"),
                  recursive = TRUE, full.names = TRUE)
  if (!length(h)) NA_character_ else h[order(nchar(h))][1]
}
SIX   <- c("HLA-DRA", "HLA-DRB1", "HLA-DQA1", "HLA-DQB1", "CD74", "CIITA")
EIGHT <- c("HLA-DRA", "HLA-DRB1", "HLA-DQA1", "HLA-DQB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA")
KEEP  <- if (GENES_SIX_ONLY) SIX else EIGHT
theme_h <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title = element_blank())

## ---- 三個資料來源 -------------------------------------------------------------
if (!exists("de_all") || is.null(de_all[["Macrophage"]]))
  stop("de_all[[\"Macrophage\"]] 不在記憶體。請在跑完 v17 的 session 裡執行。")
m <- de_all[["Macrophage"]]; m <- m[match(KEEP, m$gene), ]
fa <- data.frame(gene = KEEP, est = m$log2FoldChange,
                 lo = m$log2FoldChange - qnorm(0.975) * m$lfcSE,
                 hi = m$log2FoldChange + qnorm(0.975) * m$lfcSE,
                 ds = "Huang2023 (intact eutopic)", stringsAsFactors = FALSE)

f203 <- find_file("GSE203191_MHC2_pseudobulk.csv")
if (!is.na(f203)) {
  d <- read.csv(f203, check.names = FALSE); d <- d[d$gene %in% KEEP, ]
  fa <- rbind(fa, data.frame(gene = d$gene, est = d$log2FoldChange,
                             lo = d$log2FoldChange - qnorm(0.975) * d$lfcSE,
                             hi = d$log2FoldChange + qnorm(0.975) * d$lfcSE,
                             ds = "GSE203191 (menstrual effluent)", stringsAsFactors = FALSE))
}

f130 <- find_file("GSE130435_MHC2_pergene.csv")
if (!is.na(f130)) {
  d <- read.csv(f130, check.names = FALSE)
  cat("\nGSE130435 原始分組：\n"); print(table(d$comparison))
  if (DROP_COMBINED) {
    drop <- grepl("combin", d$comparison, ignore.case = TRUE)
    cat("排除", sum(drop), "列（", paste(unique(d$comparison[drop]), collapse = ", "), "）\n")
    d <- d[!drop, ]
  }
  d <- d[d$gene %in% KEEP, ]
  fa <- rbind(fa, data.frame(gene = d$gene, est = d$log2FC, lo = NA_real_, hi = NA_real_,
                             ds = paste0("GSE130435 (", d$comparison, ")"), stringsAsFactors = FALSE))
}

fa$gene <- factor(fa$gene, levels = rev(KEEP))
fa$ds <- factor(fa$ds, levels = unique(fa$ds))
cat("\nforest 的序列：\n"); print(levels(fa$ds))
cat("\n各基因 × 序列的估計值：\n")
print(reshape(fa[, c("gene", "ds", "est")], idvar = "gene", timevar = "ds", direction = "wide"),
      row.names = FALSE, digits = 3)

ns <- nlevels(fa$ds)
pal <- setNames(c("#B40426", "#6A8EC9", "#2E8B57", "#9B8BC4", "#D2912A")[seq_len(ns)], levels(fa$ds))
write.csv(fa, file.path(OUT, "Figure5A_forest_data_FINAL.csv"), row.names = FALSE)

p5A <- ggplot(fa, aes(est, gene, color = ds)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, orientation = "y",
                position = position_dodge(width = 0.66), linewidth = 0.45, na.rm = TRUE) +
  geom_point(size = 2.1, position = position_dodge(width = 0.66)) +
  scale_color_manual(values = pal, name = NULL) +
  labs(x = "log2 fold change, endometriosis vs control (95% CI)", y = NULL) +
  theme_h + theme(axis.text.y = element_text(face = "italic"), legend.position = "bottom",
                  legend.direction = "vertical", legend.margin = margin(t = -4),
                  legend.key.size = unit(10, "pt"), legend.text = element_text(size = 8))

fdet <- file.path(OUT, "TableS10b_detection.csv")
if (!file.exists(fdet)) stop("找不到 TableS10b_detection.csv，請先跑 v17e_external.R")
det <- read.csv(fdet, check.names = FALSE); d5 <- det[det$panel == "Canonical myeloid", ]
d5$gene <- factor(d5$gene, levels = d5$gene[order(d5$pct_all)])
p5B <- ggplot(d5, aes(pct_all, gene)) +
  geom_col(width = 0.68, fill = "#7f8c8d") +
  geom_text(aes(label = sprintf("%.0f%%", pct_all)), hjust = -0.18, size = 2.8) +
  scale_x_continuous(limits = c(0, 112), expand = expansion(mult = c(0, 0)), breaks = seq(0, 100, 25)) +
  labs(x = "Cells with detected transcript (%)", y = NULL) + theme_h +
  theme(axis.text.y = element_text(face = "italic"), panel.grid.major.y = element_blank())

fig5 <- (p5A | p5B) + plot_layout(widths = c(1.4, 1)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 13))
ggsave(file.path(OUT, "Figure_5_FINAL.png"), fig5, width = 11, height = 5.2, dpi = 300, bg = "white")
ggsave(file.path(OUT, "Figure_5_FINAL.pdf"), fig5, width = 11, height = 5.2)
cat("\n已存 Figure_5_FINAL.png／.pdf\n")
cat("核對：序列應為 Huang2023、GSE203191、GSE130435 (M1)、GSE130435 (M2) 共四條，\n",
    "與圖說「Huang2023 ..., GSE203191 ... and GSE130435 FACS-sorted M1- and M2-defined\n",
    "macrophage populations」一致。\n", sep = "")

cat("\n結束時間:", format(Sys.time()), "\n")
sink()
message("完成。請上傳 ", file.path(OUT, "v17h_log.txt"), " 與 Figure_5_FINAL.png")
