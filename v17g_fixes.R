## =============================================================================
## v17g_fixes.R  （2026-11-01）
## 修正 v17f 跑出來後發現的兩件事：
##
## 1. Table S7 要改用「未經 padj 過濾」的巨噬結果。
##    v17 寫 TableS3 時用的是 de[[lin]] <- r[!is.na(r$padj), ]，
##    所以 DESeq2 independent filtering 判為低表現、padj = NA 的基因整列消失。
##    CIITA 就是這樣不見的——它其實有估計值（log2FC -0.031、P = 0.934），
##    只是沒有 padj。稿件要引用這個數字，表裡就必須找得到。
##
## 2. Figure 5A 的 GSE130435 欄位叫 comparison（不叫 subset），
##    v17f 沒認出來，三組比較被畫成同色三個點。本檔拆成有標示的序列。
##
## 用法：在跑完 v17 + v17f 的同一個 session 裡執行
##     source(file.choose(), encoding = "UTF-8")
## =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(patchwork)
})
BASE <- Sys.getenv("PAPER1_BASE", getwd())
if (!exists("OUT")) OUT <- file.path("SUBMISSION_7v6", "v17_outputs")
while (sink.number() > 0) sink()
sink(file.path(OUT, "v17g_log.txt"), split = TRUE)
cat("v17g_fixes.R 開始時間:", format(Sys.time()), "\n")

find_file <- function(fn) {
  h <- list.files(BASE, pattern = paste0("^", gsub("\\.", "\\\\.", fn), "$"),
                  recursive = TRUE, full.names = TRUE)
  if (!length(h)) NA_character_ else h[order(nchar(h))][1]
}
pick <- function(df, cands) { h <- intersect(cands, names(df)); if (length(h)) h[1] else NA_character_ }
theme_g <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        plot.title = element_blank())
CLS2 <- c("HLA-DRA", "HLA-DRB1", "HLA-DQA1", "HLA-DQB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA")

## =============================================================================
cat("\n", strrep("=", 72), "\n## 1. Table S7：改用未過濾的巨噬 DE（把 CIITA 等 padj=NA 的基因找回來）\n",
    strrep("=", 72), "\n", sep = "")

if (!exists("de_all") || is.null(de_all[["Macrophage"]]))
  stop("de_all[[\"Macrophage\"]] 不在記憶體。請在跑完 v17 的 session 裡執行本檔。")
mac <- de_all[["Macrophage"]]
cat("未過濾的巨噬基因數:", nrow(mac), "\n")
cat("其中 padj = NA（被 independent filtering 剔除）:", sum(is.na(mac$padj)), "\n")
cat("padj < 0.05:", sum(mac$padj < 0.05, na.rm = TRUE),
    "（上調", sum(mac$padj < 0.05 & mac$log2FoldChange > 0, na.rm = TRUE), "）——稿件寫 37（34 up）\n")

old <- find_file("TableS3_lineage_DE_v2.csv")
if (!is.na(old)) {
  s3 <- read.csv(old, check.names = FALSE)
  n_old <- sum(s3$celltype == "Macrophage")
  cat("\n舊 Table S7（由 TableS3 取巨噬）有", n_old, "列；本次有", nrow(mac),
      "列，多出來的", nrow(mac) - n_old, "個就是 padj = NA 的基因。\n")
}

cat("\n八個 class II 基因在未過濾結果裡的狀態：\n")
chk <- mac[match(CLS2, mac$gene), c("gene", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")]
print(chk, row.names = FALSE, digits = 3)
if ("CIITA" %in% mac$gene) {
  ci <- mac[mac$gene == "CIITA", ]
  cat(sprintf("\nCIITA：log2FC = %.3f，未校正 P = %.3f，padj = %s，baseMean = %.1f\n",
              ci$log2FoldChange, ci$pvalue, ifelse(is.na(ci$padj), "NA（低表現，未給校正 P）", sprintf("%.3f", ci$padj)),
              ci$baseMean))
  cat("→ 稿件 v25 原本寫的「log2 fold change -0.03; P = 0.93」是對的；v26 改成\n",
      "  「returned no estimate」是錯的，必須改回來。\n", sep = "")
}

mac_out <- mac[order(is.na(mac$padj), mac$padj, -abs(mac$log2FoldChange)), ]
out7 <- file.path(OUT, "TableS7_macrophage_DE_unfiltered.csv")
write.csv(mac_out, out7, row.names = FALSE)
cat("\n已存", out7, "（取代 v17f 產生的 TableS7_macrophage_DE.csv）\n")

## =============================================================================
cat("\n", strrep("=", 72), "\n## 2. Figure 5A：GSE130435 的三組比較拆開標示\n", strrep("=", 72), "\n", sep = "")

fa <- data.frame(gene = mac$gene[match(CLS2, mac$gene)],
                 est = mac$log2FoldChange[match(CLS2, mac$gene)],
                 lfcSE = mac$lfcSE[match(CLS2, mac$gene)],
                 stringsAsFactors = FALSE)
fa <- fa[!is.na(fa$gene), ]
fa$lo <- fa$est - qnorm(0.975) * fa$lfcSE
fa$hi <- fa$est + qnorm(0.975) * fa$lfcSE
fa <- data.frame(gene = fa$gene, est = fa$est, lo = fa$lo, hi = fa$hi,
                 ds = "Huang2023 (intact eutopic)", stringsAsFactors = FALSE)

f203 <- find_file("GSE203191_MHC2_pseudobulk.csv")
if (!is.na(f203)) {
  d <- read.csv(f203, check.names = FALSE)
  x <- data.frame(gene = d$gene, est = d$log2FoldChange,
                  lo = d$log2FoldChange - qnorm(0.975) * d$lfcSE,
                  hi = d$log2FoldChange + qnorm(0.975) * d$lfcSE,
                  ds = "GSE203191 (menstrual effluent)", stringsAsFactors = FALSE)
  fa <- rbind(fa, x[x$gene %in% CLS2, ])
}

f130 <- find_file("GSE130435_MHC2_pergene.csv")
if (!is.na(f130)) {
  d <- read.csv(f130, check.names = FALSE)
  sub <- pick(d, c("comparison", "subset", "population", "type"))
  e <- pick(d, c("log2FC", "log2FoldChange", "lfc"))
  cat("GSE130435 分組欄位:", sub, "；各組名稱與列數：\n"); print(table(d[[sub]]))
  x <- data.frame(gene = d$gene, est = d[[e]], lo = NA_real_, hi = NA_real_,
                  ds = paste0("GSE130435 (", d[[sub]], ")"), stringsAsFactors = FALSE)
  fa <- rbind(fa, x[x$gene %in% CLS2, ])
}

fa$gene <- factor(fa$gene, levels = rev(CLS2))
fa$ds <- factor(fa$ds, levels = unique(fa$ds))
cat("\nforest 的序列：\n"); print(levels(fa$ds))
pal <- setNames(c("#B40426", "#6A8EC9", "#2E8B57", "#9B8BC4", "#D2912A",
                  "#7B68A6")[seq_len(nlevels(fa$ds))], levels(fa$ds))
write.csv(fa, file.path(OUT, "Figure5A_forest_data_v17g.csv"), row.names = FALSE)

p5A <- ggplot(fa, aes(est, gene, color = ds)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, orientation = "y",
                position = position_dodge(width = 0.7), linewidth = 0.45, na.rm = TRUE) +
  geom_point(size = 2, position = position_dodge(width = 0.7)) +
  scale_color_manual(values = pal, name = NULL) +
  labs(x = "log2 fold change, endometriosis vs control (95% CI)", y = NULL) +
  theme_g + theme(axis.text.y = element_text(face = "italic"), legend.position = "bottom",
                  legend.direction = "vertical", legend.margin = margin(t = -4),
                  legend.key.size = unit(10, "pt"), legend.text = element_text(size = 7.8))

fdet <- file.path(OUT, "TableS10b_detection.csv")
if (!file.exists(fdet)) stop("找不到 TableS10b_detection.csv，請先跑 v17e_external.R")
det <- read.csv(fdet, check.names = FALSE)
d5 <- det[det$panel == "Canonical myeloid", ]
d5$gene <- factor(d5$gene, levels = d5$gene[order(d5$pct_all)])
p5B <- ggplot(d5, aes(pct_all, gene)) +
  geom_col(width = 0.68, fill = "#7f8c8d") +
  geom_text(aes(label = sprintf("%.0f%%", pct_all)), hjust = -0.18, size = 2.8) +
  scale_x_continuous(limits = c(0, 112), expand = expansion(mult = c(0, 0)), breaks = seq(0, 100, 25)) +
  labs(x = "Cells with detected transcript (%)", y = NULL) + theme_g +
  theme(axis.text.y = element_text(face = "italic"), panel.grid.major.y = element_blank())

fig5 <- (p5A | p5B) + plot_layout(widths = c(1.5, 1)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 13))
ggsave(file.path(OUT, "Figure_5_combined_v17g.png"), fig5, width = 12, height = 5.8, dpi = 300, bg = "white")
ggsave(file.path(OUT, "Figure_5_combined_v17g.pdf"), fig5, width = 12, height = 5.8)
cat("\n已存 Figure_5_combined_v17g.png／.pdf\n")

cat("\n結束時間:", format(Sys.time()), "\n")
sink()
message("完成。請上傳 ", file.path(OUT, "v17g_log.txt"), " 與 Figure_5_combined_v17g.png")
