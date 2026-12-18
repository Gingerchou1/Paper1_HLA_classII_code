## =============================================================================
## v17d_supp_figs.R  （2026-11-01）
## 補兩張補充圖，資料全部來自 v17 已經算好的物件，不重算任何統計：
##   Fig. S2 — 資料集 × 組織的細胞組成（支持正文「ectopic/peritoneal 只有
##             Fonseca2023 才有」這句）
##   Fig. S5 — HLA-DRB5 UMI比例（DR51 單倍型的UMI層級標記）與
##             調整後的巨噬估計值
##
## 用法：在剛跑完 v17_paper1B_analysis_FIXED.R 的同一個 R session 裡執行
##     source(file.choose(), encoding = "UTF-8")
## 需要記憶體裡有：obj、pbs、gp、condition_of（v17 第 1、3、6 段產生）
## 約 1 分鐘。跑完請上傳 v17d_log.txt 與兩張 png。
## =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})

if (!exists("OUT")) OUT <- file.path("SUBMISSION_7v6", "v17_outputs")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LOG4 <- file.path(OUT, "v17d_log.txt")
sink(LOG4, split = TRUE)
cat("v17d_supp_figs.R 開始時間:", format(Sys.time()), "\n輸出資料夾:", OUT, "\n")

need <- c("obj", "pbs", "gp")
miss <- need[!sapply(need, exists)]
if (length(miss)) stop("記憶體裡缺少：", paste(miss, collapse = ", "),
                       "。請先在同一個 session 跑完 v17_paper1B_analysis_FIXED.R。")

## =============================================================================
cat("\n", strrep("=", 72), "\n## Fig. S2：資料集 × 組織的細胞組成\n", strrep("=", 72), "\n", sep = "")

comp <- data.frame(dataset = as.character(obj$dataset),
                   tissue  = as.character(obj$group2),
                   lineage = as.character(obj$lineage_v2), stringsAsFactors = FALSE)
comp$tissue_lab <- gsub("\n", " ", unname(tissue_label[comp$tissue]))
tis_lv <- gsub("\n", " ", unname(tissue_label))
comp$tissue_lab <- factor(comp$tissue_lab, levels = tis_lv)
comp$dataset <- factor(comp$dataset, levels = names(pal_ds))
comp$lineage <- factor(unname(lin_label[comp$lineage]), levels = unname(lin_label[lin_fig]))

ct <- as.data.frame(table(dataset = comp$dataset, tissue = comp$tissue_lab))
cat("\n每個資料集 × 組織的細胞數：\n")
print(xtabs(Freq ~ dataset + tissue, ct), zero.print = ".")
cat("\n（零格代表該資料集沒有這個組織類型——正文說 ectopic／peritoneal 只有 Fonseca2023 有）\n")
write.csv(ct, file.path(OUT, "FigS2_dataset_tissue_counts.csv"), row.names = FALSE)

pS2A <- ggplot(ct, aes(tissue, dataset, fill = Freq)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = format(Freq, big.mark = ",")), size = 2.9) +   # 全 ASCII，避免 mbcs 轉換失敗
  scale_fill_gradient(low = "#F7F7F7", high = "#2a78d6", name = "Cells", trans = "sqrt") +
  labs(x = NULL, y = NULL) + theme_pub +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), panel.grid = element_blank(),
        legend.position = "right")

prop <- comp %>% dplyr::count(dataset, tissue_lab, lineage, name = "n") %>%
  dplyr::group_by(dataset, tissue_lab) %>% dplyr::mutate(frac = n / sum(n), tot = sum(n)) %>% dplyr::ungroup() %>%
  dplyr::filter(tot > 0)
pS2B <- ggplot(prop, aes(tissue_lab, frac, fill = lineage)) +
  geom_col(width = 0.72) +
  facet_grid(~ dataset, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = setNames(unname(pal_lin[lin_fig]), unname(lin_label[lin_fig])), name = NULL) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Fraction of immune cells") + theme_pub +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "right",
        legend.key.size = unit(9, "pt"), legend.text = element_text(size = 7.5))

pS2 <- (pS2A / pS2B) + plot_layout(heights = c(1, 1.5)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 13))
ggsave(file.path(OUT, "Figure_S2_composition.png"), pS2, width = 10, height = 8, dpi = 300, bg = "white")
ggsave(file.path(OUT, "Figure_S2_composition.pdf"), pS2, width = 10, height = 8)
cat("已存 Figure_S2_composition.png／.pdf\n")

## =============================================================================
cat("\n", strrep("=", 72), "\n## Fig. S5：HLA-DRB5 UMI比例\n", strrep("=", 72), "\n", sep = "")

if (!"DRB5_share" %in% names(gp) || all(is.na(gp$DRB5_share)))
  stop("gp 沒有 DRB5_share，代表 pseudobulk 裡沒有 HLA-DRB5。無法畫 Fig. S5。")

## 各 lineage 的 DRB5 占（DRB1 + DRB5）——與 v17 算 DQA2 share 的規則相同
share5 <- sapply(names(pbs), function(lin) {
  pb <- pbs[[lin]]; s <- setNames(rep(NA_real_, length(donor_label)), names(donor_label))
  if (!all(c("HLA-DRB1", "HLA-DRB5") %in% rownames(pb))) return(s)
  tot <- pb["HLA-DRB1", ] + pb["HLA-DRB5", ]
  s[colnames(pb)] <- ifelse(tot >= 20, 100 * pb["HLA-DRB5", ] / tot, NA); s
})
rownames(share5) <- donor_label[rownames(share5)]
share5 <- share5[intersect(donor_order, rownames(share5)), , drop = FALSE]
cat("\nDRB5 占（DRB1 + DRB5）reads（%），donor × lineage：\n"); print(round(share5, 1))
write.csv(share5, file.path(OUT, "DRB5_share_donor_lineage_v17d.csv"))

## 最大間距切點，與 v17 對 DQA2 的做法一致
g5 <- gp
s5 <- sort(g5$DRB5_share); k5 <- which.max(diff(s5)); thr5 <- (s5[k5] + s5[k5 + 1]) / 2
g5$DRB5_status <- factor(ifelse(g5$DRB5_share > thr5, "DRB5-high", "DRB5-low"),
                         levels = c("DRB5-low", "DRB5-high"))
tb5 <- table(g5$group, g5$DRB5_status)
pf5 <- fisher.test(tb5)$p.value
cat(sprintf("\n切點 %.1f%%；DRB5-high：control %d/%d、EM %d/%d；Fisher P = %.3f\n",
            thr5, tb5["Control", "DRB5-high"], sum(tb5["Control", ]),
            tb5["Endometriosis", "DRB5-high"], sum(tb5["Endometriosis", ]), pf5))
cat("稿件寫「2 of 7 controls vs 1 of 6 endometriosis donors」——請核對上面這一行。\n")
print(g5[order(match(g5$donor, donor_order)),
         c("donor", "group", "platform", "DRB5_share", "DRB5_status")], row.names = FALSE, digits = 3)
write.csv(g5[, c("GSM", "donor", "group", "platform", "DRB5_share", "DRB5_status")],
          file.path(OUT, "FigS5_DRB5_status_v17d.csv"), row.names = FALSE)

## 模型比較：優先用記憶體裡的 s6，否則讀 v17 寫出的 Table S6
if (exists("s6")) { m6 <- s6 } else {
  f6 <- file.path(OUT, "TableS6_macrophage_genotype_models.csv")
  if (!file.exists(f6)) stop("找不到 ", f6, "，且記憶體裡沒有 s6。請先跑完 v17 第 7 段。")
  m6 <- read.csv(f6, check.names = FALSE)
}
want <- c("Standard (~ condition)", "Adjusted for DRB5 share")
if (!all(want %in% m6$model)) {
  cat("\n注意：模型表裡沒有「Adjusted for DRB5 share」，C 面板改只畫 Standard。\n")
  want <- intersect(want, m6$model)
}
fo <- m6[m6$model %in% want & m6$gene %in% c(poly3, "HLA-DRA"), ]
fo$model <- factor(fo$model, levels = want,
                   labels = sub("Standard \\(~ condition\\)", "Standard", want))
fo$gene <- factor(fo$gene, levels = rev(c(poly3, "HLA-DRA")))
cat("\n巨噬估計值：Standard vs 調整 DRB5 share\n")
print(fo[, c("model", "gene", "log2FoldChange", "CI_low", "CI_high", "padj")], row.names = FALSE, digits = 3)

g5$donor <- factor(g5$donor, levels = donor_order)
pS5A <- ggplot(g5, aes(donor, DRB5_share, fill = group)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = thr5, linetype = "dashed", color = "grey35", linewidth = 0.4) +
  annotate("text", x = Inf, y = thr5, label = sprintf(" cut-off %.1f%%", thr5),
           hjust = 1.02, vjust = -0.6, size = 2.7, color = "grey35") +
  scale_fill_manual(values = col_grp, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "HLA-DRB5 share of\nDRB1 + DRB5 UMIs (%)") + theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top",
        legend.margin = margin(b = -6))

sh5 <- data.frame(donor = rep(rownames(share5), ncol(share5)),
                  lineage = rep(colnames(share5), each = nrow(share5)), v = as.numeric(share5))
sh5$donor <- factor(sh5$donor, levels = rev(donor_order))
sh5$lineage <- factor(unname(lin_label[sh5$lineage]),
                      levels = unname(lin_label[intersect(lin_fig, colnames(share5))]))
pS5B <- ggplot(sh5, aes(lineage, donor, fill = v)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(is.na(v), "", sprintf("%.0f", v))), size = 2.3) +
  scale_fill_gradient(low = "#F7F7F7", high = "#006d2c", na.value = "grey90",
                      limits = c(0, NA), name = "DRB5 %") +
  labs(x = NULL, y = NULL) + theme_pub +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())

pS5C <- ggplot(fo, aes(log2FoldChange, gene, color = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.22, orientation = "y",
                position = position_dodge(width = 0.55), linewidth = 0.45) +
  geom_point(size = 2.1, position = position_dodge(width = 0.55)) +
  scale_color_manual(values = c("Standard" = "grey20", "Adjusted for DRB5 share" = "#006d2c"), name = NULL) +
  labs(x = "log2 fold change, macrophages (95% CI)", y = NULL) + theme_pub +
  theme(axis.text.y = element_text(face = "italic"), legend.position = "top",
        legend.margin = margin(b = -6))

pS5 <- (pS5A | pS5B) / pS5C + plot_layout(heights = c(1.25, 1)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 13))
ggsave(file.path(OUT, "Figure_S5_DRB5_share.png"), pS5, width = 10.5, height = 7.6, dpi = 300, bg = "white")
ggsave(file.path(OUT, "Figure_S5_DRB5_share.pdf"), pS5, width = 10.5, height = 7.6)
cat("已存 Figure_S5_DRB5_share.png／.pdf\n")

if (exists("keep") && is.function(keep)) {
  keep("DRB5 status", sprintf("control %d/%d high, EM %d/%d high, Fisher P=%.3f; threshold %.1f%%",
       tb5["Control", "DRB5-high"], sum(tb5["Control", ]),
       tb5["Endometriosis", "DRB5-high"], sum(tb5["Endometriosis", ]), pf5, thr5))
}

cat("\n結束時間:", format(Sys.time()), "\n")
sink()
message("完成。請上傳 ", file.path(OUT, "v17d_log.txt"),
        " 與 Figure_S2_composition.png、Figure_S5_DRB5_share.png")
