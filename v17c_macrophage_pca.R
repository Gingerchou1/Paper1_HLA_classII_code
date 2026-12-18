## =============================================================================
## v17c_macrophage_pca.R
## 補齊稿件 Fig. S3 的五個數字：巨噬 pseudobulk PCA 的 PC1 變異％、
## PC1 vs 疾病、PC1 vs 平台、巨噬細胞數、pseudobulk library size。
##
## 為什麼要重做：祖先版 huang_macrophage_stresstest.R 是 6v6、用舊的
## immune_subtype 欄位，而且根本沒有「PC1 vs 疾病／平台」這兩個檢定；
## 它自己的標頭註解寫 libsize p=0.59、ncells p=0.82，與稿件的 0.73／0.95
## 不符。三個流傳在外的 PC1 值（23.3%／28.9%／30.5%）也對不起來。
## 本檔用 v17 的 lineage_v2、7v6 cohort 重算，並同時報告三種基因過濾下的
## PC1，直接把「哪個值才對」這件事釐清。
##
## 用法（重要）：在剛跑完 v17_paper1B_analysis_FIXED.R 的同一個 R session
## 裡接著執行，物件才會在記憶體：
##     source(file.choose(), encoding = "UTF-8")
## 若 v17 的 pbs 不在記憶體，本檔會用 obj 自行重建巨噬 pseudobulk。
## 約 30 秒。跑完請上傳 v17c_log.txt 與 Figure_S3_macrophage_PCA.png。
## =============================================================================

suppressPackageStartupMessages({
  library(DESeq2); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})

## ---- 主要過濾方式：決定稿件要報的 PC1 -----------------------------------------
## "detected"  = rowSums(counts >= 10) >= 3   （祖先版用的，每樣本門檻）
## "total"     = rowSums(counts) >= 10        （v17 de_mat 用的，總和門檻）
## "any"       = rowSums(counts) > 0          （不過濾）
PRIMARY_FILTER <- "detected"

## ---- 輸出位置 -----------------------------------------------------------------
if (!exists("OUT")) OUT <- file.path("SUBMISSION_7v6", "v17_outputs")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LOG3 <- file.path(OUT, "v17c_log.txt")
sink(LOG3, split = TRUE)
cat("v17c_macrophage_pca.R  開始時間:", format(Sys.time()), "\n")
cat("輸出資料夾:", OUT, "\n主要過濾方式:", PRIMARY_FILTER, "\n")

## ---- 取得巨噬 pseudobulk ------------------------------------------------------
## 優先用 v17 section 3 建好的 pbs[["Macrophage"]]；沒有就從 obj 重建。
if (exists("pbs") && is.list(pbs) && !is.null(pbs[["Macrophage"]])) {
  pbm <- pbs[["Macrophage"]]
  cat("\n使用 v17 section 3 建好的 pbs[[\"Macrophage\"]]（與 Figure 2 同源）\n")
} else {
  cat("\npbs 不在記憶體，改用 obj 重建巨噬 pseudobulk\n")
  if (!exists("obj")) stop("obj 不在記憶體。請先跑完 v17_paper1B_analysis_FIXED.R，再於同一 session 執行本檔。")
  if (!exists("pb_of")) stop("pb_of() 不在記憶體。本檔需要 v17 定義的輔助函數，請先跑 v17。")
  if (!"lineage_v2" %in% colnames(obj@meta.data)) stop("obj 沒有 lineage_v2 欄位。請先跑完 v17 的標註段落。")
  huang <- subset(obj, subset = dataset == "Huang2023" & group2 %in% c("control_eutopic", "EM_eutopic"))
  pbm <- pb_of(subset(huang, subset = lineage_v2 == "Macrophage"))
}

## condition_of：v17 section 3 會留在全域；沒有就重建
if (!exists("condition_of")) {
  if (!exists("huang")) huang <- subset(obj, subset = dataset == "Huang2023" & group2 %in% c("control_eutopic", "EM_eutopic"))
  grp_of <- tapply(as.character(huang$group2), as.character(huang$GSM), function(x) x[1])
  condition_of <- setNames(ifelse(grp_of == "EM_eutopic", "EM", "control"), names(grp_of))
}
if (!exists("huang")) {
  if (!exists("obj")) stop("需要 huang 或 obj 來數巨噬細胞數。")
  huang <- subset(obj, subset = dataset == "Huang2023" & group2 %in% c("control_eutopic", "EM_eutopic"))
}

## ---- donor 層級共變數 ---------------------------------------------------------
gsm <- colnames(pbm)
mac_cells <- table(as.character(huang$GSM)[huang$lineage_v2 == "Macrophage"])
pcmeta <- data.frame(
  GSM       = gsm,
  donor     = unname(donor_label[gsm]),
  condition = factor(unname(condition_of[gsm]), levels = c("control", "EM")),
  group     = factor(ifelse(condition_of[gsm] == "EM", "Endometriosis", "Control"),
                     levels = c("Control", "Endometriosis")),
  platform  = factor(unname(platform_map[gsm]), levels = c("NovaSeq 6000", "HiSeq 2000")),
  phase     = unname(phase_map[gsm]),
  ncells    = as.integer(mac_cells[gsm]),
  libsize   = unname(colSums(pbm)),
  stringsAsFactors = FALSE
)
pcmeta$donor <- factor(pcmeta$donor, levels = intersect(donor_order, pcmeta$donor))
cat("\n巨噬 pseudobulk：", nrow(pbm), "個基因 ×", ncol(pbm), "位 donor（",
    sum(pcmeta$condition == "control"), "control vs", sum(pcmeta$condition == "EM"), "EM ）\n")
print(pcmeta[order(pcmeta$donor), c("donor", "condition", "platform", "phase", "ncells", "libsize")], row.names = FALSE)

cat("\n平台 × 診斷交叉表（審稿人會看這個：平台與診斷是否共線）：\n")
print(addmargins(table(platform = pcmeta$platform, diagnosis = pcmeta$condition)))
cat("註：HiSeq 2000 的 3 位 donor（N5–N7）同時也是 Cell Ranger 4.0.0／Ensembl 98 的那三位，",
    "\n    平台與參考版本在本 cohort 完全共線，且全部落在 control 組。",
    "\n    因此「PC1 vs 平台」與「PC1 vs 疾病」並非獨立檢定，報告時須一併說明。\n")

## ---- PCA：三種過濾方式各算一次 ------------------------------------------------
cd <- data.frame(row.names = gsm, condition = pcmeta$condition)
dds0 <- DESeqDataSetFromMatrix(round(pbm), colData = cd, design = ~ condition)

filters <- list(
  detected = function(d) d[rowSums(counts(d) >= 10) >= 3, ],
  total    = function(d) d[rowSums(counts(d)) >= 10, ],
  any      = function(d) d[rowSums(counts(d)) > 0, ]
)
filter_note <- c(detected = "rowSums(counts >= 10) >= 3（祖先版）",
                 total    = "rowSums(counts) >= 10（v17 de_mat）",
                 any      = "rowSums(counts) > 0（不過濾）")

run_pca <- function(key) {
  d <- filters[[key]](dds0)
  v <- vst(d, blind = TRUE, nsub = min(1000, nrow(d)))
  p <- prcomp(t(assay(v)))
  ve <- 100 * p$sdev^2 / sum(p$sdev^2)
  list(key = key, ngene = nrow(d), ve = ve, x = p$x)
}
pcas <- lapply(names(filters), run_pca); names(pcas) <- names(filters)

cat("\n", strrep("-", 72), "\n## PC1 變異％對基因過濾方式的敏感度\n", strrep("-", 72), "\n", sep = "")
sens <- do.call(rbind, lapply(pcas, function(z) data.frame(
  filter = z$key, note = filter_note[z$key], genes = z$ngene,
  PC1_pct = round(z$ve[1], 1), PC2_pct = round(z$ve[2], 1))))
print(sens, row.names = FALSE)
cat("\n稿件目前寫 PC1 = 30.5%；舊圖檔分別是 23.3%（Figure_3_internal_robustness）",
    "\n與 28.9%（Figure_S6_Huang_stresstest）。以上表為準改稿件，不要反過來湊數字。\n")

## ---- 主要結果 -----------------------------------------------------------------
pr <- pcas[[PRIMARY_FILTER]]
pcmeta$PC1 <- pr$x[gsm, 1]
pcmeta$PC2 <- pr$x[gsm, 2]
ve <- round(pr$ve, 1)

wx <- function(y, g, label) {
  g <- droplevels(factor(g))
  if (nlevels(g) != 2 || any(table(g) < 1)) return(data.frame(test = label, W = NA_real_, P = NA_real_))
  t <- suppressWarnings(wilcox.test(y ~ g, exact = NULL))
  data.frame(test = label, W = unname(t$statistic), P = unname(t$p.value))
}
tests <- rbind(
  wx(pcmeta$PC1,     pcmeta$condition, "PC1 ~ diagnosis"),
  wx(pcmeta$PC1,     pcmeta$platform,  "PC1 ~ platform"),
  wx(pcmeta$ncells,  pcmeta$condition, "Macrophage cell number ~ diagnosis"),
  wx(pcmeta$libsize, pcmeta$condition, "Pseudobulk library size ~ diagnosis")
)
tests$P_rounded <- sprintf("%.3f", tests$P)

cat("\n", strrep("-", 72), "\n## 四個 Wilcoxon 檢定（雙尾，rank-sum）\n", strrep("-", 72), "\n", sep = "")
print(tests, row.names = FALSE)

cat("\n各組中位數：\n")
print(as.data.frame(pcmeta %>% group_by(group) %>%
  summarise(n = n(), PC1_med = round(median(PC1), 2),
            ncells_med = median(ncells), libsize_med = median(libsize), .groups = "drop")), row.names = FALSE)

cat("\nPC1 與技術共變數的 Spearman（PC1 是否其實是深度軸）：\n")
cat(sprintf("  PC1 vs library size  rho = %+.2f  P = %.3f\n",
            cor(pcmeta$PC1, pcmeta$libsize, method = "spearman"),
            suppressWarnings(cor.test(pcmeta$PC1, pcmeta$libsize, method = "spearman"))$p.value))
cat(sprintf("  PC1 vs cell number   rho = %+.2f  P = %.3f\n",
            cor(pcmeta$PC1, pcmeta$ncells, method = "spearman"),
            suppressWarnings(cor.test(pcmeta$PC1, pcmeta$ncells, method = "spearman"))$p.value))

## ---- 存檔 ---------------------------------------------------------------------
write.csv(pcmeta[order(pcmeta$donor), ], file.path(OUT, "macrophage_PCA_donor_values_v17c.csv"), row.names = FALSE)
write.csv(sens,  file.path(OUT, "macrophage_PCA_filter_sensitivity_v17c.csv"), row.names = FALSE)
write.csv(tests, file.path(OUT, "macrophage_PCA_tests_v17c.csv"), row.names = FALSE)
cat("\n已存 macrophage_PCA_donor_values_v17c.csv／_filter_sensitivity_／_tests_\n")

## ---- Figure S3 ----------------------------------------------------------------
lab_layer <- if (requireNamespace("ggrepel", quietly = TRUE)) {
  ggrepel::geom_text_repel(aes(label = donor), size = 2.6, show.legend = FALSE, max.overlaps = 20, seed = 11)
} else {
  geom_text(aes(label = donor), size = 2.6, vjust = -0.9, show.legend = FALSE)
}
if (!exists("col_grp"))    col_grp    <- c(Control = "#5DADE2", Endometriosis = "#E74C3C")
if (!exists("shape_plat")) shape_plat <- c("NovaSeq 6000" = 21, "HiSeq 2000" = 24)
if (!exists("theme_pub"))  theme_pub  <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        plot.title = element_blank())

pA <- ggplot(pcmeta, aes(PC1, PC2)) +
  geom_point(aes(fill = group, shape = platform), size = 2.8, color = "grey15", stroke = 0.35) +
  lab_layer +
  scale_fill_manual(values = col_grp, name = NULL) +
  scale_shape_manual(values = shape_plat, name = NULL) +
  guides(fill = guide_legend(override.aes = list(shape = 21))) +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2])) +
  theme_pub + theme(legend.position = "bottom", legend.box = "vertical",
                    legend.margin = margin(t = -4), legend.spacing.y = unit(0, "pt"))

pc1_long <- bind_rows(
  data.frame(value = pcmeta$PC1, grp = as.character(pcmeta$group),   facet = "By diagnosis"),
  data.frame(value = pcmeta$PC1, grp = as.character(pcmeta$platform), facet = "By platform")
)
## 固定 x 軸順序（free_x 會自動丟掉各面板用不到的 level）
pc1_long$grp <- factor(pc1_long$grp, levels = c(levels(pcmeta$group), levels(pcmeta$platform)))
pc1_lab <- data.frame(
  facet = c("By diagnosis", "By platform"),
  lab = sprintf("Wilcoxon P = %.3f", tests$P[match(c("PC1 ~ diagnosis", "PC1 ~ platform"), tests$test)]))
pB <- ggplot(pc1_long, aes(grp, value)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.3, width = 0.55, color = "grey30", fill = "grey80") +
  geom_point(size = 1.9, shape = 21, fill = "grey40", color = "grey15", stroke = 0.3,
             position = position_jitter(width = 0.09, height = 0, seed = 5)) +
  geom_text(data = pc1_lab, aes(x = 1.5, y = Inf, label = lab), vjust = 1.5, size = 2.7, inherit.aes = FALSE) +
  facet_wrap(~ facet, scales = "free_x") +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.22))) +
  labs(x = NULL, y = sprintf("PC1 (%.1f%%)", ve[1])) +
  theme_pub + theme(axis.text.x = element_text(angle = 15, hjust = 1))

tech_long <- bind_rows(
  data.frame(value = pcmeta$ncells,  grp = as.character(pcmeta$group), facet = "Macrophage cells per donor"),
  data.frame(value = pcmeta$libsize, grp = as.character(pcmeta$group), facet = "Pseudobulk library size (counts)")
)
tech_long$grp <- factor(tech_long$grp, levels = levels(pcmeta$group))
tech_lab <- data.frame(
  facet = c("Macrophage cells per donor", "Pseudobulk library size (counts)"),
  lab = sprintf("Wilcoxon P = %.3f", tests$P[match(c("Macrophage cell number ~ diagnosis",
                                                     "Pseudobulk library size ~ diagnosis"), tests$test)]))
pC <- ggplot(tech_long, aes(grp, value)) +
  geom_boxplot(aes(fill = grp), outlier.shape = NA, alpha = 0.3, width = 0.55, color = "grey30") +
  geom_point(aes(fill = grp), shape = 21, size = 1.9, color = "grey15", stroke = 0.3,
             position = position_jitter(width = 0.09, height = 0, seed = 6)) +
  geom_text(data = tech_lab, aes(x = 1.5, y = Inf, label = lab), vjust = 1.5, size = 2.7, inherit.aes = FALSE) +
  facet_wrap(~ facet, scales = "free_y") +
  scale_fill_manual(values = col_grp, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.22))) +
  labs(x = NULL, y = NULL) +
  theme_pub + theme(axis.text.x = element_text(angle = 15, hjust = 1))

p <- (pA | pB) / pC + plot_layout(heights = c(1.15, 1), widths = c(1, 1.1)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 13))
ggsave(file.path(OUT, "Figure_S3_macrophage_PCA.png"), p, width = 10.5, height = 7.6, dpi = 300, bg = "white")
ggsave(file.path(OUT, "Figure_S3_macrophage_PCA.pdf"), p, width = 10.5, height = 7.6)
cat("已存 Figure_S3_macrophage_PCA.png／.pdf\n")

## ---- 可直接貼進稿件的句子 -----------------------------------------------------
getP <- function(k) tests$P[match(k, tests$test)]
cat("\n", strrep("=", 72), "\n## 可貼進 Results（Fig. S3）的句子——請核對後使用\n", strrep("=", 72), "\n", sep = "")
cat(sprintf(
"Principal component analysis of the macrophage pseudobulk profiles separated donors along a first\ncomponent accounting for %.1f%% of the variance, which was not associated with diagnosis\n(Wilcoxon P = %.3f) or with sequencing platform (P = %.3f; Additional file 1: Fig. S3). Macrophage\ncell number per donor (P = %.3f) and pseudobulk library size (P = %.3f) likewise did not differ\nbetween groups. Because the three HiSeq 2000 donors were processed with the later reference build\nand all fell in the control group, platform, reference version and diagnosis are not separable in\nthis cohort; the platform test should be read with that in mind.\n",
ve[1], getP("PC1 ~ diagnosis"), getP("PC1 ~ platform"),
getP("Macrophage cell number ~ diagnosis"), getP("Pseudobulk library size ~ diagnosis")))

cat("\n對照稿件現值：PC1 30.5%、疾病 P = 0.051、平台 P = 1.00、細胞數 P = 0.95、library size P = 0.73\n")
cat(sprintf("本次結果：    PC1 %.1f%%、疾病 P = %.3f、平台 P = %.3f、細胞數 P = %.3f、library size P = %.3f\n",
            ve[1], getP("PC1 ~ diagnosis"), getP("PC1 ~ platform"),
            getP("Macrophage cell number ~ diagnosis"), getP("Pseudobulk library size ~ diagnosis")))
cat("若有差異，以本次為準修改稿件，並把本檔一起歸檔到 GitHub／Zenodo。\n")

if (exists("keep") && is.function(keep)) {
  keep("Macrophage PCA PC1 %", sprintf("%.1f", ve[1]))
  keep("Macrophage PCA PC1 ~ diagnosis", sprintf("Wilcoxon P=%.3f", getP("PC1 ~ diagnosis")))
  keep("Macrophage PCA PC1 ~ platform", sprintf("Wilcoxon P=%.3f", getP("PC1 ~ platform")))
  keep("Macrophage cell number ~ diagnosis", sprintf("Wilcoxon P=%.3f", getP("Macrophage cell number ~ diagnosis")))
  keep("Macrophage library size ~ diagnosis", sprintf("Wilcoxon P=%.3f", getP("Pseudobulk library size ~ diagnosis")))
}

writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_v17c.txt"))
cat("\n結束時間:", format(Sys.time()), "\n")
sink()
message("完成。請上傳 ", file.path(OUT, "v17c_log.txt"), " 與 Figure_S3_macrophage_PCA.png")
