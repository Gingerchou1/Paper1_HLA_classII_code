## =============================================================================
## v12_fill_values.R
## 補齊 MANUSCRIPT_v12 中以 [●] 標示的數值，並重畫需要更新的圖表。
##
## 用法：在 RStudio 開啟本檔 → 按 Source。約 5–10 分鐘，不需修改任何設定。
## 輸出：SUBMISSION_7v6/v12_outputs/
##       └ v12_fill_values_log.txt   ← 跑完後上傳這個檔（或全文貼回）即可
## 每一段獨立執行：某一段失敗只會在 log 記錄錯誤，其餘段落照跑。
## 本腳本只讀取既有物件與表格，不會覆寫 FINAL_figures / FINAL_tables 內的任何檔案。
## =============================================================================

BASE <- Sys.getenv("PAPER1_BASE", "/Users/ycchou/Documents/scRNA")
setwd(BASE)

suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr)
  library(ggplot2); library(patchwork); library(DESeq2)
})

OUT <- file.path("SUBMISSION_7v6", "v12_outputs")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LOG <- file.path(OUT, "v12_fill_values_log.txt")
sink(LOG, split = TRUE)
cat("v12_fill_values.R  開始時間:", format(Sys.time()), "\n")
cat("工作目錄:", getwd(), "\n")

FILL <- list()          # 最後彙整要填回稿件的數值
options(width = 200)

section <- function(title, expr) {
  cat("\n", strrep("=", 72), "\n## ", title, "\n", strrep("=", 72), "\n", sep = "")
  t0 <- Sys.time()
  ok <- tryCatch({ force(expr); TRUE },
                 error = function(e) { cat("!! 這一段發生錯誤:", conditionMessage(e), "\n"); FALSE })
  cat(sprintf("-- %s（%.1f 秒）\n", if (ok) "完成" else "失敗，其餘段落繼續",
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  invisible(ok)
}

find_file <- function(name, roots = c("SUBMISSION_7v6", "supplementary", "manuscript_final_7v6", ".")) {
  for (r in roots[dir.exists(roots)]) {
    hits <- list.files(r, recursive = TRUE, full.names = TRUE)
    hits <- hits[basename(hits) == name]
    if (length(hits)) return(hits[1])
  }
  NA_character_
}

## ---- Huang2023 donor 對照（GEO 驗證過的 metadata）------------------------------
donor_label <- c(GSM6605431 = "EMS1", GSM6605432 = "EMS2", GSM6605433 = "EMS3",
                 GSM6605434 = "EMS4", GSM6605435 = "EMS5", GSM6605436 = "EMS6",
                 GSM6605437 = "N1", GSM6605438 = "N2", GSM6605439 = "N3", GSM6605440 = "N4",
                 GSM7277296 = "N5", GSM7277297 = "N6", GSM7277298 = "N7")
donor_order <- c(paste0("N", 1:7), paste0("EMS", 1:6))
platform_map <- setNames(ifelse(names(donor_label) %in% c("GSM7277296", "GSM7277297", "GSM7277298"),
                                "HiSeq 2000", "NovaSeq 6000"), names(donor_label))
gpl_map <- setNames(ifelse(platform_map == "HiSeq 2000", "GPL11154", "GPL24676"), names(donor_label))
phase_map <- c(GSM6605431 = "secretory", GSM6605432 = "proliferative", GSM6605433 = "proliferative",
               GSM6605434 = "proliferative", GSM6605435 = "secretory", GSM6605436 = "secretory",
               GSM6605437 = "secretory", GSM6605438 = "secretory", GSM6605439 = "unknown",
               GSM6605440 = "proliferative", GSM7277296 = "unknown", GSM7277297 = "unknown",
               GSM7277298 = "unknown")
mhc8 <- c("HLA-DRA", "HLA-DRB1", "HLA-DQA1", "HLA-DQB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA")
mhc9_module <- c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1",
                 "CD74", "HLA-DMA", "HLA-DMB")
ifng_module <- c("STAT1", "IRF1", "GBP1", "GBP2", "GBP4", "GBP5", "CXCL9", "CXCL10", "CXCL11",
                 "TAP1", "TAP2", "PSMB8", "PSMB9", "SOCS1")
core3 <- c("HLA-DQB1", "HLA-DQA1", "HLA-DRB1")
col_grp <- c(Control = "#5DADE2", EM = "#E74C3C")

## =============================================================================
section("0. 軟體版本（填 Methods 2.2 與 2.9 的 [●]）", {
  cat(R.version.string, "\n")
  pk <- c("Seurat", "SeuratObject", "harmony", "scDblFinder", "SingleCellExperiment", "DESeq2",
          "clusterProfiler", "org.Hs.eg.db", "pwr", "GEOquery", "Matrix", "ggplot2", "dplyr", "patchwork")
  v <- sapply(pk, function(p) tryCatch(as.character(packageVersion(p)), error = function(e) "未安裝"))
  for (p in pk) cat(sprintf("  %-22s %s\n", p, v[[p]]))
  FILL$versions <- c(R = paste(R.version$major, R.version$minor, sep = "."), v)
  writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
  cat("完整 sessionInfo 已存:", file.path(OUT, "sessionInfo.txt"), "\n")
})

## =============================================================================
section("1. 載入重建物件、核對 Table 1", {
  immune <- readRDS(file.path("SUBMISSION_7v6", "objects", "paper1_immune_annotated.rds"))
  DefaultAssay(immune) <- "RNA"
  md <- immune@meta.data
  cat("免疫細胞總數:", ncol(immune), "（稿件：58,956）\n")
  tab1 <- md %>% group_by(dataset, group2) %>%
    summarise(n_samples = n_distinct(GSM), n_cells = n(), .groups = "drop")
  print(as.data.frame(tab1))
  cat("Table 1 合計:", sum(tab1$n_cells), " 樣本數:", sum(tab1$n_samples), "\n")
  cat("\n各 lineage × dataset 細胞數（確認 'most populations contained cells from all three datasets'）：\n")
  print(table(md$immune_subtype, md$dataset))
  group_of <- tapply(as.character(md$group2), md$GSM, function(x) x[1])
})

## =============================================================================
section("2. Huang2023：每位 donor × lineage 細胞數（B／plasma 是否稀疏、每組 donor 數）", {
  huang <- subset(immune, subset = dataset == "Huang2023" &
                     group2 %in% c("control_eutopic", "EM_eutopic"))
  tab <- table(donor_label[as.character(huang$GSM)], huang$immune_subtype)
  print(tab[intersect(donor_order, rownames(tab)), , drop = FALSE])
  grp <- ifelse(grepl("^EMS", rownames(tab)), "EM", "control")
  cat("\n每個 lineage 有 ≥1 個細胞的 donor 數（control / EM）：\n")
  for (ct in colnames(tab)) {
    cat(sprintf("  %-11s control %d / EM %d   （每位 donor 中位數 %d 個細胞）\n", ct,
                sum(tab[grp == "control", ct] > 0), sum(tab[grp == "EM", ct] > 0),
                as.integer(median(tab[, ct]))))
  }
})

## =============================================================================
section("3. 各 lineage 的 MHC-II 相關基因（cDC／CD8 是哪幾個；HLA 多型性檢查）", {
  f <- find_file("TableS3_all_lineage_DE_7v6_REBUILT.csv")
  if (is.na(f)) stop("找不到 TableS3_all_lineage_DE_7v6_REBUILT.csv")
  cat("讀取:", f, "\n")
  s3 <- read.csv(f, check.names = FALSE)
  summ <- s3 %>% group_by(celltype) %>%
    summarise(n_control = max(n_control), n_EM = max(n_EM), n_tested = n(),
              n_sig = sum(padj < 0.05), n_up = sum(padj < 0.05 & log2FoldChange > 0),
              n_down = sum(padj < 0.05 & log2FoldChange < 0),
              MHC2_sig = paste(gene[padj < 0.05 & gene %in% mhc8], collapse = ", "),
              .groups = "drop") %>% arrange(desc(n_sig))
  print(as.data.frame(summ), row.names = FALSE)
  wide <- s3 %>% filter(gene %in% mhc8) %>%
    mutate(val = sprintf("%.2f%s", log2FoldChange, ifelse(padj < 0.05, "*", ""))) %>%
    select(celltype, gene, val) %>%
    pivot_wider(names_from = gene, values_from = val)
  cat("\n各 lineage 的 MHC-II 基因 log2FC（* = padj < 0.05；空白 = 未檢定）：\n")
  print(as.data.frame(wide), row.names = FALSE)
  cat("判讀：若 B_cell / cDC / Monocyte 的 HLA-DQA1/DQB1/DRB1 也有接近巨噬（1.3–1.6）的上升，\n",
      "     而 HLA-DRA 較小，需在 Discussion 更明確討論 donor HLA 基因型（allelic mapping bias）。\n")
  write.csv(as.data.frame(summ), file.path(OUT, "lineage_DEG_summary.csv"), row.names = FALSE)
  write.csv(s3 %>% filter(gene %in% mhc8), file.path(OUT, "crosslineage_MHC2_genes.csv"), row.names = FALSE)
  s3_all <- s3
})

## =============================================================================
section("4. 巨噬 pseudobulk 重跑：CIITA、95% CI、library size、PCA", {
  mac <- subset(huang, subset = immune_subtype == "Macrophage")
  pb <- AggregateExpression(mac, assays = "RNA", group.by = "GSM", slot = "counts")$RNA
  pb <- as.matrix(pb)
  colnames(pb) <- sub("^g(?=GSM)", "", colnames(pb), perl = TRUE)
  if (!all(colnames(pb) %in% names(donor_label)))
    stop("pseudobulk 欄名與 GSM 對不上：", paste(colnames(pb), collapse = ", "))
  pb_all <- pb
  cd <- data.frame(row.names = colnames(pb),
                   condition = factor(ifelse(group_of[colnames(pb)] == "EM_eutopic", "EM", "control"),
                                      levels = c("control", "EM")),
                   platform = platform_map[colnames(pb)])
  cd_all <- cd
  ciita_raw <- if ("CIITA" %in% rownames(pb)) sum(pb["CIITA", ]) else NA
  dds <- DESeqDataSetFromMatrix(round(pb), colData = cd, design = ~ condition)
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("condition", "EM", "control"))
  r <- as.data.frame(res); r$gene <- rownames(r)
  dds_mac <- dds; res_mac <- r
  cat("檢定基因數:", nrow(r), "  independent filtering 門檻 baseMean =",
      round(S4Vectors::metadata(res)$filterThreshold, 2), "\n")
  cat("顯著 (padj<0.05):", sum(r$padj < 0.05, na.rm = TRUE),
      "  上調:", sum(r$padj < 0.05 & r$log2FoldChange > 0, na.rm = TRUE),
      "  下調:", sum(r$padj < 0.05 & r$log2FoldChange < 0, na.rm = TRUE), "（稿件：37）\n")
  cat("\n核對 Table S1（應為 1.31/1.5e-3、1.62/1.0e-2、1.43/3.8e-2）：\n")
  print(signif(r[core3, c("log2FoldChange", "padj")], 3))

  cat("\n--- CIITA ---\n原始 pseudobulk 計數總和:", ciita_raw, "\n")
  if ("CIITA" %in% rownames(r)) {
    print(r["CIITA", c("baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")])
    reason <- if (is.na(r["CIITA", "pvalue"])) "Cook's distance outlier（pvalue = NA）" else
      if (is.na(r["CIITA", "padj"])) "DESeq2 independent filtering（低 baseMean）" else "已有 padj（請告訴我）"
  } else reason <- "未通過 rowSums ≥ 10 的低計數過濾"
  cat("→ CIITA 未出現在 Table S1 的原因：", reason, "\n")
  FILL$CIITA <- reason

  ci <- r[intersect(mhc8, rownames(r)), c("gene", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")]
  ci$CI_low  <- ci$log2FoldChange - qnorm(0.975) * ci$lfcSE
  ci$CI_high <- ci$log2FoldChange + qnorm(0.975) * ci$lfcSE
  ci$CI_excludes_0 <- ci$CI_low > 0 | ci$CI_high < 0
  cat("\nMHC-II 基因 95% CI（Results 3.5／Figure 5A）：\n")
  print(ci, row.names = FALSE, digits = 3)
  write.csv(ci, file.path(OUT, "Huang_macrophage_MHC2_CI_rebuilt.csv"), row.names = FALSE)
  ci_huang <- ci

  lib <- data.frame(GSM = colnames(pb), donor = donor_label[colnames(pb)], condition = cd$condition,
                    library_size = colSums(pb), n_macrophages = as.integer(table(as.character(mac$GSM))[colnames(pb)]))
  print(lib[order(match(lib$donor, donor_order)), ], row.names = FALSE)
  p_lib <- wilcox.test(library_size ~ condition, data = lib)$p.value
  p_n   <- wilcox.test(n_macrophages ~ condition, data = lib)$p.value
  cat(sprintf("\nLibrary size：Wilcoxon P = %.2f   ← 填入 Results 3.2 的 [●]\n", p_lib))
  cat(sprintf("Macrophage number：Wilcoxon P = %.3f（稿件 0.95）\n", p_n))
  FILL$libsize_P <- round(p_lib, 2)

  vsd <- tryCatch(vst(dds, blind = TRUE),
                  error = function(e) varianceStabilizingTransformation(dds, blind = TRUE))
  pdat <- plotPCA(vsd, intgroup = c("condition", "platform"), returnData = TRUE)
  pv <- round(100 * attr(pdat, "percentVar"), 1)
  pdat$donor <- donor_label[rownames(pdat)]
  cat(sprintf("\nPCA（top 500 變異基因，VST）：PC1 %.1f%%、PC2 %.1f%%\n", pv[1], pv[2]))
  pca_tests <- c()
  for (pc in c("PC1", "PC2")) {
    p1 <- wilcox.test(pdat[[pc]] ~ pdat$condition)$p.value
    p2 <- wilcox.test(pdat[[pc]] ~ pdat$platform)$p.value
    cat(sprintf("  %s 與疾病：Wilcoxon P = %.3f；與定序平台：Wilcoxon P = %.3f\n", pc, p1, p2))
    pca_tests <- c(pca_tests, sprintf("%s(%.1f%%) disease P=%.3f platform P=%.3f", pc,
                                      pv[match(pc, c("PC1", "PC2"))], p1, p2))
  }
  FILL$PCA <- pca_tests
  gp <- ggplot(pdat, aes(PC1, PC2, color = condition, shape = platform, label = donor)) +
    geom_point(size = 3) + geom_text(vjust = -0.9, size = 3, show.legend = FALSE) +
    scale_color_manual(values = c(control = "#5DADE2", EM = "#E74C3C")) +
    labs(x = sprintf("PC1 (%.1f%%)", pv[1]), y = sprintf("PC2 (%.1f%%)", pv[2]),
         title = "Macrophage pseudobulk PCA, Huang2023 (rebuilt)") +
    theme_bw(base_size = 11)
  ggsave(file.path(OUT, "PCA_macrophage_pseudobulk_rebuilt.png"), gp, width = 6.5, height = 5,
         dpi = 300, bg = "white")
})

## =============================================================================
section("5. donor-level 數值複核（DQB1/DQA1/DRB1、module score、週期）", {
  pb <- pb_all; cd <- cd_all
  cpm <- log2(t(t(pb) / colSums(pb) * 1e6) + 1)
  dl <- data.frame(GSM = colnames(cpm), donor = donor_label[colnames(cpm)],
                   condition = cd$condition, phase = phase_map[colnames(cpm)],
                   t(cpm[core3, , drop = FALSE]), check.names = FALSE)
  zs <- function(genes) as.numeric(scale(colMeans(cpm[intersect(genes, rownames(cpm)), , drop = FALSE])))
  dl$MHC2_module <- zs(mhc9_module)
  dl$IFNG_module <- zs(ifng_module)
  dl <- dl[order(match(dl$donor, donor_order)), ]
  print(dl, row.names = FALSE, digits = 4)
  cat("\n全部 13 位 donor（稿件：DQB1 0.005、DQA1 0.014、DRB1 0.005；module 0.035 / 0.945）：\n")
  for (g in c(core3, "MHC2_module", "IFNG_module"))
    cat(sprintf("  %-12s control %.2f vs EM %.2f, Wilcoxon P = %.3f\n", g,
                mean(dl[[g]][dl$condition == "control"]), mean(dl[[g]][dl$condition == "EM"]),
                wilcox.test(dl[[g]] ~ dl$condition)$p.value))
  k <- dl[dl$phase != "unknown", ]
  cat("\n已知週期的 9 位 donor（稿件：DQB1 0.048、DRB1 0.024、DQA1 0.167）：\n")
  for (g in core3)
    cat(sprintf("  %-9s control %.2f vs EM %.2f, Wilcoxon P = %.3f\n", g,
                mean(k[[g]][k$condition == "control"]), mean(k[[g]][k$condition == "EM"]),
                wilcox.test(k[[g]] ~ k$condition)$p.value))
  write.csv(dl, file.path(OUT, "donor_level_MHC2_rebuilt.csv"), row.names = FALSE)
  donor_df <- dl
})

## =============================================================================
section("6. Leave-one-donor-out + Supplementary Figure S5", {
  pb <- pb_all; cd <- cd_all
  loo <- do.call(rbind, lapply(colnames(pb), function(drop) {
    keep <- setdiff(colnames(pb), drop)
    d <- DESeqDataSetFromMatrix(round(pb[, keep]), colData = cd[keep, , drop = FALSE], design = ~ condition)
    d <- d[rowSums(counts(d)) >= 10, ]
    d <- DESeq(d, quiet = TRUE)
    rr <- as.data.frame(results(d, contrast = c("condition", "EM", "control")))
    data.frame(dropped = donor_label[[drop]], gene = core3,
               log2FC = rr[core3, "log2FoldChange"], padj = rr[core3, "padj"])
  }))
  for (g in core3) {
    x <- loo[loo$gene == g, ]
    cat(sprintf("  %-9s log2FC %.2f–%.2f；padj<0.05：%d/13；最大 padj %.3g\n", g,
                min(x$log2FC), max(x$log2FC), sum(x$padj < 0.05, na.rm = TRUE), max(x$padj, na.rm = TRUE)))
  }
  write.csv(loo, file.path(OUT, "leave_one_donor_out_rebuilt.csv"), row.names = FALSE)

  dl <- donor_df
  long <- dl %>% select(donor, condition, phase, all_of(core3)) %>%
    pivot_longer(all_of(core3), names_to = "gene", values_to = "expr") %>%
    mutate(group = factor(ifelse(condition == "EM", "EM", "Control"), levels = c("Control", "EM")),
           phase = factor(phase, levels = c("proliferative", "secretory", "unknown")),
           gene = factor(gene, levels = core3))
  pA <- ggplot(long, aes(group, expr)) +
    geom_boxplot(aes(fill = group), outlier.shape = NA, alpha = 0.35, width = 0.55) +
    geom_point(aes(shape = phase), size = 2.6, position = position_jitter(width = 0.12, seed = 1)) +
    facet_wrap(~ gene, scales = "free_y") +
    scale_fill_manual(values = col_grp, guide = "none") +
    scale_shape_manual(values = c(proliferative = 17, secretory = 16, unknown = 1), name = "Cycle phase") +
    labs(x = NULL, y = "log2(CPM + 1), donor-level macrophage pseudobulk") +
    theme_bw(base_size = 11) + theme(strip.text = element_text(face = "italic"))
  full <- data.frame(gene = factor(core3, levels = core3), est = res_mac[core3, "log2FoldChange"])
  loo$gene <- factor(loo$gene, levels = core3)
  loo$dropped <- factor(loo$dropped, levels = donor_order)
  loo$sig <- ifelse(!is.na(loo$padj) & loo$padj < 0.05, "padj < 0.05", "padj ≥ 0.05")
  pB <- ggplot(loo, aes(dropped, log2FC, color = sig)) +
    geom_hline(data = full, aes(yintercept = est), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = 0, color = "grey70") +
    geom_point(size = 2.4) + facet_wrap(~ gene) +
    scale_color_manual(values = c("padj < 0.05" = "#C0392B", "padj ≥ 0.05" = "#95A5A6"), name = NULL) +
    labs(x = "Donor removed", y = "log2 fold change (EM vs control)") +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1), strip.text = element_text(face = "italic"))
  fig <- (pA / pB) + plot_annotation(tag_levels = "A")
  ggsave(file.path(OUT, "Figure_S5_robustness.png"), fig, width = 10, height = 8.5, dpi = 300, bg = "white")
  cat("已存:", file.path(OUT, "Figure_S5_robustness.png"), "\n")
})

## =============================================================================
section("7. Figure 1D（marker dot plot）與 Figure 1E（donor-level 巨噬比例）", {
  markers <- c("PTPRC", "CD3D", "CD4", "IL7R", "CD8A", "CD8B", "FOXP3", "CTLA4", "IL2RA",
               "NKG7", "GNLY", "KLRD1", "C1QA", "C1QB", "CD68", "FCN1", "S100A8", "VCAN",
               "CD1C", "FCER1A", "CLEC10A", "MS4A1", "CD79A", "MZB1", "IGHG1")
  markers <- intersect(markers, rownames(immune))
  lv <- c("CD4_T", "CD8_T", "Treg", "NK", "Macrophage", "Monocyte", "cDC", "B_cell", "Plasma")
  obj <- immune
  obj$lineage <- factor(obj$immune_subtype, levels = rev(intersect(lv, unique(obj$immune_subtype))))
  p1d <- DotPlot(obj, features = markers, group.by = "lineage") + RotatedAxis() +
    labs(x = NULL, y = NULL, title = "Canonical markers across immune populations") +
    theme(axis.text.x = element_text(face = "italic"))
  ggsave(file.path(OUT, "Figure_1D_markers.png"), p1d, width = 11, height = 4.8, dpi = 300, bg = "white")

  prop <- huang@meta.data %>% mutate(GSM = as.character(GSM)) %>% group_by(GSM) %>%
    summarise(n_immune = n(), n_mac = sum(immune_subtype == "Macrophage"), .groups = "drop") %>%
    mutate(pct = 100 * n_mac / n_immune, donor = donor_label[GSM],
           group = factor(ifelse(group_of[GSM] == "EM_eutopic", "EM", "Control"), levels = c("Control", "EM")))
  pw <- wilcox.test(pct ~ group, data = prop)$p.value
  cat(sprintf("巨噬比例 donor-level 平均：Control %.2f%% vs EM %.2f%%，Wilcoxon P = %.3f（稿件 7.30 / 3.63 / 0.073）\n",
              mean(prop$pct[prop$group == "Control"]), mean(prop$pct[prop$group == "EM"]), pw))
  p1e <- ggplot(prop, aes(group, pct)) +
    geom_boxplot(aes(fill = group), outlier.shape = NA, alpha = 0.35, width = 0.55) +
    geom_point(size = 2.4, position = position_jitter(width = 0.1, seed = 2)) +
    scale_fill_manual(values = col_grp, guide = "none") +
    labs(x = NULL, y = "Macrophages (% of immune cells)",
         title = "Donor-level macrophage proportion, Huang2023",
         subtitle = sprintf("7 control vs 6 EM donors; Wilcoxon P = %.3f", pw)) +
    theme_bw(base_size = 11)
  ggsave(file.path(OUT, "Figure_1E_macrophage_proportion.png"), p1e, width = 4.2, height = 4.5, dpi = 300, bg = "white")
  cat("已存 Figure_1D_markers.png 與 Figure_1E_macrophage_proportion.png\n")
})

## =============================================================================
section("8. 重畫 Figure 4（移除 'IFN-γ/CIITA-independent'）與 Figure S1（修正標題）", {
  de <- res_mac
  genes_show <- c("HLA-DQB1", "HLA-DQA1", "HLA-DRB1", "HLA-DPA1", "STAT1", "IRF1", "GBP1", "CXCL10", "TAP1")
  df <- de[intersect(genes_show, rownames(de)), ]
  df$category <- ifelse(df$gene %in% genes_show[1:4], "MHC class II", "IFN-\u03b3 pathway")
  df$sig <- ifelse(!is.na(df$padj) & df$padj < 0.05, "padj < 0.05", "not significant")
  df$gene <- factor(df$gene, levels = genes_show)
  pA <- ggplot(df, aes(gene, log2FoldChange, fill = category, alpha = sig)) +
    geom_col() + geom_hline(yintercept = 0, color = "grey40") +
    scale_fill_manual(values = c("MHC class II" = "#C0392B", "IFN-\u03b3 pathway" = "#7F8C8D")) +
    scale_alpha_manual(values = c("padj < 0.05" = 1, "not significant" = 0.4)) +
    labs(x = NULL, y = "log2 fold change (EM vs control)", fill = NULL, alpha = NULL,
         title = "MHC class II genes increased; canonical IFN-\u03b3 regulators not induced",
         subtitle = "Donor-level pseudobulk DESeq2, Huang2023 macrophages (7 control vs 6 EM)") +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"),
          plot.title = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(size = 9, color = "grey40"))
  expr <- GetAssayData(mac, assay = "RNA", layer = "data")
  sc <- data.frame(MHC2 = colMeans(as.matrix(expr[core3, , drop = FALSE])),
                   STAT1 = as.numeric(expr["STAT1", ]), IRF1 = as.numeric(expr["IRF1", ]),
                   CIITA = if ("CIITA" %in% rownames(expr)) as.numeric(expr["CIITA", ]) else NA)
  r1 <- cor(sc$MHC2, sc$STAT1); r2 <- cor(sc$MHC2, sc$IRF1)
  r3 <- if (all(is.na(sc$CIITA))) NA else cor(sc$MHC2, sc$CIITA)
  cat(sprintf("單細胞相關（n = %d）：STAT1 r = %.3f、IRF1 r = %.3f、CIITA r = %.3f（稿件 0.10 / 0.05 / 0.15）\n",
              nrow(sc), r1, r2, r3))
  pB <- ggplot(sc, aes(STAT1, MHC2)) +
    geom_point(size = 0.4, alpha = 0.35, color = "#34495E") +
    geom_smooth(method = "lm", formula = y ~ x, color = "#C0392B", se = TRUE) +
    labs(x = "STAT1 (log-normalized)", y = "MHC class II score (HLA-DQA1/DQB1/DRB1)",
         title = "Weak single-cell coupling of MHC class II with STAT1",
         subtitle = sprintf("Pearson r = %.2f (n = %d macrophages)", r1, nrow(sc))) +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(size = 9, color = "grey40"))
  fig4 <- (pA | pB) + plot_annotation(tag_levels = "A")
  ggsave(file.path(OUT, "Figure_4_IFNG_uncoupling_v12.png"), fig4, width = 12, height = 5, dpi = 300, bg = "white")

  s3 <- s3_all
  summ <- s3 %>% filter(padj < 0.05) %>% group_by(celltype) %>%
    summarise(total = n(), MHC2 = sum(gene %in% mhc8), other = total - MHC2, .groups = "drop") %>%
    arrange(desc(total))
  pd <- summ %>% select(celltype, MHC2, other) %>% pivot_longer(c(MHC2, other), names_to = "cat", values_to = "n")
  pd$celltype <- factor(pd$celltype, levels = summ$celltype)
  pd$cat <- factor(pd$cat, levels = c("MHC2", "other"))
  pS1 <- ggplot(pd, aes(celltype, n, fill = cat)) + geom_col(width = 0.7) +
    scale_fill_manual(values = c(MHC2 = "#C0392B", other = "#BDC3C7"),
                      labels = c("MHC class II-related", "Other DEGs")) +
    labs(x = NULL, y = "Significant DEGs (padj < 0.05)", fill = NULL,
         title = "Differentially expressed and MHC class II-related genes by lineage",
         subtitle = "Huang2023, 7 control vs 6 endometriosis donors; lineages without DEGs not shown") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(size = 8.5, color = "grey40"),
          axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(OUT, "Figure_S1_lineage_context_v12.png"), pS1, width = 9, height = 5.5, dpi = 300, bg = "white")
  cat("已存 Figure_4_IFNG_uncoupling_v12.png 與 Figure_S1_lineage_context_v12.png\n")
})

## =============================================================================
section("9. GO（重建後的上調基因 → Supplementary Table S2）", {
  if (!requireNamespace("clusterProfiler", quietly = TRUE) || !requireNamespace("org.Hs.eg.db", quietly = TRUE))
    stop("尚未安裝 clusterProfiler / org.Hs.eg.db。請先執行 BiocManager::install(c(\"clusterProfiler\",\"org.Hs.eg.db\")) 再重跑本檔")
  r <- res_mac
  up <- r$gene[!is.na(r$padj) & r$padj < 0.05 & r$log2FoldChange > 0]
  ego <- clusterProfiler::enrichGO(up, universe = rownames(dds_mac), OrgDb = org.Hs.eg.db::org.Hs.eg.db,
                                   keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH",
                                   pvalueCutoff = 0.05, qvalueCutoff = 0.2)
  go <- as.data.frame(ego)
  cat("上調基因數:", length(up), "  顯著 GO term 數:", nrow(go), "\n")
  if (nrow(go)) print(head(go[, c("Description", "GeneRatio", "BgRatio", "p.adjust", "geneID")], 15), row.names = FALSE)
  hit <- go[grepl("MHC class II|antigen processing and presentation", go$Description), ]
  cat("\nMHC-II／antigen presentation 相關 term 數:", nrow(hit), "\n")
  if (nrow(hit)) print(hit[, c("Description", "GeneRatio", "p.adjust")], row.names = FALSE)
  FILL$GO <- if (nrow(hit)) sprintf("%s (padj %.2g)", hit$Description[1], hit$p.adjust[1]) else "無 MHC-II 相關 term"
  write.csv(go, file.path(OUT, "TableS2_GO_rebuilt.csv"), row.names = FALSE)
})

## =============================================================================
section("10. 重畫 Figure 5A（Huang 改用重建值）", {
  f203 <- find_file("GSE203191_MHC2_pseudobulk.csv")
  f130 <- find_file("GSE130435_MHC2_pergene.csv")
  if (is.na(f203) || is.na(f130))
    stop("找不到 GSE203191_MHC2_pseudobulk.csv 或 GSE130435_MHC2_pergene.csv。它們可能在另一台電腦的 ",
         "C:/Users/yccho/scRNA/supplementary/；請複製到 SUBMISSION_7v6/ 任一子資料夾後重跑本檔。")
  cat("讀取:", f203, "\n      ", f130, "\n")
  g203 <- read.csv(f203); g130 <- read.csv(f130)
  hu <- ci_huang
  ciita_note <- if (!("CIITA" %in% hu$gene)) "CIITA not tested in Huang2023 (low counts)." else
    if (is.na(hu$padj[hu$gene == "CIITA"])) "CIITA in Huang2023: no adjusted P (excluded by DESeq2 low-count filtering)." else ""
  d1 <- data.frame(dataset = "Huang2023 (eutopic, rebuilt)", gene = hu$gene, est = hu$log2FoldChange,
                   lo = hu$CI_low, hi = hu$CI_high)
  d2 <- data.frame(dataset = "GSE203191 (menstrual effluent)", gene = g203$gene, est = g203$log2FoldChange,
                   lo = g203$log2FoldChange - qnorm(0.975) * g203$lfcSE,
                   hi = g203$log2FoldChange + qnorm(0.975) * g203$lfcSE)
  comb <- if ("M1+M2 combined" %in% g130$comparison) "M1+M2 combined" else unique(g130$comparison)[1]
  g130 <- g130[g130$comparison == comb, ]
  d3 <- data.frame(dataset = "GSE130435 (sorted M1/M2)", gene = g130$gene, est = g130$log2FC, lo = NA, hi = NA)
  fd <- rbind(d1, d2, d3)
  fd$dataset <- factor(fd$dataset, levels = c("Huang2023 (eutopic, rebuilt)", "GSE203191 (menstrual effluent)",
                                               "GSE130435 (sorted M1/M2)"))
  fd <- fd[fd$gene %in% mhc8, ]
  gene_lv <- rev(mhc8)                                   # 由上而下：HLA-DRA … CIITA
  fd$y <- match(fd$gene, gene_lv) + c(0.22, 0, -0.22)[as.integer(fd$dataset)]
  print(fd[order(fd$gene, fd$dataset), c("dataset", "gene", "est", "lo", "hi")], row.names = FALSE, digits = 3)
  p5 <- ggplot(fd, aes(est, y, color = dataset)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.15, orientation = "y", na.rm = TRUE) +
    geom_point(size = 2.6) +
    scale_y_continuous(breaks = seq_along(gene_lv), labels = gene_lv) +
    scale_color_manual(values = c("#B40426", "#6A8EC9", "#7DAA5B"), name = "Dataset (sample type)", drop = FALSE) +
    labs(x = "log2 fold change (endometriosis vs control)", y = NULL,
         title = "MHC class II effect size across datasets",
         caption = paste0("Huang2023 and GSE203191: pseudobulk DESeq2; bars = 95% CI.\nGSE130435: ", comb,
                          ", estimate only. ", ciita_note)) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", legend.direction = "vertical", axis.text.y = element_text(face = "italic"),
          panel.grid.minor = element_blank(), plot.caption = element_text(hjust = 0, size = 8.5))
  ggsave(file.path(OUT, "Figure_5A_forest_rebuilt.png"), p5, width = 7.5, height = 6.5, dpi = 300, bg = "white")
  cat("已存 Figure_5A_forest_rebuilt.png；請確認 Huang 的 CI 是否與 Results 3.5 的敘述一致\n")
})

## =============================================================================
section("11. 重建 Supplementary Table S5（Huang donor metadata）", {
  ts5 <- huang@meta.data %>% mutate(GSM = as.character(GSM)) %>% group_by(GSM) %>%
    summarise(Immune_cells = n(), Macrophages = sum(immune_subtype == "Macrophage"), .groups = "drop") %>%
    mutate(Donor = donor_label[GSM],
           Group = ifelse(group_of[GSM] == "EM_eutopic", "Endometriosis", "Control"),
           Instrument = platform_map[GSM], GPL = gpl_map[GSM], Cycle_phase = phase_map[GSM],
           Macrophage_pct_of_immune = round(100 * Macrophages / Immune_cells, 2)) %>%
    select(Donor, GSM, Group, Instrument, GPL, Cycle_phase, Immune_cells, Macrophages,
           Macrophage_pct_of_immune) %>%
    arrange(match(Donor, donor_order))
  print(as.data.frame(ts5), row.names = FALSE)
  cat(sprintf("\n合計：免疫細胞 %d（應 22,581）、巨噬 %d（應 1,169）；巨噬/人 %d–%d（稿件 16–308）\n",
              sum(ts5$Immune_cells), sum(ts5$Macrophages), min(ts5$Macrophages), max(ts5$Macrophages)))
  write.csv(ts5, file.path(OUT, "TableS5_Huang_donor_metadata_REBUILT.csv"), row.names = FALSE)
})

## =============================================================================
section("12. GSE203191 donor 人數核對（稿件寫 8 control vs 11 endometriosis）", {
  f <- find_file("GSE203191_MHC2_modulescore.csv")
  if (is.na(f)) stop("找不到 GSE203191_MHC2_modulescore.csv（可能在另一台電腦的 supplementary/）")
  sc <- read.csv(f)
  print(table(sc$pheno))
  FILL$GSE203191_n <- paste(names(table(sc$pheno)), table(sc$pheno), collapse = " / ")
  if ("score" %in% names(sc)) cat(sprintf("module score Wilcoxon P = %.3f\n", wilcox.test(score ~ pheno, data = sc)$p.value))
})

## =============================================================================
cat("\n", strrep("#", 72), "\n# 要填回稿件的數值摘要\n", strrep("#", 72), "\n", sep = "")
if (!is.null(FILL$versions)) {
  v <- FILL$versions
  cat(sprintf("Methods 2.9：R %s；Seurat %s；SeuratObject %s；harmony %s；scDblFinder %s；DESeq2 %s；clusterProfiler %s；pwr %s\n",
              v[["R"]], v[["Seurat"]], v[["SeuratObject"]], v[["harmony"]], v[["scDblFinder"]],
              v[["DESeq2"]], v[["clusterProfiler"]], v[["pwr"]]))
}
cat("Results 3.2 library size P：", if (is.null(FILL$libsize_P)) "（未算出）" else FILL$libsize_P, "\n")
cat("PCA：", if (is.null(FILL$PCA)) "（未算出）" else paste(FILL$PCA, collapse = "；"), "\n")
cat("CIITA 未列入 Table S1 的原因：", if (is.null(FILL$CIITA)) "（未算出）" else FILL$CIITA, "\n")
cat("GO：", if (is.null(FILL$GO)) "（未算出）" else FILL$GO, "\n")
cat("GSE203191 donor 數：", if (is.null(FILL$GSE203191_n)) "（未算出）" else FILL$GSE203191_n, "\n")
cat("\n結束時間:", format(Sys.time()), "\n輸出資料夾:", normalizePath(OUT), "\n")
sink()
message("完成。請上傳 ", normalizePath(LOG), "（或貼回全文）。")
