## =============================================================================
## v17_paper1B_analysis.R
## 方向 B（donor HLA 基因型偽裝成巨噬 MHC-II 上調）定稿分析：
##  1. 修正標註：res 0.6 cluster 18 → Neutrophil、21 → cDC（cDC1／LAMP3⁺ DC）、22 → pDC（先印出標記核對）
##  2. Figure 1（UMAP：lineage／資料集／組織，標記點圖）
##  3. Huang 各 lineage pseudobulk DE（Table S3 v2）與 Figure S1
##  4. Figure 2：常規分析看起來成立的巨噬 MHC-II 訊號（火山圖、常規穩健性、donor 層級）
##  5. Figure 3：多型性分層、跨 lineage 熱圖、donor 指紋
##  6. Figure 4：HLA-DQA2 旁系基因 reads 分配；Table S6 模型比較
##  7. Figure S6：IFN-γ；Table S5 基因型代理欄位
## 只讀取物件；輸出到 SUBMISSION_7v6/v33_outputs/（不覆寫既有檔案）。
## v1.0.2 修改（2026-12-19）：Fonseca2023 四個 GEO 標為「No endometriosis detected」的腹膜樣本，圖標籤由
##   "no visible lesion" 改為 "no endometriosis detected"（Figure 1D、Fig. S2；數值不變）。
## v33 修改（2026-12-17）：Figure 4A 縱軸與 4D 圖例、Table S6 模型名稱改用 UMI／counts 用詞（數值不變）。
## v31 修改（2026-12-16）：N3 週期依 GEO 改為 proliferative；Figure 2C 刪除「Known cycle phase」列
##   （有週期標籤的 donor 即 NovaSeq 10 位）；第 6 段加印只用 cDC 定義的 HLA-DQA2 share／status。
##
## 用法：RStudio Console 執行  source(file.choose(), encoding = "UTF-8")  再選本檔。約 10–15 分鐘。
## 跑完請上傳 v31_outputs/v31_log.txt、Figure_2_apparent_macrophage_signal.png、v31_cDC_DQA2.csv。
## =============================================================================

BASE <- Sys.getenv("PAPER1_BASE", "/Users/ycchou/Documents/scRNA")
setwd(BASE)
suppressPackageStartupMessages({
  library(Seurat); library(DESeq2)
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})
options(width = 220)
OUT <- file.path("SUBMISSION_7v6", "v33_outputs")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LOG <- file.path(OUT, "v33_log.txt")
sink(LOG, split = TRUE)
cat("v17_paper1B_analysis.R  開始時間:", format(Sys.time()), "\n")

section <- function(title, expr) {
  cat("\n", strrep("=", 72), "\n## ", title, "\n", strrep("=", 72), "\n", sep = "")
  t0 <- Sys.time()
  ok <- tryCatch({ force(expr); TRUE },
                 error = function(e) { cat("!! 這一段發生錯誤:", conditionMessage(e), "\n"); FALSE })
  cat(sprintf("-- %s（%.0f 秒）\n", if (ok) "完成" else "失敗，其餘段落繼續",
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  invisible(ok)
}
FILL <- list()
keep <- function(k, v) FILL[[k]] <<- v

## ---- 固定對照 -----------------------------------------------------------------
donor_label <- c(GSM6605431 = "EMS1", GSM6605432 = "EMS2", GSM6605433 = "EMS3",
                 GSM6605434 = "EMS4", GSM6605435 = "EMS5", GSM6605436 = "EMS6",
                 GSM6605437 = "N1", GSM6605438 = "N2", GSM6605439 = "N3", GSM6605440 = "N4",
                 GSM7277296 = "N5", GSM7277297 = "N6", GSM7277298 = "N7")
donor_order <- c(paste0("N", 1:7), paste0("EMS", 1:6))
hiseq <- c("GSM7277296", "GSM7277297", "GSM7277298")
platform_map <- setNames(ifelse(names(donor_label) %in% hiseq, "HiSeq 2000", "NovaSeq 6000"), names(donor_label))
phase_map <- c(GSM6605431 = "secretory", GSM6605432 = "proliferative", GSM6605433 = "proliferative",
               GSM6605434 = "proliferative", GSM6605435 = "secretory", GSM6605436 = "secretory",
               GSM6605437 = "secretory", GSM6605438 = "secretory", GSM6605439 = "proliferative",
               GSM6605440 = "proliferative", GSM7277296 = "unknown", GSM7277297 = "unknown",
               GSM7277298 = "unknown")
relabel_clusters <- c("18" = "Neutrophil", "21" = "cDC", "22" = "pDC")
cls2 <- c("HLA-DQA1", "HLA-DQB1", "HLA-DRB1", "HLA-DPB1", "HLA-DPA1",
          "HLA-DRA", "CD74", "HLA-DMA", "HLA-DMB")
poly_class <- setNames(c(rep("Highly\npolymorphic", 3), rep("Polymorphic\n(DP)", 2),
                         rep("Minimally\npolymorphic\nor non-HLA", 4)), cls2)
poly3 <- c("HLA-DQA1", "HLA-DQB1", "HLA-DRB1")
lowpoly <- c("HLA-DRA", "CD74", "HLA-DMA", "HLA-DMB")
mhc9 <- c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "CD74", "HLA-DMA", "HLA-DMB")
ifng <- c("STAT1", "IRF1", "GBP1", "GBP2", "GBP4", "GBP5", "CXCL9", "CXCL10", "CXCL11",
          "TAP1", "TAP2", "PSMB8", "PSMB9", "SOCS1")
lineages <- c("CD4_T", "CD8_T", "Treg", "NK", "B_cell", "Plasma", "Macrophage", "Monocyte", "Neutrophil", "cDC", "pDC")
lin_fig <- c("Macrophage", "Monocyte", "Neutrophil", "cDC", "pDC", "B_cell", "Plasma", "CD4_T", "CD8_T", "Treg", "NK")
lin_label <- c(CD4_T = "CD4+ T", CD8_T = "CD8+ T", Treg = "Treg", NK = "NK", B_cell = "B cell", Plasma = "Plasma cell",
               Macrophage = "Macrophage", Monocyte = "Monocyte", Neutrophil = "Neutrophil", cDC = "cDC", pDC = "pDC")
pal_lin <- c(CD4_T = "#008300", CD8_T = "#1baf7a", Treg = "#9bbb2e", NK = "#0b7285", B_cell = "#2a78d6",
             Plasma = "#1b3f8b", Macrophage = "#e34948", Monocyte = "#eda100", Neutrophil = "#a0522d",
             cDC = "#6250d6", pDC = "#e87ba4")
pal_ds <- c(Huang2023 = "#2a78d6", Tan2022 = "#eb6834", Fonseca2023 = "#1baf7a")
tissue_label <- c(control_eutopic = "Control\neutopic", EM_eutopic = "Endometriosis\neutopic",
                  ectopic_ovarian = "Ovarian\nlesion", ectopic_peritoneal = "Peritoneal\nlesion",
                  peritoneum_NED = "Peritoneum, no\nendometriosis detected")
col_grp <- c(Control = "#5DADE2", Endometriosis = "#E74C3C")
shape_plat <- c("NovaSeq 6000" = 21, "HiSeq 2000" = 24)
theme_pub <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        plot.title = element_blank())
theme_umap <- theme_void(base_size = 10) + theme(plot.title = element_blank(), legend.position = "none")

## ---- 共用函式 -----------------------------------------------------------------
grp_lab <- function(gsm) factor(ifelse(condition_of[gsm] == "EM", "Endometriosis", "Control"),
                                levels = c("Control", "Endometriosis"))
lcpm <- function(pb) log2(t(t(pb) / colSums(pb) * 1e6) + 1)
get_layer <- function(obj, layer = "data") {
  out <- tryCatch(GetAssayData(obj, assay = "RNA", layer = layer), error = function(e) NULL)
  if (is.null(out) || !nrow(out)) {
    obj <- JoinLayers(obj, assay = "RNA")
    out <- GetAssayData(obj, assay = "RNA", layer = layer)
  }
  out
}
pb_of <- function(obj) {
  pb <- as.matrix(AggregateExpression(obj, assays = "RNA", group.by = "GSM", slot = "counts")$RNA)
  if (ncol(pb) == 1 && is.null(colnames(pb))) colnames(pb) <- unique(as.character(obj$GSM))
  colnames(pb) <- sub("^g(?=GSM)", "", colnames(pb), perl = TRUE)
  pb
}
de_mat <- function(pb, extra = NULL, design = ~ condition) {
  cd <- data.frame(row.names = colnames(pb),
                   condition = factor(condition_of[colnames(pb)], levels = c("control", "EM")))
  if (!is.null(extra)) for (v in names(extra)) cd[[v]] <- extra[[v]][colnames(pb)]
  dds <- DESeqDataSetFromMatrix(round(pb), colData = cd, design = design)
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- DESeq(dds, quiet = TRUE)
  r <- as.data.frame(results(dds, contrast = c("condition", "EM", "control")))
  r$gene <- rownames(r)
  r
}
ci_tab <- function(r, genes) {
  x <- r[intersect(genes, rownames(r)), c("gene", "log2FoldChange", "lfcSE", "pvalue", "padj")]
  x$CI_low <- x$log2FoldChange - qnorm(0.975) * x$lfcSE
  x$CI_high <- x$log2FoldChange + qnorm(0.975) * x$lfcSE
  x
}
fmt1 <- function(r, g) {
  if (!g %in% rownames(r)) return("NA")
  x <- ci_tab(r, g)
  sprintf("%.2f [%.2f, %.2f] P=%.2g padj=%.2g", x$log2FoldChange, x$CI_low, x$CI_high, x$pvalue, x$padj)
}
sum_par <- function(pb) {
  add <- function(m, to, from) {
    if (all(c(to, from) %in% rownames(m))) { m[to, ] <- m[to, ] + m[from, ]; m <- m[rownames(m) != from, , drop = FALSE] }
    m
  }
  add(add(add(pb, "HLA-DQA1", "HLA-DQA2"), "HLA-DQB1", "HLA-DQB2"), "HLA-DRB1", "HLA-DRB5")
}
umap_df <- function(obj) {
  u <- Embeddings(obj, "umap")
  data.frame(cell = rownames(u), u1 = u[, 1], u2 = u[, 2])
}

## =============================================================================
section("1. 載入物件與修正標註（cluster 18/21/22），並核對標記", {
  obj <- readRDS(file.path("SUBMISSION_7v6", "objects", "paper1_immune_annotated.rds"))
  cl <- as.character(obj$RNA_snn_res.0.6)
  lv2 <- as.character(obj$immune_subtype)
  for (k in names(relabel_clusters)) lv2[cl == k] <- relabel_clusters[[k]]
  obj$lineage_v2 <- lv2
  ex <- get_layer(obj, "data")
  chk <- intersect(c("FCGR3B", "CMTM2", "CXCR2", "CLEC9A", "XCR1", "LAMP3", "CCR7", "LILRA4", "CLEC4C", "IL3RA",
                     "MZB1", "JCHAIN", "CD3D", "FCN1", "C1QA", "CD1C"), rownames(ex))
  for (k in names(relabel_clusters)) {
    idx <- which(cl == k)
    if (!length(idx)) { cat("cluster", k, "不存在\n"); next }
    d <- round(100 * rowMeans(as.matrix(ex[chk, idx, drop = FALSE] > 0)))
    cat(sprintf("\ncluster %s（%d 細胞；原標註 %s）→ %s；標記偵測率（%%）：\n", k, length(idx),
                paste(names(table(obj$immune_subtype[idx])), collapse = "/"), relabel_clusters[[k]]))
    print(d)
  }
  cat("\n修正後 lineage × 資料集：\n")
  print(addmargins(table(obj$lineage_v2, obj$dataset)))
  cat("\n修正後 lineage × 樣本組別：\n")
  tab <- table(lineage = obj$lineage_v2, group = paste(obj$dataset, obj$group2, sep = " | "))
  print(addmargins(tab))
  write.csv(as.data.frame.matrix(tab), file.path(OUT, "TableS7_lineage_counts_v2.csv"))
  write.csv(data.frame(cell = colnames(obj), cluster_res0.6 = cl, immune_subtype_v1 = obj$immune_subtype,
                       lineage_v2 = obj$lineage_v2), file.path(OUT, "lineage_v2_cell_labels.csv"), row.names = FALSE)
})

## =============================================================================
section("2. Figure 1：UMAP（lineage、資料集、組織）與標記點圖", {
  ud <- umap_df(obj)
  ud$lineage <- factor(obj$lineage_v2[match(ud$cell, colnames(obj))], levels = lineages)
  ud$dataset <- factor(obj$dataset[match(ud$cell, colnames(obj))], levels = names(pal_ds))
  ud$tissue <- factor(tissue_label[as.character(obj$group2[match(ud$cell, colnames(obj))])], levels = tissue_label)
  ud <- ud[sample(nrow(ud)), ]
  cen <- ud %>% group_by(lineage) %>% summarise(u1 = median(u1), u2 = median(u2), .groups = "drop")
  cen$label <- lin_label[as.character(cen$lineage)]
  pA <- ggplot(ud, aes(u1, u2, color = lineage)) + geom_point(size = 0.15, alpha = 0.7, stroke = 0) +
    scale_color_manual(values = pal_lin, labels = lin_label, name = NULL) +
    ggrepel::geom_text_repel(data = cen, aes(u1, u2, label = label), inherit.aes = FALSE, size = 3.2,
                             fontface = "bold", bg.color = "white", bg.r = 0.15, seed = 2, max.overlaps = Inf) +
    coord_fixed() + theme_umap
  small <- function(var, lev, n_col) {
    lev <- lev[lev %in% unique(as.character(ud[[var]]))]
    bg <- ud[, c("u1", "u2")]
    d <- do.call(rbind, lapply(lev, function(l) cbind(ud[ud[[var]] == l, c("u1", "u2")], panel = l)))
    d$panel <- factor(d$panel, levels = lev)
    bgl <- do.call(rbind, lapply(lev, function(l) cbind(bg, panel = l))); bgl$panel <- factor(bgl$panel, levels = lev)
    n <- table(ud[[var]])
    ggplot() + geom_point(data = bgl, aes(u1, u2), color = "grey88", size = 0.05, stroke = 0) +
      geom_point(data = d, aes(u1, u2), color = "grey15", size = 0.06, stroke = 0, alpha = 0.7) +
      facet_wrap(~ panel, ncol = n_col, labeller = as_labeller(function(x) sprintf("%s\n(n = %s)", x, format(as.numeric(n[x]), big.mark = ",", trim = TRUE)))) +
      coord_fixed() + theme_void(base_size = 9) + theme(strip.text = element_text(size = 7.5, margin = margin(b = 2)))
  }
  pB <- small("dataset", levels(ud$dataset), 3)
  pC <- small("tissue", levels(droplevels(ud$tissue)), 5)
  feats <- intersect(c("CD3D", "CD4", "CD8A", "FOXP3", "NKG7", "GNLY", "MS4A1", "CD79A", "MZB1", "JCHAIN",
                       "C1QA", "C1QB", "CD68", "FCN1", "VCAN", "CD14", "FCGR3B", "CXCR2", "CMTM2",
                       "CD1C", "CLEC9A", "LAMP3", "LILRA4", "CLEC4C", "PTPRC"), rownames(obj))
  obj$lineage_plot <- factor(unname(lin_label[as.character(obj$lineage_v2)]), levels = rev(unname(lin_label[lineages])))
  pD <- DotPlot(obj, features = feats, group.by = "lineage_plot") + RotatedAxis() +
    labs(x = NULL, y = NULL) + theme(axis.text.x = element_text(face = "italic", size = 8), axis.text.y = element_text(size = 9))
  row1 <- (pA | pD) + plot_layout(widths = c(1, 1.5))
  row2 <- (pB | pC) + plot_layout(widths = c(3, 5))
  fig1 <- (row1 / row2) + plot_layout(heights = c(1.4, 0.55)) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 13))
  ggsave(file.path(OUT, "Figure_1_landscape_v2.png"), fig1, width = 15, height = 9, dpi = 300, bg = "white")
  cat("Figure 1 版面：A = UMAP（lineage）、B = 標記點圖、C = 資料集、D = 組織／狀態\n")
  cat("已存 Figure_1_landscape_v2.png\n")
})

## =============================================================================
section("3. Huang 各 lineage pseudobulk DE（Table S3 v2）", {
  huang <- subset(obj, subset = dataset == "Huang2023" & group2 %in% c("control_eutopic", "EM_eutopic"))
  grp_of <- tapply(as.character(huang$group2), as.character(huang$GSM), function(x) x[1])
  condition_of <- setNames(ifelse(grp_of == "EM_eutopic", "EM", "control"), names(grp_of))
  ncell <- table(donor = donor_label[as.character(huang$GSM)], lineage = huang$lineage_v2)
  cat("Huang 每位 donor × lineage 細胞數：\n")
  print(ncell[intersect(donor_order, rownames(ncell)), intersect(lineages, colnames(ncell))])
  pbs <- list(); de <- list(); de_all <- list()
  for (lin in lineages) {
    n <- sum(huang$lineage_v2 == lin)
    if (n < 40) { cat(lin, "：", n, "細胞 < 40，不檢定\n"); next }
    pb <- pb_of(subset(huang, subset = lineage_v2 == lin))
    nc <- sum(condition_of[colnames(pb)] == "control"); ne <- sum(condition_of[colnames(pb)] == "EM")
    if (nc < 3 || ne < 3) { cat(lin, "：donor 數不足（", nc, "vs", ne, "）\n"); next }
    pbs[[lin]] <- pb
    r <- de_mat(pb); r$celltype <- lin; r$n_control <- nc; r$n_EM <- ne
    de_all[[lin]] <- r
    de[[lin]] <- r[!is.na(r$padj), ]
  }
  s3 <- do.call(rbind, de)
  write.csv(s3, file.path(OUT, "TableS3_lineage_DE_v2.csv"), row.names = FALSE)
  summ <- s3 %>% group_by(celltype) %>%
    summarise(cells = sum(huang$lineage_v2 == dplyr::first(celltype)), donors = paste(dplyr::first(n_control), "vs", dplyr::first(n_EM)),
              n_sig = sum(padj < 0.05), up = sum(padj < 0.05 & log2FoldChange > 0), down = sum(padj < 0.05 & log2FoldChange < 0),
              MHCII_sig = paste(gene[padj < 0.05 & gene %in% c(cls2, "CIITA")], collapse = ", "), .groups = "drop") %>%
    arrange(desc(n_sig))
  cat("\n各 lineage DEG 數（padj < 0.05）：\n"); print(as.data.frame(summ), row.names = FALSE)
  for (i in seq_len(nrow(summ))) keep(paste("DEG", summ$celltype[i]), sprintf("%d (%d up, %d down; %s cells; %s donors) MHC-II: %s",
       summ$n_sig[i], summ$up[i], summ$down[i], summ$cells[i], summ$donors[i], summ$MHCII_sig[i]))
  cat("\n各 lineage 的 MHC-II 基因 log2FC（* padj<0.05）：\n")
  wide <- s3 %>% filter(gene %in% c(cls2, "CIITA")) %>%
    mutate(val = sprintf("%.2f%s", log2FoldChange, ifelse(padj < 0.05, "*", ""))) %>%
    dplyr::select(celltype, gene, val) %>% pivot_wider(names_from = gene, values_from = val)
  print(as.data.frame(wide), row.names = FALSE)
  for (lin in names(de)) for (g in c(poly3, "HLA-DRA")) keep(paste("Lineage", lin, g), fmt1(de_all[[lin]], g))
  pS1 <- summ %>% mutate(other = n_sig - sapply(strsplit(MHCII_sig, ", "), function(x) sum(nzchar(x))),
                         mhc = n_sig - other, lineage = factor(lin_label[celltype], levels = lin_label[lin_fig])) %>%
    dplyr::select(lineage, other, mhc) %>% pivot_longer(c(other, mhc), names_to = "cat", values_to = "n") %>%
    mutate(cat = factor(cat, levels = c("other", "mhc"), labels = c("Other genes", "MHC class II-related genes")))
  p <- ggplot(pS1, aes(lineage, n, fill = cat)) + geom_col(width = 0.7) +
    scale_fill_manual(values = c("Other genes" = "grey70", "MHC class II-related genes" = "grey15"), name = NULL) +
    labs(x = NULL, y = "Genes with adjusted P < 0.05\n(endometriosis vs control)") + theme_pub +
    theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "top")
  ggsave(file.path(OUT, "Figure_S1_lineage_DEG_v2.png"), p, width = 6.5, height = 4, dpi = 300, bg = "white")
})

## =============================================================================
section("4. Figure 2：常規分析下看似成立的巨噬 MHC-II 訊號", {
  rm_ <- de_all[["Macrophage"]]
  cat(sprintf("巨噬 DEG：%d（上 %d、下 %d）\n", sum(rm_$padj < 0.05, na.rm = TRUE),
              sum(rm_$padj < 0.05 & rm_$log2FoldChange > 0, na.rm = TRUE), sum(rm_$padj < 0.05 & rm_$log2FoldChange < 0, na.rm = TRUE)))
  v <- rm_[!is.na(rm_$padj), ]
  v$cls <- ifelse(v$gene %in% c(cls2, "CIITA"), "MHC class II-related", ifelse(v$padj < 0.05, "Other, adjusted P < 0.05", "Not significant"))
  v$cls <- factor(v$cls, levels = c("Not significant", "Other, adjusted P < 0.05", "MHC class II-related"))
  v <- v[order(v$cls), ]
  lab <- v[v$gene %in% c(cls2, "CIITA"), ]
  pA <- ggplot(v, aes(log2FoldChange, -log10(pvalue))) +
    geom_point(aes(color = cls, size = cls), stroke = 0) +
    scale_color_manual(values = c("Not significant" = "grey80", "Other, adjusted P < 0.05" = "grey40", "MHC class II-related" = "#e34948"), name = NULL) +
    scale_size_manual(values = c(0.6, 1.1, 2), guide = "none") +
    ggrepel::geom_text_repel(data = lab, aes(label = gene), size = 2.8, fontface = "italic", max.overlaps = Inf,
                             min.segment.length = 0, seed = 3, segment.color = "grey60") +
    labs(x = "log2 fold change, macrophages (endometriosis vs control)", y = expression(-log[10]~italic(P))) +
    theme_pub + theme(legend.position = "bottom")
  sets <- list("All donors" = names(condition_of),
               "NovaSeq donors only" = setdiff(names(condition_of), hiseq))
  pbm <- pbs[["Macrophage"]]
  rob <- list()
  for (s in names(sets)) {
    d <- intersect(colnames(pbm), sets[[s]])
    r <- if (s == "All donors") rm_ else de_mat(pbm[, d])
    lab_s <- sprintf("%s (%d vs %d)", s, sum(condition_of[d] == "control"), sum(condition_of[d] == "EM"))
    rob[[s]] <- data.frame(analysis = lab_s, ci_tab(r, c(poly3, "HLA-DRA")))
  }
  loo <- do.call(rbind, lapply(colnames(pbm), function(d) data.frame(dropped = donor_label[[d]], ci_tab(de_mat(pbm[, setdiff(colnames(pbm), d)]), c(poly3, "HLA-DRA")))))
  write.csv(loo, file.path(OUT, "macrophage_LOO_v2.csv"), row.names = FALSE)
  lsum <- loo %>% group_by(gene) %>% summarise(lo = min(log2FoldChange), hi = max(log2FoldChange),
                                               nsig = sum(padj < 0.05, na.rm = TRUE), .groups = "drop")
  cat("\nLOO（13 次）：\n"); print(as.data.frame(lsum), row.names = FALSE, digits = 3)
  for (i in seq_len(nrow(lsum))) keep(paste("Macrophage LOO", lsum$gene[i]), sprintf("%.2f–%.2f, padj<0.05 in %d/13", lsum$lo[i], lsum$hi[i], lsum$nsig[i]))
  rb <- do.call(rbind, rob)
  cat("\n常規穩健性：\n"); print(rb, row.names = FALSE, digits = 3)
  rb$analysis <- factor(rb$analysis, levels = rev(unique(rb$analysis)))
  lsum2 <- lsum %>% mutate(analysis = "Leave-one-donor-out (13 runs)")
  rb$gene <- factor(rb$gene, levels = c(poly3, "HLA-DRA")); lsum2$gene <- factor(lsum2$gene, levels = c(poly3, "HLA-DRA"))
  lv <- c("Leave-one-donor-out (13 runs)", levels(rb$analysis))
  rb$analysis <- factor(as.character(rb$analysis), levels = lv); lsum2$analysis <- factor(lsum2$analysis, levels = lv)
  pB <- ggplot() + geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(data = rb, aes(y = analysis, xmin = CI_low, xmax = CI_high), width = 0.25, orientation = "y", color = "grey35") +
    geom_point(data = rb, aes(y = analysis, x = log2FoldChange, shape = padj < 0.05), size = 2.2, fill = "grey10") +
    geom_segment(data = lsum2, aes(y = analysis, yend = analysis, x = lo, xend = hi), linewidth = 1.6, color = "grey30") +
    geom_text(data = lsum2, aes(y = analysis, x = hi, label = sprintf("  %d/13", nsig)), hjust = 0, size = 2.6) +
    facet_wrap(~ gene, nrow = 1) + scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "Adjusted P < 0.05", `FALSE` = "Adjusted P ≥ 0.05"), name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.25))) +
    labs(x = "log2 fold change, macrophages (95% CI)", y = NULL) +
    theme_pub + theme(strip.text = element_text(face = "italic"), legend.position = "bottom")
  cm <- lcpm(pbm)
  dd <- data.frame(GSM = colnames(cm), group = grp_lab(colnames(cm)), platform = factor(platform_map[colnames(cm)], levels = names(shape_plat)))
  dd <- do.call(rbind, lapply(poly3, function(g) cbind(dd, gene = g, value = as.numeric(cm[g, dd$GSM]))))
  pv <- dd %>% group_by(gene) %>% summarise(P = wilcox.test(value ~ group)$p.value, .groups = "drop") %>% mutate(lab = sprintf("P = %.3f", P))
  for (i in seq_len(nrow(pv))) keep(paste("Macrophage donor-level", pv$gene[i]), sprintf("Wilcoxon P=%.3f", pv$P[i]))
  pC <- ggplot(dd, aes(group, value)) +
    geom_boxplot(aes(fill = group), outlier.shape = NA, alpha = 0.3, width = 0.55, color = "grey30") +
    geom_point(aes(fill = group, shape = platform), size = 2.1, color = "grey15", stroke = 0.3,
               position = position_jitter(width = 0.1, height = 0, seed = 7)) +
    geom_text(data = pv, aes(x = 1.5, y = Inf, label = lab), vjust = 1.4, size = 2.8) +
    facet_wrap(~ gene, scales = "free_y") + scale_fill_manual(values = col_grp, guide = "none") +
    scale_shape_manual(values = shape_plat, name = NULL) + scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    labs(x = NULL, y = "Macrophage pseudobulk, log2(CPM + 1)") + theme_pub +
    theme(strip.text = element_text(face = "italic"), legend.position = "bottom", axis.text.x = element_text(angle = 15, hjust = 1))
  fig2 <- (pA | pC) / pB + plot_layout(heights = c(1.15, 1)) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 13))
  ggsave(file.path(OUT, "Figure_2_apparent_macrophage_signal.png"), fig2, width = 11.5, height = 9, dpi = 300, bg = "white")
  cat("已存 Figure_2_apparent_macrophage_signal.png\n")
})

## =============================================================================
section("5. Figure 3：多型性分層、跨 lineage 熱圖、donor 指紋", {
  f3a <- ci_tab(de_all[["Macrophage"]], cls2)
  f3a$class <- factor(poly_class[f3a$gene], levels = unique(poly_class))
  f3a$gene <- factor(f3a$gene, levels = rev(cls2))
  pA <- ggplot(f3a, aes(log2FoldChange, gene)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.25, orientation = "y", color = "grey35") +
    geom_point(size = 2.3, color = "grey10") + facet_grid(class ~ ., scales = "free_y", space = "free_y") +
    labs(x = "log2 fold change in macrophages\n(95% CI)", y = NULL) +
    theme_pub + theme(axis.text.y = element_text(face = "italic"), strip.text.y = element_text(angle = 0, size = 7.5))
  hm <- expand.grid(gene = cls2, celltype = names(de), stringsAsFactors = FALSE) %>%
    left_join(s3[, c("gene", "celltype", "log2FoldChange", "padj")], by = c("gene", "celltype"))
  hm$lab <- ifelse(is.na(hm$log2FoldChange), "", sub("^-0\\.0", "0.0", sprintf("%.1f%s", round(hm$log2FoldChange, 1) + 0, ifelse(!is.na(hm$padj) & hm$padj < 0.05, "*", ""))))
  hm$gene <- factor(hm$gene, levels = rev(cls2))
  hm$celltype <- factor(lin_label[hm$celltype], levels = lin_label[intersect(lin_fig, names(de))])
  lim <- max(abs(hm$log2FoldChange), na.rm = TRUE)
  pB <- ggplot(hm, aes(celltype, gene, fill = log2FoldChange)) + geom_tile(color = "white", linewidth = 0.6) +
    geom_text(aes(label = lab), size = 2.5) +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-lim, lim),
                         na.value = "grey88", name = "log2FC") +
    labs(x = NULL, y = NULL) + theme_pub +
    theme(axis.text.y = element_text(face = "italic"), axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
  offs <- list()
  for (lin in names(pbs)) {
    cp <- lcpm(pbs[[lin]])
    for (g in poly3) if (all(c(g, "HLA-DRA") %in% rownames(cp)))
      offs[[length(offs) + 1]] <- data.frame(lineage = lin, gene = g, GSM = colnames(cp), d = as.numeric(cp[g, ] - cp["HLA-DRA", ]))
  }
  offs <- do.call(rbind, offs); offs$group <- grp_lab(offs$GSM)
  write.csv(offs, file.path(OUT, "donor_offsets_vs_DRA_v2.csv"), row.names = FALSE)
  rho_tab <- function(keep_d) {
    out <- list()
    for (g in poly3) for (lin in setdiff(names(pbs), "Macrophage")) {
      a <- offs[offs$lineage == "Macrophage" & offs$gene == g & offs$GSM %in% keep_d, ]
      b <- offs[offs$lineage == lin & offs$gene == g & offs$GSM %in% keep_d, ]
      cmn <- intersect(a$GSM, b$GSM); if (length(cmn) < 5) next
      ct <- suppressWarnings(cor.test(a$d[match(cmn, a$GSM)], b$d[match(cmn, b$GSM)], method = "spearman"))
      out[[length(out) + 1]] <- data.frame(gene = g, lineage = lin, n = length(cmn), rho = unname(ct$estimate), P = ct$p.value)
    }
    do.call(rbind, out)
  }
  rho_all <- rho_tab(names(condition_of)); rho_nova <- rho_tab(setdiff(names(condition_of), hiseq))
  cat("巨噬與其他 lineage 的（基因 − HLA-DRA）偏移量 Spearman ρ（全部 donor）：\n"); print(rho_all, row.names = FALSE, digits = 2)
  cat("\n只用 NovaSeq donor：\n"); print(rho_nova, row.names = FALSE, digits = 2)
  write.csv(rbind(cbind(donors = "all", rho_all), cbind(donors = "NovaSeq", rho_nova)), file.path(OUT, "fingerprint_rho_v2.csv"), row.names = FALSE)
  for (i in seq_len(nrow(rho_all))) keep(paste("rho", rho_all$gene[i], rho_all$lineage[i]),
                                         sprintf("%.2f (n=%d, P=%.2g); NovaSeq %s", rho_all$rho[i], rho_all$n[i], rho_all$P[i],
                                                 with(rho_nova[rho_nova$gene == rho_all$gene[i] & rho_nova$lineage == rho_all$lineage[i], ], if (length(rho)) sprintf("%.2f", rho) else "NA")))
  diffs <- offs %>% group_by(lineage, gene) %>%
    summarise(EM_minus_control = mean(d[group == "Endometriosis"]) - mean(d[group == "Control"]), .groups = "drop")
  cat("\n（基因 − HLA-DRA）偏移量 EM − control：\n"); print(as.data.frame(diffs %>% pivot_wider(names_from = gene, values_from = EM_minus_control)), row.names = FALSE, digits = 2)
  rh <- rho_all; rh$lineage <- factor(lin_label[rh$lineage], levels = lin_label[intersect(lin_fig, unique(rh$lineage))])
  rh$gene <- factor(rh$gene, levels = rev(poly3))
  pC <- ggplot(rh, aes(lineage, gene, fill = rho)) + geom_tile(color = "white", linewidth = 0.6) +
    geom_text(aes(label = sprintf("%.2f", rho)), size = 2.6) +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-1, 1), name = "Spearman\nρ") +
    labs(x = "Lineage compared with macrophages", y = NULL) + theme_pub +
    theme(axis.text.y = element_text(face = "italic"), axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
  ex2 <- function(ref, g) {
    a <- offs[offs$lineage == "Macrophage" & offs$gene == g, ]; b <- offs[offs$lineage == ref & offs$gene == g, ]
    cmn <- intersect(a$GSM, b$GSM)
    data.frame(gene = g, ref = lin_label[ref], GSM = cmn, x = a$d[match(cmn, a$GSM)], y = b$d[match(cmn, b$GSM)])
  }
  sc <- rbind(ex2(if ("CD4_T" %in% names(pbs)) "CD4_T" else names(pbs)[2], "HLA-DRB1"), ex2(if ("cDC" %in% names(pbs)) "cDC" else names(pbs)[2], "HLA-DQB1"))
  sc$facet <- paste0(sc$gene, ": macrophage vs ", sc$ref)
  sc$group <- grp_lab(sc$GSM); sc$platform <- factor(platform_map[sc$GSM], levels = names(shape_plat))
  rl <- sc %>% group_by(facet) %>% summarise(lab = sprintf("ρ = %.2f", cor(x, y, method = "spearman")), .groups = "drop")
  pD <- ggplot(sc, aes(x, y)) + geom_point(aes(fill = group, shape = platform), size = 2.4, color = "grey15", stroke = 0.35) +
    geom_text(data = rl, aes(x = -Inf, y = Inf, label = lab), hjust = -0.15, vjust = 1.5, size = 3) +
    facet_wrap(~ facet, scales = "free") + scale_fill_manual(values = col_grp, name = NULL) +
    scale_shape_manual(values = shape_plat, name = NULL) + guides(fill = guide_legend(override.aes = list(shape = 21))) +
    labs(x = "Macrophages: gene − HLA-DRA, log2(CPM + 1)", y = "Comparison lineage: gene − HLA-DRA") +
    theme_pub + theme(legend.position = "bottom")
  fig3 <- (pA | pB) / (pC | pD) + plot_layout(widths = c(1, 1.6), heights = c(1, 1)) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 13))
  ggsave(file.path(OUT, "Figure_3_genotype_diagnostics.png"), fig3, width = 13, height = 10, dpi = 300, bg = "white")
  cat("已存 Figure_3_genotype_diagnostics.png\n")
})

## =============================================================================
section("6. Figure 4：HLA-DQA2 旁系基因 reads 分配；Table S6 模型比較", {
  share <- sapply(names(pbs), function(lin) {
    pb <- pbs[[lin]]; s <- setNames(rep(NA_real_, length(donor_label)), names(donor_label))
    if (!all(c("HLA-DQA1", "HLA-DQA2") %in% rownames(pb))) return(s)
    tot <- pb["HLA-DQA1", ] + pb["HLA-DQA2", ]
    s[colnames(pb)] <- ifelse(tot >= 20, 100 * pb["HLA-DQA2", ] / tot, NA); s
  })
  rownames(share) <- donor_label[rownames(share)]; share <- share[donor_order, , drop = FALSE]
  cat("DQA2 占（DQA1 + DQA2）reads（%），donor × lineage：\n"); print(round(share, 1))
  write.csv(share, file.path(OUT, "DQA2_share_donor_lineage_v2.csv"))
  apc <- intersect(c("Macrophage", "Monocyte", "cDC", "B_cell"), names(pbs))
  all_gsm <- names(condition_of)
  pool <- matrix(0, nrow(pbs[[apc[1]]]), length(all_gsm), dimnames = list(rownames(pbs[[apc[1]]]), all_gsm))
  for (l in apc) { m <- pbs[[l]]; pool[, colnames(m)] <- pool[, colnames(m)] + m[rownames(pool), , drop = FALSE] }
  gp <- data.frame(GSM = all_gsm, donor = donor_label[all_gsm], group = grp_lab(all_gsm),
                   platform = platform_map[all_gsm], phase = phase_map[all_gsm],
                   DQA2_share = 100 * pool["HLA-DQA2", all_gsm] / (pool["HLA-DQA1", all_gsm] + pool["HLA-DQA2", all_gsm]),
                   DRB5_share = if ("HLA-DRB5" %in% rownames(pool)) 100 * pool["HLA-DRB5", all_gsm] / (pool["HLA-DRB1", all_gsm] + pool["HLA-DRB5", all_gsm]) else NA)
  s <- sort(gp$DQA2_share); k <- which.max(diff(s)); thr <- (s[k] + s[k + 1]) / 2
  gp$DQA2_status <- factor(ifelse(gp$DQA2_share > thr, "DQA2-high", "DQA2-low"), levels = c("DQA2-low", "DQA2-high"))
  cm <- lcpm(pbs[["Macrophage"]]); cs <- lcpm(sum_par(pbs[["Macrophage"]]))
  gp$mac_DQA1_offset <- as.numeric(cm["HLA-DQA1", gp$GSM] - cm["HLA-DRA", gp$GSM])
  gp$mac_DQA1sum_offset <- as.numeric(cs["HLA-DQA1", gp$GSM] - cs["HLA-DRA", gp$GSM])
  gp <- gp[order(match(gp$donor, donor_order)), ]
  print(gp[, -1], row.names = FALSE, digits = 3)
  write.csv(gp, file.path(OUT, "TableS5_genotype_proxies.csv"), row.names = FALSE)
  tb <- table(gp$group, gp$DQA2_status); pf <- fisher.test(tb)$p.value
  ct <- suppressWarnings(cor.test(gp$DQA2_share, gp$mac_DQA1_offset, method = "spearman"))
  cat(sprintf("\n切點 %.1f%%；DQA2-high：control %d/%d、EM %d/%d；Fisher P = %.4f；DQA2 比例 vs 巨噬 DQA1 偏移 ρ = %.2f（P = %.2g）\n",
              thr, tb["Control", "DQA2-high"], sum(tb["Control", ]), tb["Endometriosis", "DQA2-high"], sum(tb["Endometriosis", ]), pf, ct$estimate, ct$p.value))
  keep("DQA2 status", sprintf("control %d/%d high, EM %d/%d high, Fisher P=%.4f; threshold %.1f%%", tb["Control", "DQA2-high"], sum(tb["Control", ]),
       tb["Endometriosis", "DQA2-high"], sum(tb["Endometriosis", ]), pf, thr))
  keep("DQA2 share ~ macrophage DQA1 offset", sprintf("rho %.2f, P=%.2g", ct$estimate, ct$p.value))
  keep("DQA2 share range", sprintf("high %.1f–%.1f%%, low %.1f–%.1f%%", min(gp$DQA2_share[gp$DQA2_status == "DQA2-high"]), max(gp$DQA2_share[gp$DQA2_status == "DQA2-high"]),
       min(gp$DQA2_share[gp$DQA2_status == "DQA2-low"]), max(gp$DQA2_share[gp$DQA2_status == "DQA2-low"])))

  ## ---- v31：只用 cDC 定義 HLA-DQA2 share／status（不含巨噬 reads）----
  gp$cDC_DQA2_share <- as.numeric(share[gp$donor, "cDC"])
  sc <- sort(gp$cDC_DQA2_share); kc <- which.max(diff(sc)); thr_c <- (sc[kc] + sc[kc + 1]) / 2
  gp$cDC_DQA2_status <- ifelse(gp$cDC_DQA2_share > thr_c, "DQA2-high", "DQA2-low")
  cat(sprintf("\n[v31] cDC 切點 %.1f%%；與 pooled status 一致 %d/%d\n", thr_c,
              sum(gp$cDC_DQA2_status == as.character(gp$DQA2_status), na.rm = TRUE), nrow(gp)))
  cat("[v31] cDC DQA2 share（%）：", paste(sprintf("%s %.1f", gp$donor, gp$cDC_DQA2_share), collapse = "; "), "\n")
  ctc <- suppressWarnings(cor.test(gp$cDC_DQA2_share, gp$mac_DQA1_offset, method = "spearman"))
  cat(sprintf("[v31] cDC DQA2 share vs 巨噬 DQA1 offset：rho = %.2f（P = %.2g）\n", ctc$estimate, ctc$p.value))
  for (g in c("Control", "Endometriosis")) {
    i <- gp$group == g
    cg <- suppressWarnings(cor.test(gp$cDC_DQA2_share[i], gp$mac_DQA1_offset[i], method = "spearman"))
    cat(sprintf("[v31]   %s：rho = %.2f（P = %.2g，n = %d）\n", g, cg$estimate, cg$p.value, sum(i)))
  }
  write.csv(gp, file.path(OUT, "v31_cDC_DQA2.csv"), row.names = FALSE)

  offs2 <- list()
  for (lin in names(pbs)) {
    pb <- pbs[[lin]]; c0 <- lcpm(pb); c1 <- lcpm(sum_par(pb)); gl <- grp_lab(colnames(pb))
    for (g in poly3) if (all(c(g, "HLA-DRA") %in% rownames(c0))) {
      d0 <- c0[g, ] - c0["HLA-DRA", ]; d1 <- c1[g, ] - c1["HLA-DRA", ]
      offs2[[length(offs2) + 1]] <- data.frame(lineage = lin, gene = g,
        original = mean(d0[gl == "Endometriosis"]) - mean(d0[gl == "Control"]),
        paralog_summed = mean(d1[gl == "Endometriosis"]) - mean(d1[gl == "Control"]))
    }
  }
  offs2 <- do.call(rbind, offs2)
  cat("\n（基因 − HLA-DRA）EM − control：原始 vs 旁系 reads 加回\n"); print(offs2, row.names = FALSE, digits = 2)
  write.csv(offs2, file.path(OUT, "paralog_summed_offsets_v2.csv"), row.names = FALSE)

  pbm <- pbs[["Macrophage"]]
  ex <- list(dqa2 = setNames(as.numeric(scale(gp$DQA2_share)), gp$GSM), st = setNames(gp$DQA2_status, gp$GSM),
             drb5 = setNames(as.numeric(scale(gp$DRB5_share)), gp$GSM))
  mods <- list("Standard (~ condition)" = list(pbm, NULL, ~ condition),
               "Paralog counts added back" = list(sum_par(pbm), NULL, ~ condition),
               "Adjusted for DQA2 share" = list(pbm, ex, ~ dqa2 + condition),
               "Adjusted for DQA2-high/low" = list(pbm, ex, ~ st + condition),
               "Paralog counts added back + DQA2-high/low" = list(sum_par(pbm), ex, ~ st + condition))
  if (all(is.finite(ex$drb5))) mods[["Adjusted for DRB5 share"]] <- list(pbm, ex, ~ drb5 + condition)
  s6 <- do.call(rbind, lapply(names(mods), function(m) data.frame(model = m, ci_tab(de_mat(mods[[m]][[1]], mods[[m]][[2]], mods[[m]][[3]]), c(poly3, "HLA-DRA")))))
  cat("\n巨噬 EM vs control：模型比較（Table S6）\n"); print(s6, row.names = FALSE, digits = 3)
  write.csv(s6, file.path(OUT, "TableS6_macrophage_genotype_models.csv"), row.names = FALSE)
  for (m in unique(s6$model)) for (g in poly3) keep(paste("Model", m, g), with(s6[s6$model == m & s6$gene == g, ], sprintf("%.2f [%.2f, %.2f] padj=%.2g", log2FoldChange, CI_low, CI_high, padj)))

  gp$donor <- factor(gp$donor, levels = donor_order)
  pA <- ggplot(gp, aes(donor, DQA2_share, fill = group)) + geom_col(width = 0.7) +
    scale_fill_manual(values = col_grp, name = NULL) + labs(x = NULL, y = "HLA-DQA2 share of\nDQA1 + DQA2 UMIs (%)") +
    theme_pub + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
  shl <- data.frame(donor = rep(rownames(share), ncol(share)), lineage = rep(colnames(share), each = nrow(share)), v = as.numeric(share))
  shl$donor <- factor(shl$donor, levels = rev(donor_order)); shl$lineage <- factor(lin_label[shl$lineage], levels = lin_label[intersect(lin_fig, colnames(share))])
  pB <- ggplot(shl, aes(lineage, donor, fill = v)) + geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = ifelse(is.na(v), "", sprintf("%.0f", v))), size = 2.3) +
    scale_fill_gradient(low = "#F7F7F7", high = "#54278F", na.value = "grey90", limits = c(0, NA), name = "DQA2 %") +
    labs(x = NULL, y = NULL) + theme_pub + theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
  gp$platform <- factor(gp$platform, levels = names(shape_plat))
  pC <- ggplot(gp, aes(DQA2_share, mac_DQA1_offset)) +
    geom_point(aes(fill = group, shape = platform), size = 2.6, color = "grey15", stroke = 0.35) +
    ggrepel::geom_text_repel(aes(label = donor), size = 2.4, color = "grey30", seed = 4, min.segment.length = 0) +
    annotate("text", x = Inf, y = Inf, label = sprintf("Spearman ρ = %.2f", ct$estimate), hjust = 1.1, vjust = 1.5, size = 3) +
    scale_fill_manual(values = col_grp, guide = "none") + scale_shape_manual(values = shape_plat, name = NULL) +
    labs(x = "HLA-DQA2 share (%)", y = "Macrophages: HLA-DQA1 − HLA-DRA,\nlog2(CPM + 1)") + theme_pub + theme(legend.position = "bottom")
  ol <- offs2 %>% pivot_longer(c(original, paralog_summed), names_to = "count", values_to = "diff") %>%
    mutate(count = factor(count, levels = c("original", "paralog_summed"), labels = c("Reference counts", "Paralog counts added back")),
           lineage = factor(lin_label[lineage], levels = rev(lin_label[intersect(lin_fig, unique(lineage))])))
  pD <- ggplot(ol, aes(diff, lineage, shape = count)) + geom_vline(xintercept = 0, color = "grey60", linetype = "dashed") +
    geom_line(aes(group = lineage), color = "grey70") + geom_point(size = 2.1, color = "grey10") +
    facet_wrap(~ gene, nrow = 1) + scale_shape_manual(values = c(1, 16), name = NULL) +
    labs(x = "Endometriosis − control difference in (gene − HLA-DRA), log2", y = NULL) +
    theme_pub + theme(strip.text = element_text(face = "italic"), legend.position = "bottom")
  fig4 <- ((pA | pB) + plot_layout(widths = c(1, 1.2))) / ((pC | pD) + plot_layout(widths = c(1, 1.9))) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 13))
  ggsave(file.path(OUT, "Figure_4_DQA2_paralog.png"), fig4, width = 13, height = 9.5, dpi = 300, bg = "white")
  cat("已存 Figure_4_DQA2_paralog.png\n")
})

## =============================================================================
section("7. Figure S6：IFN-γ（巨噬）", {
  cm <- lcpm(pbs[["Macrophage"]]); gl <- grp_lab(colnames(cm))
  mods <- list("MHC class II (9 genes)" = mhc9, "Minimally polymorphic MHC class II (4 genes)" = lowpoly, "Canonical IFN-γ response (14 genes)" = ifng)
  md <- do.call(rbind, lapply(names(mods), function(m) {
    g <- intersect(mods[[m]], rownames(cm)); sc <- as.numeric(scale(colMeans(cm[g, , drop = FALSE])))
    data.frame(module = m, GSM = colnames(cm), group = gl, score = sc, P = wilcox.test(sc ~ gl)$p.value)
  }))
  md$module <- factor(md$module, levels = names(mods))
  pv <- unique(md[, c("module", "P")]); pv$lab <- sprintf("P = %.3f", pv$P)
  for (i in seq_len(nrow(pv))) keep(paste("Macrophage module", pv$module[i]), sprintf("Wilcoxon P=%.3f", pv$P[i]))
  pA <- ggplot(md, aes(group, score)) +
    geom_boxplot(aes(fill = group), outlier.shape = NA, alpha = 0.3, width = 0.55, color = "grey30") +
    geom_point(aes(fill = group), shape = 21, size = 2, color = "grey15", stroke = 0.3, position = position_jitter(width = 0.1, height = 0, seed = 8)) +
    geom_text(data = pv, aes(x = 1.5, y = Inf, label = lab), vjust = 1.4, size = 2.8) +
    facet_wrap(~ module, labeller = label_wrap_gen(24)) + scale_fill_manual(values = col_grp, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) + labs(x = NULL, y = "Donor-level module score (z)") +
    theme_pub + theme(axis.text.x = element_text(angle = 15, hjust = 1))
  ig <- ci_tab(de_all[["Macrophage"]], ifng); ig$gene <- factor(ig$gene, levels = rev(ifng))
  pB <- ggplot(ig, aes(log2FoldChange, gene)) + geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.25, orientation = "y", color = "grey45") +
    geom_point(size = 2.1, color = "grey10") + labs(x = "log2 fold change, macrophages (95% CI)", y = NULL) +
    theme_pub + theme(axis.text.y = element_text(face = "italic"))
  p <- (pA | pB) + plot_layout(widths = c(1.6, 1)) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 13))
  ggsave(file.path(OUT, "Figure_S6_IFNG_macrophage.png"), p, width = 11, height = 4.6, dpi = 300, bg = "white")
  cat("已存 Figure_S6_IFNG_macrophage.png\n")
})

## =============================================================================
cat("\n", strrep("=", 72), "\n## 重點數字摘要\n", strrep("=", 72), "\n", sep = "")
for (k in names(FILL)) cat(sprintf("%-70s %s\n", k, paste(FILL[[k]], collapse = " | ")))
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_v17.txt"))
cat("\n結束時間:", format(Sys.time()), "\n輸出資料夾:", normalizePath(OUT), "\n")
sink()
message("完成。請上傳 ", normalizePath(LOG), " 與同資料夾的 png 圖檔")
