## =============================================================================
## v17f_assembly.R  （2026-11-01）
## 五項組裝工作，每段獨立 tryCatch，一段失敗不影響其他段：
##   1. Figure 5  — 5A（forest）+ 5B（偵測率）合成單一檔案
##   2. Table S8  — 由 v12_outputs/TableS2_GO_rebuilt.csv 改名並核對
##   3. Table S7  — 由 TableS3_lineage_DE_v2.csv 取巨噬
##   4. QC 查核   — Fig. S1 的 percent.mt 是過濾前還是過濾後
##   5. Figure 1B — 補 PROK2 與 IL3RA（先確認基因在不在物件裡）
##
## 用法：在跑完 v17 的同一個 R session 裡執行
##     source(file.choose(), encoding = "UTF-8")
## 第 1、5 段需要 obj／de_all 在記憶體；第 2、3、4 段不需要。
##
## 註：本檔所有 dplyr 動詞都加命名空間——matrixStats::count 與 S4Vectors::first
##     會依載入順序遮蔽 dplyr，本專案已被咬過兩次。
## =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})

BASE <- Sys.getenv("PAPER1_BASE", getwd())
if (!exists("OUT")) OUT <- file.path("SUBMISSION_7v6", "v17_outputs")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LOG6 <- file.path(OUT, "v17f_log.txt")
while (sink.number() > 0) sink()          # 清掉前次失敗殘留的巢狀 sink
sink(LOG6, split = TRUE)
cat("v17f_assembly.R 開始時間:", format(Sys.time()), "\n")
cat("BASE:", normalizePath(BASE, mustWork = FALSE), "\n輸出資料夾:", OUT, "\n")

sect <- function(title, expr) {
  cat("\n", strrep("=", 72), "\n## ", title, "\n", strrep("=", 72), "\n", sep = "")
  ok <- tryCatch({ force(expr); TRUE },
                 error = function(e) { cat("!! 這一段發生錯誤:", conditionMessage(e), "\n"); FALSE })
  cat(sprintf("-- %s\n", if (ok) "完成" else "失敗，其餘段落繼續"))
  invisible(ok)
}
find_file <- function(fn) {
  h <- list.files(BASE, pattern = paste0("^", gsub("\\.", "\\\\.", fn), "$"),
                  recursive = TRUE, full.names = TRUE)
  if (!length(h)) NA_character_ else h[order(nchar(h))][1]
}
pick <- function(df, cands) { h <- intersect(cands, names(df)); if (length(h)) h[1] else NA_character_ }
theme_f <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        plot.title = element_blank())

CLS2 <- c("HLA-DRA", "HLA-DRB1", "HLA-DQA1", "HLA-DQB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA")
MYE  <- c("CD14", "FCN1", "S100A8", "S100A9", "LYZ", "IL1B", "CXCL8", "TNF", "CD68", "C1QA")

## =============================================================================
sect("1. Figure 5：forest（5A）+ 偵測率（5B）合成一張", {

  ## ---- 5A 的三個資料來源 ----
  hu <- NULL
  if (exists("de_all") && !is.null(de_all[["Macrophage"]])) {
    hu <- de_all[["Macrophage"]]; cat("Huang：用記憶體裡的 de_all[[\"Macrophage\"]]\n")
  } else {
    f3 <- find_file("TableS3_lineage_DE_v2.csv")
    if (is.na(f3)) stop("找不到 de_all 也找不到 TableS3_lineage_DE_v2.csv")
    s3 <- read.csv(f3, check.names = FALSE)
    hu <- s3[s3$celltype == "Macrophage", ]; cat("Huang：讀", f3, "\n")
  }
  hu <- hu[hu$gene %in% CLS2, ]
  hu$lo <- hu$log2FoldChange - qnorm(0.975) * hu$lfcSE
  hu$hi <- hu$log2FoldChange + qnorm(0.975) * hu$lfcSE
  fa <- data.frame(gene = hu$gene, est = hu$log2FoldChange, lo = hu$lo, hi = hu$hi,
                   ds = "Huang2023 (intact eutopic)", stringsAsFactors = FALSE)
  cat("\nHuang2023 class II 估計值（本次 forest 會用的值）：\n")
  print(fa[, c("gene", "est", "lo", "hi")], row.names = FALSE, digits = 3)
  cat("舊 Figure_5_forest.pdf 的 Huang 點位約 DQA1 1.65／DQB1 1.35／DRB1 1.50／DRA 0.65，\n",
      "若與上表差異很小即屬正常（舊圖來自 v12 世代，本表來自 v17）。\n", sep = "")

  f203 <- find_file("GSE203191_MHC2_pseudobulk.csv")
  if (!is.na(f203)) {
    d <- read.csv(f203, check.names = FALSE)
    cat("\nGSE203191 欄位：", paste(names(d), collapse = ", "), "\n")
    g <- pick(d, c("gene", "Gene", "symbol", "X")); e <- pick(d, c("log2FoldChange", "log2FC", "lfc"))
    s <- pick(d, c("lfcSE", "se", "SE"))
    if (any(is.na(c(g, e)))) cat("!! 欄位對不上，GSE203191 略過\n") else {
      x <- data.frame(gene = d[[g]], est = d[[e]], ds = "GSE203191 (menstrual effluent)")
      x$lo <- if (!is.na(s)) x$est - qnorm(0.975) * d[[s]] else NA_real_
      x$hi <- if (!is.na(s)) x$est + qnorm(0.975) * d[[s]] else NA_real_
      fa <- rbind(fa, x[x$gene %in% CLS2, names(fa)])
      drb1 <- x$est[x$gene == "HLA-DRB1"]
      if (length(drb1)) cat(sprintf("GSE203191 HLA-DRB1 = %.2f（稿件寫 -0.46）\n", drb1[1]))
    }
  } else cat("!! 找不到 GSE203191_MHC2_pseudobulk.csv\n")

  f130 <- find_file("GSE130435_MHC2_pergene.csv")
  if (!is.na(f130)) {
    d <- read.csv(f130, check.names = FALSE)
    cat("\nGSE130435 欄位：", paste(names(d), collapse = ", "), "\n")
    g <- pick(d, c("gene", "Gene", "symbol", "X")); e <- pick(d, c("log2FoldChange", "log2FC", "lfc"))
    sub <- pick(d, c("subset", "population", "type"))
    if (any(is.na(c(g, e)))) cat("!! 欄位對不上，GSE130435 略過\n") else {
      lab <- if (is.na(sub)) "GSE130435 (sorted M1/M2)" else paste0("GSE130435 (", d[[sub]], ")")
      x <- data.frame(gene = d[[g]], est = d[[e]], lo = NA_real_, hi = NA_real_, ds = lab)
      fa <- rbind(fa, x[x$gene %in% CLS2, names(fa)])
    }
  } else cat("!! 找不到 GSE130435_MHC2_pergene.csv\n")

  fa$gene <- factor(fa$gene, levels = rev(CLS2))
  fa$ds <- factor(fa$ds, levels = unique(fa$ds))
  pal_ds5 <- setNames(c("#B40426", "#6A8EC9", "#5FA85F", "#9B8BC4")[seq_len(nlevels(fa$ds))], levels(fa$ds))
  write.csv(fa, file.path(OUT, "Figure5A_forest_data_v17f.csv"), row.names = FALSE)

  p5A <- ggplot(fa, aes(est, gene, color = ds)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.22, orientation = "y",
                  position = position_dodge(width = 0.62), linewidth = 0.45, na.rm = TRUE) +
    geom_point(size = 2.1, position = position_dodge(width = 0.62)) +
    scale_color_manual(values = pal_ds5, name = NULL) +
    labs(x = "log2 fold change, endometriosis vs control (95% CI)", y = NULL) +
    theme_f + theme(axis.text.y = element_text(face = "italic"), legend.position = "bottom",
                    legend.direction = "vertical", legend.margin = margin(t = -4))

  ## ---- 5B：偵測率（優先讀 v17e 的輸出，沒有就現算）----
  fdet <- file.path(OUT, "TableS10b_detection.csv")
  if (file.exists(fdet)) { det <- read.csv(fdet, check.names = FALSE); cat("\n5B：讀", fdet, "\n") } else {
    rds <- find_file("myeloid_subset.rds")
    if (is.na(rds)) stop("找不到 TableS10b_detection.csv，也找不到 myeloid_subset.rds。請先跑 v17e_external.R。")
    suppressPackageStartupMessages(library(Seurat))
    s <- readRDS(rds); cm <- GetAssayData(s, assay = "RNA", layer = "counts")
    det <- data.frame(gene = MYE, panel = "Canonical myeloid",
                      pct_all = sapply(MYE, function(g) if (g %in% rownames(cm)) 100 * sum(cm[g, ] > 0) / ncol(cm) else NA))
    cat("\n5B：由 myeloid_subset.rds 現算\n")
  }
  d5 <- det[det$panel == "Canonical myeloid", ]
  d5$gene <- factor(d5$gene, levels = d5$gene[order(d5$pct_all)])
  p5B <- ggplot(d5, aes(pct_all, gene)) +
    geom_col(width = 0.68, fill = "#7f8c8d") +
    geom_text(aes(label = sprintf("%.0f%%", pct_all)), hjust = -0.18, size = 2.8) +
    scale_x_continuous(limits = c(0, 112), expand = expansion(mult = c(0, 0)), breaks = seq(0, 100, 25)) +
    labs(x = "Cells with detected transcript (%)", y = NULL) + theme_f +
    theme(axis.text.y = element_text(face = "italic"), panel.grid.major.y = element_blank())

  fig5 <- (p5A | p5B) + plot_layout(widths = c(1.45, 1)) +
    plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 13))
  ggsave(file.path(OUT, "Figure_5_combined.png"), fig5, width = 11.5, height = 5.4, dpi = 300, bg = "white")
  ggsave(file.path(OUT, "Figure_5_combined.pdf"), fig5, width = 11.5, height = 5.4)
  cat("\n已存 Figure_5_combined.png／.pdf\n")
})

## =============================================================================
sect("2. Table S8：GO 富集（由 v12 世代的檔名改過來）", {
  f <- find_file("TableS2_GO_rebuilt.csv")
  if (is.na(f)) stop("找不到 TableS2_GO_rebuilt.csv。它由 v12_fill_values.R 第 406 行寫出，通常在 SUBMISSION_7v6/v12_outputs/。")
  go <- read.csv(f, check.names = FALSE)
  cat("讀取:", f, "\n顯著 GO term 數:", nrow(go), "（稿件寫 43 個）\n")
  pa <- pick(go, c("p.adjust", "padj", "qvalue")); de <- pick(go, c("Description", "description", "TERM"))
  if (!any(is.na(c(pa, de)))) {
    hit <- go[grepl("MHC class II|antigen processing", go[[de]], ignore.case = TRUE), c(de, pa)]
    cat("\nMHC-II／antigen processing 相關 term（稿件寫 adjusted P = 0.003 與 0.009）：\n")
    print(head(hit, 6), row.names = FALSE, digits = 3)
  }
  out <- file.path(OUT, "TableS8_GO_enrichment.csv")
  write.csv(go, out, row.names = FALSE)
  cat("\n已存", out, "（原檔保留不動）\n")
})

## =============================================================================
sect("3. Table S7：巨噬全基因 DE", {
  f <- find_file("TableS3_lineage_DE_v2.csv")
  if (is.na(f)) stop("找不到 TableS3_lineage_DE_v2.csv（由 v17b 寫出）")
  s3 <- read.csv(f, check.names = FALSE)
  mac <- s3[s3$celltype == "Macrophage", ]
  mac <- mac[order(mac$padj, -abs(mac$log2FoldChange)), ]
  sig <- sum(mac$padj < 0.05, na.rm = TRUE)
  up <- sum(mac$padj < 0.05 & mac$log2FoldChange > 0, na.rm = TRUE)
  cat("讀取:", f, "\n巨噬基因數:", nrow(mac), "\n")
  cat(sprintf("padj < 0.05：%d 個（上調 %d、下調 %d）——稿件寫 37（34 up、3 down）\n", sig, up, sig - up))
  cat("\n前 12 名：\n")
  print(head(mac[, c("gene", "log2FoldChange", "pvalue", "padj")], 12), row.names = FALSE, digits = 3)
  cat("\nCIITA 在不在表裡：", "CIITA" %in% mac$gene, "\n")
  out <- file.path(OUT, "TableS7_macrophage_DE.csv")
  write.csv(mac, out, row.names = FALSE)
  cat("已存", out, "\n")
})

## =============================================================================
sect("4. QC 查核：Fig. S1 是過濾前還是過濾後", {
  cat("稿件 Methods：保留 nFeature_RNA > 200 且 < 7,500、percent.mt < 20% 的細胞。\n")
  cat("上傳的 Figure_S5_QC.pdf 裡 percent.mt 軸到 25，所以要確認它畫的是哪一組細胞。\n\n")
  cands <- Filter(function(n) inherits(get(n, envir = .GlobalEnv), "Seurat"), ls(envir = .GlobalEnv))
  if (!length(cands)) stop("記憶體裡沒有 Seurat 物件。請在跑完 v17 的 session 裡執行本段。")
  for (nm in cands) {
    s <- get(nm, envir = .GlobalEnv); md <- s@meta.data
    cat("物件", nm, "：", ncol(s), "個細胞\n")
    for (v in c("nFeature_RNA", "nCount_RNA", "percent.mt")) {
      if (v %in% names(md)) {
        x <- md[[v]]
        cat(sprintf("   %-13s min %.1f  median %.1f  max %.1f\n", v, min(x, na.rm = TRUE),
                    median(x, na.rm = TRUE), max(x, na.rm = TRUE)))
      } else cat(sprintf("   %-13s （此物件沒有這個欄位）\n", v))
    }
    if (all(c("nFeature_RNA", "percent.mt") %in% names(md))) {
      bad <- sum(md$nFeature_RNA <= 200 | md$nFeature_RNA >= 7500 | md$percent.mt >= 20, na.rm = TRUE)
      cat(sprintf("   不符合 Methods 門檻的細胞：%d／%d  ->  %s\n\n", bad, nrow(md),
                  if (bad == 0) "過濾後（post-filter）" else "包含過濾前的細胞（pre-filter）"))
    } else cat("\n")
  }
  cat("判讀：若上面顯示 post-filter 而圖的 percent.mt 軸仍到 25，那是 VlnPlot 的小提琴\n",
      "尾巴被畫寬造成的視覺效果，不是真的有 >20% 的細胞——圖說照寫即可。\n",
      "若顯示 pre-filter，圖說要明講「QC metrics before filtering」。\n", sep = "")
})

## =============================================================================
sect("5. Figure 1B：補 PROK2 與 IL3RA", {
  if (!exists("obj")) stop("obj 不在記憶體，無法重畫 Figure 1。")
  suppressPackageStartupMessages(library(Seurat))
  add <- c("PROK2", "IL3RA")
  inobj <- add %in% rownames(obj)
  names(inobj) <- add
  cat("稿件 Methods／Results 寫嗜中性球由 FCGR3B, CXCR2, CMTM2 and PROK2 定義、\n",
      "pDC 由 LILRA4, CLEC4C and IL3RA 區分，但 Figure 1B 點圖目前沒有這兩個基因。\n\n", sep = "")
  print(inobj)
  if (!all(inobj)) {
    cat("\n!! 下列基因不在物件裡：", paste(add[!inobj], collapse = ", "), "\n",
        "   代表整合後的矩陣沒有保留它。這種情況不能硬加進圖，\n",
        "   應該改成把它從正文那兩句的基因清單裡拿掉。\n", sep = "")
  }
  use <- add[inobj]
  if (length(use)) {
    for (g in use) {
      ex <- GetAssayData(obj, assay = "RNA", layer = "data")[g, ]
      byl <- tapply(ex, obj$lineage_v2, function(z) 100 * mean(z > 0))
      cat(sprintf("\n%s 在各族群的表現細胞百分比：\n", g))
      print(round(sort(byl, decreasing = TRUE), 1))
    }
    cat("\n（確認 PROK2 在 Neutrophil、IL3RA 在 pDC 最高，否則正文的定義句要改。）\n")
  }

  ## 依 v17 的順序插入：PROK2 接在 CMTM2 之後、IL3RA 接在 CLEC4C 之後
  base_feats <- c("CD3D", "CD4", "CD8A", "FOXP3", "NKG7", "GNLY", "MS4A1", "CD79A", "MZB1", "JCHAIN",
                  "C1QA", "C1QB", "CD68", "FCN1", "VCAN", "CD14", "FCGR3B", "CXCR2", "CMTM2", "PROK2",
                  "CD1C", "CLEC9A", "LAMP3", "LILRA4", "CLEC4C", "IL3RA", "PTPRC")
  feats <- intersect(base_feats, rownames(obj))
  cat("\n點圖基因數:", length(feats), "（原本 25 個，補滿為 27 個）\n")

  obj$lineage_plot <- factor(unname(lin_label[as.character(obj$lineage_v2)]),
                             levels = rev(unname(lin_label[lineages])))
  pD <- DotPlot(obj, features = feats, group.by = "lineage_plot") + RotatedAxis() +
    labs(x = NULL, y = NULL) +
    theme(axis.text.x = element_text(face = "italic", size = 8), axis.text.y = element_text(size = 9))
  ggsave(file.path(OUT, "Figure_1B_markers_v17f.png"), pD, width = 9.5, height = 4.6, dpi = 300, bg = "white")
  ggsave(file.path(OUT, "Figure_1B_markers_v17f.pdf"), pD, width = 9.5, height = 4.6)
  cat("已存 Figure_1B_markers_v17f.png／.pdf（單獨的 B 面板）\n")

  ## 重建整張 Figure 1（A/B/C/D 版面與 v17 相同）
  ok1 <- tryCatch({
    ud <- umap_df(obj)
    ud$lineage <- factor(obj$lineage_v2[match(ud$cell, colnames(obj))], levels = lineages)
    ud$dataset <- factor(obj$dataset[match(ud$cell, colnames(obj))], levels = names(pal_ds))
    ud$tissue <- factor(tissue_label[as.character(obj$group2[match(ud$cell, colnames(obj))])], levels = tissue_label)
    set.seed(2); ud <- ud[sample(nrow(ud)), ]
    cen <- ud %>% dplyr::group_by(lineage) %>%
      dplyr::summarise(u1 = median(u1), u2 = median(u2), .groups = "drop")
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
        facet_wrap(~ panel, ncol = n_col, labeller = as_labeller(function(x)
          sprintf("%s\n(n = %s)", x, format(as.numeric(n[x]), big.mark = ",", trim = TRUE)))) +
        coord_fixed() + theme_void(base_size = 9) +
        theme(strip.text = element_text(size = 7.5, margin = margin(b = 2)))
    }
    pB <- small("dataset", levels(ud$dataset), 3)
    pC <- small("tissue", levels(droplevels(ud$tissue)), 5)
    row1 <- (pA | pD) + plot_layout(widths = c(1, 1.5))
    row2 <- (pB | pC) + plot_layout(widths = c(3, 5))
    fig1 <- (row1 / row2) + plot_layout(heights = c(1.4, 0.55)) +
      plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 13))
    ggsave(file.path(OUT, "Figure_1_landscape_v17f.png"), fig1, width = 15, height = 9, dpi = 300, bg = "white")
    ggsave(file.path(OUT, "Figure_1_landscape_v17f.pdf"), fig1, width = 15, height = 9)
    cat("已存 Figure_1_landscape_v17f.png／.pdf（整張 Figure 1，已含新基因）\n"); TRUE
  }, error = function(e) { cat("整張 Figure 1 重建失敗:", conditionMessage(e),
                              "\n（單獨的 B 面板已經存好，可以手動替換）\n"); FALSE })
  invisible(ok1)
})

cat("\n", strrep("=", 72), "\n結束時間:", format(Sys.time()), "\n", sep = "")
sink()
message("完成。請上傳 ", file.path(OUT, "v17f_log.txt"), " 與產生的 png")
