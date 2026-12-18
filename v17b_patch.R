## =============================================================================
## v17b_patch.R
## 補跑 v17 第 3 段失敗的部分，並新增兩個 donor 層級檢定（審稿人一定會問的「組別混淆」）：
##  A. 各 lineage DEG 摘要與 Figure S1（直接讀 v17 已寫出的 TableS3_lineage_DE_v2.csv；不重跑 DESeq2）
##  B. 組內 donor 指紋：先減去各組平均，再算巨噬與其他 lineage 的 Spearman ρ（組內置換檢定）
##     → 回答「指紋相關是否只是因為 EM 組整體偏高」
##  C. 基因型 vs 診斷：donor offset ~ DQA2 狀態 + 診斷（線性模型）；DQA2 比例與巨噬 DQA1 offset 的組內 ρ
##     → 回答「DQA2 狀態幾乎與組別共線，校正後不顯著是否只是精確度下降」
##  D. 重畫 Figure 3（C 改為「全部 donor」與「組內」兩列 ρ；D 的散點圖加組內 ρ）
##
## 只讀 SUBMISSION_7v6/v17_outputs/ 的 CSV，不需要 Seurat 物件，不覆寫 v17 的檔案。約 1 分鐘。
## 用法：RStudio Console 執行  source(file.choose(), encoding = "UTF-8")  再選本檔。
## 跑完請上傳 v17b_log.txt、Figure_S1_lineage_DEG_v2.png、Figure_3_genotype_diagnostics_v2b.png，
## 以及 v17 的 Figure_1／2／4／S6 png（上次只收到 log）。
## =============================================================================

BASE <- Sys.getenv("PAPER1_BASE", "/Users/ycchou/Documents/scRNA")
setwd(BASE)
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
## 同一個 R session 若已載入 DESeq2，S4Vectors 會蓋掉 dplyr::first 等函式 → 本檔不使用 first()，
## 並對 dplyr 動詞一律寫 dplyr::
options(width = 220)
OUT <- file.path("SUBMISSION_7v6", "v17_outputs")
if (!dir.exists(OUT)) stop("找不到 ", normalizePath(OUT, mustWork = FALSE), "；請先跑 v17_paper1B_analysis.R")
LOG <- file.path(OUT, "v17b_log.txt")
sink(LOG, split = TRUE)
cat("v17b_patch.R  開始時間:", format(Sys.time()), "\n")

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
need <- function(f) { p <- file.path(OUT, f); if (!file.exists(p)) stop("缺少 ", f, "（v17 輸出）"); p }

## ---- 固定對照（與 v17 相同） ------------------------------------------------------
donor_label <- c(GSM6605431 = "EMS1", GSM6605432 = "EMS2", GSM6605433 = "EMS3",
                 GSM6605434 = "EMS4", GSM6605435 = "EMS5", GSM6605436 = "EMS6",
                 GSM6605437 = "N1", GSM6605438 = "N2", GSM6605439 = "N3", GSM6605440 = "N4",
                 GSM7277296 = "N5", GSM7277297 = "N6", GSM7277298 = "N7")
donor_order <- c(paste0("N", 1:7), paste0("EMS", 1:6))
hiseq <- c("GSM7277296", "GSM7277297", "GSM7277298")
platform_map <- setNames(ifelse(names(donor_label) %in% hiseq, "HiSeq 2000", "NovaSeq 6000"), names(donor_label))
cls2 <- c("HLA-DQA1", "HLA-DQB1", "HLA-DRB1", "HLA-DPB1", "HLA-DPA1",
          "HLA-DRA", "CD74", "HLA-DMA", "HLA-DMB")
mhc_set <- c(cls2, "CIITA")
poly_class <- setNames(c(rep("Highly\npolymorphic", 3), rep("Polymorphic\n(DP)", 2),
                         rep("Minimally\npolymorphic\nor non-HLA", 4)), cls2)
poly3 <- c("HLA-DQA1", "HLA-DQB1", "HLA-DRB1")
lineages <- c("CD4_T", "CD8_T", "Treg", "NK", "B_cell", "Plasma", "Macrophage", "Monocyte", "Neutrophil", "cDC", "pDC")
lin_fig <- c("Macrophage", "Monocyte", "Neutrophil", "cDC", "pDC", "B_cell", "Plasma", "CD4_T", "CD8_T", "Treg", "NK")
lin_label <- c(CD4_T = "CD4+ T", CD8_T = "CD8+ T", Treg = "Treg", NK = "NK", B_cell = "B cell", Plasma = "Plasma cell",
               Macrophage = "Macrophage", Monocyte = "Monocyte", Neutrophil = "Neutrophil", cDC = "cDC", pDC = "pDC")
col_grp <- c(Control = "#5DADE2", Endometriosis = "#E74C3C")
shape_plat <- c("NovaSeq 6000" = 21, "HiSeq 2000" = 24)
theme_pub <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        plot.title = element_blank())
fmtP <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

## 組內 Spearman：各組先減去平均，再對秩做 Pearson；置換只在組內進行（組平均不變）
within_rho <- function(x, y, g, B = 10000, seed = 2026) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]; g <- g[ok]
  xc <- x - ave(x, g); yc <- y - ave(y, g)
  rx <- rank(xc); ry <- rank(yc)
  r <- suppressWarnings(cor(rx, ry))
  if (!is.finite(r)) return(c(rho = NA, P = NA, n = length(x)))
  set.seed(seed)
  idx <- split(seq_along(g), g)
  perm <- replicate(B, { yp <- ry; for (i in idx) yp[i] <- ry[i][sample.int(length(i))]; suppressWarnings(cor(rx, yp)) })
  perm <- perm[is.finite(perm)]
  c(rho = r, P = (1 + sum(abs(perm) >= abs(r) - 1e-12)) / (1 + length(perm)), n = length(x))
}

## =============================================================================
section("A. 各 lineage DEG 摘要與 Figure S1（讀 TableS3_lineage_DE_v2.csv）", {
  s3 <- read.csv(need("TableS3_lineage_DE_v2.csv"), stringsAsFactors = FALSE)
  t7 <- read.csv(need("TableS7_lineage_counts_v2.csv"), check.names = FALSE, row.names = 1)
  hcols <- grep("^Huang2023", colnames(t7), value = TRUE)
  huang_cells <- setNames(rowSums(t7[, hcols, drop = FALSE]), rownames(t7))
  tested <- intersect(lineages, unique(s3$celltype))
  cat("TableS3 內已檢定的 lineage（", length(tested), "）：", paste(tested, collapse = ", "), "\n", sep = "")
  summ <- do.call(rbind, lapply(tested, function(l) {
    x <- s3[s3$celltype == l, ]
    sig <- !is.na(x$padj) & x$padj < 0.05
    data.frame(celltype = l, cells = unname(huang_cells[l]), donors = sprintf("%d vs %d", x$n_control[1], x$n_EM[1]),
               genes_with_padj = nrow(x), n_sig = sum(sig), up = sum(sig & x$log2FoldChange > 0),
               down = sum(sig & x$log2FoldChange < 0),
               MHCII_sig = paste(x$gene[sig & x$gene %in% mhc_set], collapse = ", "), stringsAsFactors = FALSE)
  }))
  summ <- summ[order(-summ$n_sig, match(summ$celltype, lin_fig)), ]
  cat("\n各 lineage DEG 數（padj < 0.05；Huang 7 vs 6）：\n"); print(summ, row.names = FALSE)
  write.csv(summ, file.path(OUT, "lineage_DEG_summary_v2.csv"), row.names = FALSE)
  for (i in seq_len(nrow(summ))) keep(paste("DEG", summ$celltype[i]),
       sprintf("%d (%d up, %d down; %s cells; %s donors) MHC-II: %s", summ$n_sig[i], summ$up[i], summ$down[i],
               format(summ$cells[i], big.mark = ","), summ$donors[i], ifelse(nzchar(summ$MHCII_sig[i]), summ$MHCII_sig[i], "none")))

  lfc_of <- function(l, g, what = "log2FoldChange") { v <- s3[[what]][s3$celltype == l & s3$gene == g]; if (length(v)) v[1] else NA }
  wide <- sapply(mhc_set, function(g) sapply(tested, function(l) {
    v <- lfc_of(l, g); p <- lfc_of(l, g, "padj")
    if (is.na(v)) "—" else sprintf("%.2f%s", v, ifelse(!is.na(p) & p < 0.05, "*", ""))
  }))
  rownames(wide) <- tested
  cat("\n各 lineage 的 MHC-II 相關基因 log2FC（* padj < 0.05；— = 無 padj／未通過獨立過濾）：\n")
  print(noquote(wide[intersect(lin_fig, tested), , drop = FALSE]))

  others <- setdiff(tested, "Macrophage")
  cat("\n巨噬以外", length(others), "個 lineage：\n")
  for (g in c(poly3, "HLA-DRA")) {
    v <- sapply(others, lfc_of, g = g); p <- sapply(others, lfc_of, g = g, what = "padj")
    cat(sprintf("  %-9s 有估計 %2d；> 0：%2d（%s）；顯著上調：%d（%s）\n", g, sum(!is.na(v)), sum(v > 0, na.rm = TRUE),
                paste(others[!is.na(v) & v > 0], collapse = ", "), sum(!is.na(p) & p < 0.05 & v > 0, na.rm = TRUE),
                paste(others[!is.na(p) & p < 0.05 & !is.na(v) & v > 0], collapse = ", ")))
    keep(paste("Other lineages positive", g), sprintf("%d of %d (sig up %d: %s)", sum(v > 0, na.rm = TRUE), sum(!is.na(v)),
         sum(!is.na(p) & p < 0.05 & v > 0, na.rm = TRUE), paste(others[!is.na(p) & p < 0.05 & !is.na(v) & v > 0], collapse = ", ")))
  }
  all3 <- sapply(others, function(l) { v <- sapply(poly3, lfc_of, l = l); all(!is.na(v)) && all(v > 0) })
  cat(sprintf("  三個多型基因皆 > 0：%d / %d（%s）\n", sum(all3), length(others), paste(others[all3], collapse = ", ")))
  keep("Other lineages all three poly genes > 0", sprintf("%d of %d: %s", sum(all3), length(others), paste(others[all3], collapse = ", ")))
  dra_small <- sapply(tested, function(l) {
    d <- lfc_of(l, "HLA-DRA"); v <- sapply(poly3, lfc_of, l = l)
    if (is.na(d) || any(is.na(v))) NA else all(d < v)
  })
  cat(sprintf("  HLA-DRA 估計值小於三個多型基因（含巨噬）：%d / %d 個可比較 lineage；不符合：%s\n", sum(dra_small, na.rm = TRUE),
              sum(!is.na(dra_small)), paste(tested[!is.na(dra_small) & !dra_small], collapse = ", ")))
  keep("HLA-DRA smaller than all three poly genes", sprintf("%d of %d comparable lineages; exceptions: %s", sum(dra_small, na.rm = TRUE),
       sum(!is.na(dra_small)), paste(tested[!is.na(dra_small) & !dra_small], collapse = ", ")))

  mhc_n <- sapply(strsplit(summ$MHCII_sig, ", "), function(x) sum(nzchar(x)))
  d1 <- data.frame(lineage = factor(lin_label[summ$celltype], levels = lin_label[lin_fig]),
                   other = summ$n_sig - mhc_n, mhc = mhc_n, total = summ$n_sig)
  pS1 <- tidyr::pivot_longer(d1, c("other", "mhc"), names_to = "cat", values_to = "n")
  pS1$cat <- factor(pS1$cat, levels = c("other", "mhc"), labels = c("Other genes", "MHC class II-related genes"))
  p <- ggplot(pS1, aes(lineage, n, fill = cat)) + geom_col(width = 0.7) +
    geom_text(data = d1, aes(lineage, total, label = total), inherit.aes = FALSE, vjust = -0.4, size = 3) +
    scale_fill_manual(values = c("Other genes" = "grey70", "MHC class II-related genes" = "grey15"), name = NULL) +
    scale_y_continuous(breaks = function(l) unique(floor(pretty(l))), expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = "Genes with adjusted P < 0.05\n(endometriosis vs control)") + theme_pub +
    theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "top")
  ggsave(file.path(OUT, "Figure_S1_lineage_DEG_v2.png"), p, width = 6.5, height = 4, dpi = 300, bg = "white")
  cat("已存 Figure_S1_lineage_DEG_v2.png\n")
})

## =============================================================================
section("B. 組內 donor 指紋：扣除各組平均後的 Spearman ρ（組內置換，10,000 次）", {
  offs <- read.csv(need("donor_offsets_vs_DRA_v2.csv"), stringsAsFactors = FALSE)
  out <- list()
  for (set_name in c("all", "NovaSeq")) for (g in poly3) for (lin in setdiff(intersect(lin_fig, unique(offs$lineage)), "Macrophage")) {
    a <- offs[offs$lineage == "Macrophage" & offs$gene == g, ]
    b <- offs[offs$lineage == lin & offs$gene == g, ]
    cmn <- intersect(a$GSM, b$GSM)
    if (set_name == "NovaSeq") cmn <- setdiff(cmn, hiseq)
    if (length(cmn) < 5) next
    x <- a$d[match(cmn, a$GSM)]; y <- b$d[match(cmn, b$GSM)]; grp <- a$group[match(cmn, a$GSM)]
    w <- within_rho(x, y, grp)
    out[[length(out) + 1]] <- data.frame(donors = set_name, gene = g, lineage = lin, n = length(cmn),
      n_control = sum(grp == "Control"), n_EM = sum(grp == "Endometriosis"),
      rho_all = suppressWarnings(cor(x, y, method = "spearman")), rho_within = unname(w["rho"]), P_within = unname(w["P"]))
  }
  fw <- do.call(rbind, out)
  for (s in c("all", "NovaSeq")) {
    cat(if (s == "all") "\n全部 donor：\n" else "\n只用 NovaSeq donor：\n")
    x <- fw[fw$donors == s, ]
    print(data.frame(gene = x$gene, lineage = x$lineage, n = x$n, rho_all = round(x$rho_all, 2),
                     rho_within = round(x$rho_within, 2), P_within = signif(x$P_within, 2)), row.names = FALSE)
  }
  write.csv(fw, file.path(OUT, "fingerprint_rho_within_v2.csv"), row.names = FALSE)
  apc <- c("Monocyte", "cDC", "pDC", "B_cell"); lym <- c("CD4_T", "CD8_T", "NK")
  for (g in poly3) {
    x <- fw[fw$donors == "all" & fw$gene == g, ]
    rng <- function(v) sprintf("%.2f to %.2f", min(v, na.rm = TRUE), max(v, na.rm = TRUE))
    keep(paste("Within-group rho", g, "APC (Mono/cDC/pDC/B)"), sprintf("%s; all-donor %s", rng(x$rho_within[x$lineage %in% apc]), rng(x$rho_all[x$lineage %in% apc])))
    keep(paste("Within-group rho", g, "lymphoid (CD4/CD8/NK)"), sprintf("%s; all-donor %s", rng(x$rho_within[x$lineage %in% lym]), rng(x$rho_all[x$lineage %in% lym])))
    for (i in seq_len(nrow(x))) keep(paste("Within-group rho", g, x$lineage[i]),
         sprintf("%.2f (P=%s, n=%d); all-donor %.2f; NovaSeq within %s", x$rho_within[i], fmtP(x$P_within[i]), x$n[i], x$rho_all[i],
                 with(fw[fw$donors == "NovaSeq" & fw$gene == g & fw$lineage == x$lineage[i], ], if (length(rho_within)) sprintf("%.2f", rho_within) else "NA")))
  }
})

## =============================================================================
section("C. 基因型 vs 診斷：offset ~ DQA2 狀態 + 診斷", {
  gp <- read.csv(need("TableS5_genotype_proxies.csv"), stringsAsFactors = FALSE)
  gp$status <- factor(gp$DQA2_status, levels = c("DQA2-high", "DQA2-low"))
  gp$grp <- factor(gp$group, levels = c("Control", "Endometriosis"))
  cat("DQA2 狀態 × 診斷：\n"); print(table(gp$grp, gp$status))
  hi <- gp$status == "DQA2-high"
  r1 <- mean(gp$mac_DQA1_offset[!hi]) - mean(gp$mac_DQA1_offset[hi])
  r2 <- mean(gp$mac_DQA1sum_offset[!hi]) - mean(gp$mac_DQA1sum_offset[hi])
  cat(sprintf("\n巨噬 HLA-DQA1 − HLA-DRA 偏移，DQA2-low 減 DQA2-high：原始 %.2f → 旁系 reads 加回 %.2f（log2）\n", r1, r2))
  keep("Macrophage DQA1 offset, DQA2-low minus high", sprintf("%.2f (reference counts) -> %.2f (paralog reads added back)", r1, r2))
  ratio <- function(s) s / (100 - s)
  cat(sprintf("DQA2:DQA1 reads 比：DQA2-high 中位 %.3f、DQA2-low 中位 %.4f（相差 %.0f 倍）\n",
              median(ratio(gp$DQA2_share[hi])), median(ratio(gp$DQA2_share[!hi])),
              median(ratio(gp$DQA2_share[hi])) / median(ratio(gp$DQA2_share[!hi]))))
  keep("DQA2:DQA1 read ratio, high vs low (median)", sprintf("%.3f vs %.4f (%.0f-fold)", median(ratio(gp$DQA2_share[hi])),
       median(ratio(gp$DQA2_share[!hi])), median(ratio(gp$DQA2_share[hi])) / median(ratio(gp$DQA2_share[!hi]))))

  for (v in c("mac_DQA1_offset", "mac_DQA1sum_offset")) {
    w <- within_rho(gp$DQA2_share, gp[[v]], gp$grp)
    wc <- suppressWarnings(cor.test(gp$DQA2_share[gp$grp == "Control"], gp[[v]][gp$grp == "Control"], method = "spearman"))
    we <- suppressWarnings(cor.test(gp$DQA2_share[gp$grp == "Endometriosis"], gp[[v]][gp$grp == "Endometriosis"], method = "spearman"))
    cat(sprintf("DQA2 比例 vs %s：組內合併 ρ = %.2f（置換 P = %s）；對照內 ρ = %.2f（P = %.3f, n = 7）；EM 內 ρ = %.2f（P = %.3f, n = 6）\n",
                v, w["rho"], fmtP(w["P"]), wc$estimate, wc$p.value, we$estimate, we$p.value))
    keep(paste("DQA2 share vs", v, "within-group"), sprintf("pooled within rho %.2f (perm P=%s); control rho %.2f (P=%.3f); EM rho %.2f (P=%.3f)",
         w["rho"], fmtP(w["P"]), wc$estimate, wc$p.value, we$estimate, we$p.value))
  }

  offs <- read.csv(need("donor_offsets_vs_DRA_v2.csv"), stringsAsFactors = FALSE)
  cf <- function(fit, nm, j) { m <- summary(fit)$coefficients; if (nm %in% rownames(m)) m[nm, j] else NA }
  res <- list()
  for (set_name in c("all", "NovaSeq")) for (lin in intersect(lin_fig, unique(offs$lineage))) for (g in poly3) {
    o <- offs[offs$lineage == lin & offs$gene == g, c("GSM", "d")]
    o <- merge(o, gp[, c("GSM", "status", "grp")], by = "GSM")
    if (set_name == "NovaSeq") o <- o[!o$GSM %in% hiseq, ]
    o <- o[is.finite(o$d), ]
    if (nrow(o) < 6 || length(unique(o$status)) < 2 || length(unique(o$grp)) < 2) next
    f0 <- lm(d ~ grp, data = o); f1 <- lm(d ~ status + grp, data = o)
    res[[length(res) + 1]] <- data.frame(donors = set_name, lineage = lin, gene = g, n = nrow(o),
      diagnosis_unadjusted = cf(f0, "grpEndometriosis", 1), P_unadjusted = cf(f0, "grpEndometriosis", 4),
      diagnosis_adjusted = cf(f1, "grpEndometriosis", 1), SE_diagnosis_adjusted = cf(f1, "grpEndometriosis", 2),
      P_diagnosis_adjusted = cf(f1, "grpEndometriosis", 4),
      DQA2_low = cf(f1, "statusDQA2-low", 1), SE_DQA2_low = cf(f1, "statusDQA2-low", 2), P_DQA2_low = cf(f1, "statusDQA2-low", 4))
  }
  gd <- do.call(rbind, res)
  write.csv(gd, file.path(OUT, "genotype_vs_diagnosis_offsets_v2.csv"), row.names = FALSE)
  show <- function(x) data.frame(lineage = x$lineage, gene = x$gene, n = x$n,
                                 diag_unadj = round(x$diagnosis_unadjusted, 2), P_unadj = signif(x$P_unadjusted, 2),
                                 diag_adj = round(x$diagnosis_adjusted, 2), P_diag_adj = signif(x$P_diagnosis_adjusted, 2),
                                 DQA2_low = round(x$DQA2_low, 2), P_DQA2_low = signif(x$P_DQA2_low, 2))
  cat("\n（基因 − HLA-DRA）offset 的線性模型 d ~ DQA2 狀態 + 診斷（全部 donor）：\n")
  print(show(gd[gd$donors == "all", ]), row.names = FALSE)
  cat("\n只用 NovaSeq donor（仍含 N2 與 EMS6 兩位「跨組」donor）：\n")
  print(show(gd[gd$donors == "NovaSeq", ]), row.names = FALSE)
  for (s in c("all", "NovaSeq")) for (g in poly3) {
    x <- gd[gd$donors == s & gd$lineage == "Macrophage" & gd$gene == g, ]
    if (nrow(x)) keep(paste("Offset model macrophage", g, s), sprintf("diagnosis %.2f (P=%s) -> adjusted %.2f (SE %.2f, P=%s); DQA2-low %.2f (SE %.2f, P=%s)",
         x$diagnosis_unadjusted, fmtP(x$P_unadjusted), x$diagnosis_adjusted, x$SE_diagnosis_adjusted, fmtP(x$P_diagnosis_adjusted),
         x$DQA2_low, x$SE_DQA2_low, fmtP(x$P_DQA2_low)))
  }
  x <- gd[gd$donors == "all", ]
  for (g in poly3) {
    y <- x[x$gene == g, ]
    keep(paste("Offset model, lineages with DQA2-low P<0.05,", g), sprintf("%d of %d (%s)", sum(y$P_DQA2_low < 0.05, na.rm = TRUE), nrow(y),
         paste(y$lineage[!is.na(y$P_DQA2_low) & y$P_DQA2_low < 0.05], collapse = ", ")))
    keep(paste("Offset model, lineages with diagnosis P<0.05 after adjustment,", g), sprintf("%d of %d (%s)", sum(y$P_diagnosis_adjusted < 0.05, na.rm = TRUE), nrow(y),
         paste(y$lineage[!is.na(y$P_diagnosis_adjusted) & y$P_diagnosis_adjusted < 0.05], collapse = ", ")))
  }
  ms <- offs[offs$lineage == "Macrophage" & offs$gene %in% poly3, c("GSM", "gene", "d")]
  ms <- merge(ms, gp[, c("GSM", "donor", "status", "grp")], by = "GSM")
  cell <- ms %>% dplyr::group_by(gene, grp, status) %>%
    dplyr::summarise(n = length(d), mean_offset = round(mean(d), 2), donors = paste(sort(donor), collapse = ","), .groups = "drop")
  cat("\n巨噬 offset 平均：診斷 × DQA2 狀態（N2 與 EMS6 為跨組 donor）：\n"); print(as.data.frame(cell), row.names = FALSE)
})

## =============================================================================
section("D. 重畫 Figure 3（C：全部 donor 與組內 ρ 兩列）", {
  s3 <- read.csv(need("TableS3_lineage_DE_v2.csv"), stringsAsFactors = FALSE)
  offs <- read.csv(need("donor_offsets_vs_DRA_v2.csv"), stringsAsFactors = FALSE)
  fw <- read.csv(need("fingerprint_rho_within_v2.csv"), stringsAsFactors = FALSE)
  f3a <- s3[s3$celltype == "Macrophage" & s3$gene %in% cls2, ]
  f3a$CI_low <- f3a$log2FoldChange - qnorm(0.975) * f3a$lfcSE
  f3a$CI_high <- f3a$log2FoldChange + qnorm(0.975) * f3a$lfcSE
  f3a$class <- factor(poly_class[f3a$gene], levels = unique(poly_class))
  f3a$gene <- factor(f3a$gene, levels = rev(cls2))
  pA <- ggplot(f3a, aes(log2FoldChange, gene)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.25, orientation = "y", color = "grey35") +
    geom_point(size = 2.3, color = "grey10") + facet_grid(class ~ ., scales = "free_y", space = "free_y") +
    labs(x = "log2 fold change in macrophages\n(95% CI)", y = NULL) +
    theme_pub + theme(axis.text.y = element_text(face = "italic"), strip.text.y = element_text(angle = 0, size = 7.5))
  tested <- intersect(lin_fig, unique(s3$celltype))
  hm <- expand.grid(gene = cls2, celltype = tested, stringsAsFactors = FALSE)
  hm <- merge(hm, s3[, c("gene", "celltype", "log2FoldChange", "padj")], by = c("gene", "celltype"), all.x = TRUE)
  hm$lab <- ifelse(is.na(hm$log2FoldChange), "", sub("^-0\\.0", "0.0", sprintf("%.1f%s", round(hm$log2FoldChange, 1) + 0,
                   ifelse(!is.na(hm$padj) & hm$padj < 0.05, "*", ""))))
  hm$gene <- factor(hm$gene, levels = rev(cls2))
  hm$celltype <- factor(lin_label[hm$celltype], levels = lin_label[tested])
  lim <- max(abs(hm$log2FoldChange), na.rm = TRUE)
  pB <- ggplot(hm, aes(celltype, gene, fill = log2FoldChange)) + geom_tile(color = "white", linewidth = 0.6) +
    geom_text(aes(label = lab), size = 2.5) +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-lim, lim),
                         na.value = "grey88", name = "log2FC") +
    labs(x = NULL, y = NULL) + theme_pub +
    theme(axis.text.y = element_text(face = "italic"), axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
  fa <- fw[fw$donors == "all", ]
  rh <- rbind(data.frame(gene = fa$gene, lineage = fa$lineage, rho = fa$rho_all, P = NA, set = "All donors"),
              data.frame(gene = fa$gene, lineage = fa$lineage, rho = fa$rho_within, P = fa$P_within, set = "Within diagnostic group"))
  rh$lab <- ifelse(is.na(rh$rho), "", sprintf("%.2f%s", rh$rho, ifelse(!is.na(rh$P) & rh$P < 0.05, "*", "")))
  rh$lineage <- factor(lin_label[rh$lineage], levels = lin_label[intersect(lin_fig, unique(rh$lineage))])
  rh$gene <- factor(rh$gene, levels = rev(poly3))
  rh$set <- factor(rh$set, levels = c("All donors", "Within diagnostic group"))
  pC <- ggplot(rh, aes(lineage, gene, fill = rho)) + geom_tile(color = "white", linewidth = 0.6) +
    geom_text(aes(label = lab), size = 2.5) + facet_wrap(~ set, ncol = 1) +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-1, 1),
                         na.value = "grey88", name = "Spearman\nρ") +
    labs(x = "Population compared with macrophages", y = NULL) + theme_pub +
    theme(axis.text.y = element_text(face = "italic"), axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
  ex2 <- function(ref, g) {
    a <- offs[offs$lineage == "Macrophage" & offs$gene == g, ]; b <- offs[offs$lineage == ref & offs$gene == g, ]
    cmn <- intersect(a$GSM, b$GSM)
    data.frame(gene = g, ref = lin_label[[ref]], GSM = cmn, x = a$d[match(cmn, a$GSM)], y = b$d[match(cmn, b$GSM)],
               group = a$group[match(cmn, a$GSM)])
  }
  have <- unique(offs$lineage)
  sc <- rbind(ex2(if ("CD4_T" %in% have) "CD4_T" else setdiff(have, "Macrophage")[1], "HLA-DRB1"),
              ex2(if ("cDC" %in% have) "cDC" else setdiff(have, "Macrophage")[1], "HLA-DQB1"))
  sc$facet <- paste0(sc$gene, ": macrophage vs ", sc$ref)
  sc$group <- factor(sc$group, levels = names(col_grp)); sc$platform <- factor(platform_map[sc$GSM], levels = names(shape_plat))
  rl <- do.call(rbind, lapply(split(sc, sc$facet), function(z) {
    w <- within_rho(z$x, z$y, z$group)
    data.frame(facet = z$facet[1], lab = sprintf("ρ = %.2f\nwithin groups ρ = %.2f", cor(z$x, z$y, method = "spearman"), w["rho"]))
  }))
  pD <- ggplot(sc, aes(x, y)) + geom_point(aes(fill = group, shape = platform), size = 2.4, color = "grey15", stroke = 0.35) +
    geom_text(data = rl, aes(x = -Inf, y = Inf, label = lab), hjust = -0.08, vjust = 1.2, size = 2.8, lineheight = 0.95) +
    facet_wrap(~ facet, scales = "free") + scale_fill_manual(values = col_grp, name = NULL) +
    scale_shape_manual(values = shape_plat, name = NULL) + guides(fill = guide_legend(override.aes = list(shape = 21))) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.3))) +
    labs(x = "Macrophages: gene − HLA-DRA, log2(CPM + 1)", y = "Comparison population: gene − HLA-DRA") +
    theme_pub + theme(legend.position = "bottom")
  row1 <- (pA | pB) + plot_layout(widths = c(1, 1.6))
  row2 <- (pC | pD) + plot_layout(widths = c(1.15, 1))
  fig3 <- (row1 / row2) + plot_layout(heights = c(1, 1.25)) + plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 13))
  ggsave(file.path(OUT, "Figure_3_genotype_diagnostics_v2b.png"), fig3, width = 13, height = 11.5, dpi = 300, bg = "white")
  cat("已存 Figure_3_genotype_diagnostics_v2b.png（C：上列全部 donor、下列組內；* 組內置換 P < 0.05）\n")
})

## =============================================================================
cat("\n", strrep("=", 72), "\n## 重點數字摘要\n", strrep("=", 72), "\n", sep = "")
for (k in names(FILL)) cat(sprintf("%-78s %s\n", k, paste(FILL[[k]], collapse = " | ")))
cat("\n結束時間:", format(Sys.time()), "\n輸出資料夾:", normalizePath(OUT), "\n")
sink()
message("完成。請上傳 ", normalizePath(LOG), "、Figure_S1_lineage_DEG_v2.png、Figure_3_genotype_diagnostics_v2b.png，以及 v17 的其他 png")
