## =============================================================================
## v17e_external.R  （2026-11-01）
## 補外部資料集的三樣產出：
##   Figure 5B  — GSE203191 骨髓系標準轉錄本的偵測率
##   Table S10  — GSE203191 敏感度（檢定力 + 偵測率）
##   Fig. S7    — GSE130435／GSE203191 的 donor 層級 class II 模組分數
##
## 方法完全照稿件 Methods：
##   「Sensitivity in GSE203191 was assessed with a two-sample power calculation
##    (pwr package) for Cohen's d of 0.8-2.0 and by checking detection of canonical
##    myeloid transcripts (CD14, FCN1, S100A8, S100A9, LYZ, IL1B, CXCL8, TNF,
##    CD68 and C1QA).」
##
## 不需要重新下載 GEO：gse203191_validation.R 第 55 行已經把 myeloid 子集
## 存成 GSE203191/myeloid_subset.rds，本檔直接讀它。
##
## 用法：R session 裡執行（不必先跑 v17）
##     source(file.choose(), encoding = "UTF-8")
## 若找不到檔案，請把 BASE 改成你的 scRNA 資料夾。約 1 分鐘。
## =============================================================================

BASE <- Sys.getenv("PAPER1_BASE", getwd())
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(patchwork)
})

OUT <- file.path("SUBMISSION_7v6", "v17_outputs")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LOG5 <- file.path(OUT, "v17e_log.txt")
sink(LOG5, split = TRUE)
cat("v17e_external.R 開始時間:", format(Sys.time()), "\n")
cat("BASE:", normalizePath(BASE, mustWork = FALSE), "\n輸出資料夾:", OUT, "\n")

## 在 BASE 底下遞迴找檔案（Mac／Windows 都適用）
find_file <- function(fn) {
  hits <- list.files(BASE, pattern = paste0("^", gsub("\\.", "\\\\.", fn), "$"),
                     recursive = TRUE, full.names = TRUE)
  if (!length(hits)) return(NA_character_)
  hits[order(nchar(hits))][1]
}

MYE  <- c("CD14", "FCN1", "S100A8", "S100A9", "LYZ", "IL1B", "CXCL8", "TNF", "CD68", "C1QA")
CLS2 <- c("HLA-DRA", "HLA-DRB1", "HLA-DQA1", "HLA-DQB1", "CD74", "CIITA")
col_pheno <- c(Control = "#5DADE2", Diagnosed = "#E74C3C",
               control = "#5DADE2", endo = "#E74C3C")
theme_e <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        plot.title = element_blank())

## =============================================================================
cat("\n", strrep("=", 72), "\n## 1. Table S10 上半：兩樣本檢定力（pwr）\n", strrep("=", 72), "\n", sep = "")

N1 <- 8; N2 <- 11; ALPHA <- 0.05
dgrid <- seq(0.8, 2.0, by = 0.1)
if (requireNamespace("pwr", quietly = TRUE)) {
  pw <- sapply(dgrid, function(d) pwr::pwr.t2n.test(n1 = N1, n2 = N2, d = d, sig.level = ALPHA)$power)
  how <- "pwr::pwr.t2n.test"
} else {
  cat("（本機沒有 pwr 套件，改用等價的非中心 t 分佈公式；數值與 pwr.t2n.test 相同）\n")
  pw <- sapply(dgrid, function(d) {
    df <- N1 + N2 - 2; ncp <- d * sqrt(N1 * N2 / (N1 + N2)); cr <- qt(1 - ALPHA / 2, df)
    1 - pt(cr, df, ncp) + pt(-cr, df, ncp) })
  how <- "non-central t (equivalent to pwr.t2n.test)"
}
power_tab <- data.frame(cohens_d = dgrid, n_control = N1, n_endometriosis = N2,
                        alpha = ALPHA, power = round(pw, 3))
cat("n =", N1, "control vs", N2, "endometriosis；雙尾 α =", ALPHA, "；方法:", how, "\n\n")
print(power_tab, row.names = FALSE)
cat(sprintf("\n稿件寫「0.86-0.98 power to detect Cohen's d >= 1.5」\n本次：d=1.5 -> %.3f；d=2.0 -> %.3f\n",
            pw[dgrid == 1.5], pw[dgrid == 2.0]))

## =============================================================================
cat("\n", strrep("=", 72), "\n## 2. Figure 5B / Table S10 下半：GSE203191 偵測率\n", strrep("=", 72), "\n", sep = "")

det <- NULL
if (exists("seu_mye")) {
  cat("使用記憶體裡的 seu_mye\n"); obj_mye <- seu_mye
} else {
  rds <- find_file("myeloid_subset.rds")
  if (is.na(rds)) {
    cat("!! 找不到 myeloid_subset.rds。\n",
        "   它由 gse203191_validation.R 第 55 行產生，通常在 <BASE>/GSE203191/。\n",
        "   請先跑那支腳本（或把 BASE 設成正確的 scRNA 資料夾），再重跑本檔。\n",
        "   本節略過，檢定力與 Fig. S7 仍會產出。\n", sep = "")
    obj_mye <- NULL
  } else {
    cat("讀取:", rds, "\n")
    suppressPackageStartupMessages(library(Seurat))
    obj_mye <- readRDS(rds)
  }
}

if (!is.null(obj_mye)) {
  suppressPackageStartupMessages(library(Seurat))
  cm <- GetAssayData(obj_mye, assay = "RNA", layer = "counts")
  ph <- obj_mye$pheno
  cat("myeloid 細胞數:", ncol(cm), "；分組:", paste(names(table(ph)), table(ph), collapse = " / "), "\n")

  rate <- function(g, idx = rep(TRUE, ncol(cm))) {
    if (!g %in% rownames(cm)) return(NA_real_)
    100 * sum(cm[g, idx] > 0) / sum(idx)
  }
  det <- data.frame(
    gene = c(MYE, CLS2),
    panel = rep(c("Canonical myeloid", "Class II"), c(length(MYE), length(CLS2))),
    cells_detected = sapply(c(MYE, CLS2), function(g) if (g %in% rownames(cm)) sum(cm[g, ] > 0) else NA),
    n_cells = ncol(cm),
    pct_all = sapply(c(MYE, CLS2), rate),
    pct_control = sapply(c(MYE, CLS2), function(g) rate(g, ph == "Control")),
    pct_diagnosed = sapply(c(MYE, CLS2), function(g) rate(g, ph == "Diagnosed")),
    row.names = NULL)
  det[, 5:7] <- round(det[, 5:7], 1)
  cat("\n偵測率（有 >0 counts 的細胞百分比）：\n"); print(det, row.names = FALSE)
  cat("\n稿件寫 CXCL8 97%、IL1B 86%、LYZ 70%、CD68 71%——請核對上表 pct_all 欄。\n")
  cat("（class II 那幾列不在稿件 Methods 的清單裡，只是備查：審稿人若問\n",
      "  「這個資料集有能力偵測 class II 嗎」，答案就在那裡。）\n", sep = "")

  d5 <- det[det$panel == "Canonical myeloid", ]
  d5$gene <- factor(d5$gene, levels = d5$gene[order(d5$pct_all)])
  pF5B <- ggplot(d5, aes(pct_all, gene)) +
    geom_col(width = 0.68, fill = "#7f8c8d") +
    geom_text(aes(label = sprintf("%.0f%%", pct_all)), hjust = -0.18, size = 2.9) +
    scale_x_continuous(limits = c(0, 108), expand = expansion(mult = c(0, 0)),
                       breaks = seq(0, 100, 25)) +
    labs(x = "Cells with detected transcript (%)", y = NULL) + theme_e +
    theme(axis.text.y = element_text(face = "italic"), panel.grid.major.y = element_blank())
  ggsave(file.path(OUT, "Figure_5B_GSE203191_detection.png"), pF5B, width = 5.2, height = 4, dpi = 300, bg = "white")
  ggsave(file.path(OUT, "Figure_5B_GSE203191_detection.pdf"), pF5B, width = 5.2, height = 4)
  cat("已存 Figure_5B_GSE203191_detection.png／.pdf（與現有 Figure 5A forest 併成 Figure 5）\n")
}

## ---- 合併寫出 Table S10 -------------------------------------------------------
p_out <- data.frame(section = "Power (two-sample, two-sided)", item = sprintf("Cohen's d = %.1f", power_tab$cohens_d),
                    value = sprintf("%.3f", power_tab$power),
                    detail = sprintf("n = %d vs %d, alpha = %.2f", power_tab$n_control, power_tab$n_endometriosis, power_tab$alpha))
if (!is.null(det)) {
  d_out <- data.frame(section = paste0("Detection rate (", det$panel, ")"), item = det$gene,
                      value = ifelse(is.na(det$pct_all), "not in matrix", sprintf("%.1f%%", det$pct_all)),
                      detail = ifelse(is.na(det$pct_all), "",
                                      sprintf("%d of %d cells; control %.1f%%, diagnosed %.1f%%",
                                              det$cells_detected, det$n_cells, det$pct_control, det$pct_diagnosed)))
} else d_out <- NULL
s10 <- rbind(p_out, d_out)
write.table(s10, file.path(OUT, "TableS10_GSE203191_sensitivity.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.csv(power_tab, file.path(OUT, "TableS10a_power.csv"), row.names = FALSE)
if (!is.null(det)) write.csv(det, file.path(OUT, "TableS10b_detection.csv"), row.names = FALSE)
cat("\n已存 TableS10_GSE203191_sensitivity.tsv", if (is.null(det)) "（只有檢定力，偵測率缺）" else "（完整）", "\n")

## =============================================================================
cat("\n", strrep("=", 72), "\n## 3. Fig. S7：外部資料集的 class II 模組分數\n", strrep("=", 72), "\n", sep = "")

pick <- function(df, cands) { h <- intersect(cands, names(df)); if (length(h)) h[1] else NA_character_ }
panels <- list()

f130 <- find_file("GSE130435_MHC2_modulescore.csv")
if (is.na(f130)) cat("!! 找不到 GSE130435_MHC2_modulescore.csv（由 gse130435_validation.R 產生）\n") else {
  s130 <- read.csv(f130, check.names = FALSE); cat("讀取:", f130, "（", nrow(s130), "列 ）\n")
  cg <- pick(s130, c("condition", "group", "pheno")); sg <- pick(s130, c("subset", "population", "type"))
  vg <- pick(s130, c("score", "module", "MHC2"))
  if (any(is.na(c(cg, vg)))) cat("!! 欄位對不上，實際欄位：", paste(names(s130), collapse = ", "), "\n") else {
    s130$grp <- factor(ifelse(grepl("^c", s130[[cg]], ignore.case = TRUE), "Control", "Endometriosis"),
                       levels = c("Control", "Endometriosis"))
    s130$fac <- if (is.na(sg)) "GSE130435" else paste("GSE130435", s130[[sg]])
    s130$val <- s130[[vg]]
    st <- s130 %>% dplyr::group_by(fac) %>%
      dplyr::summarise(P = tryCatch(wilcox.test(val ~ grp)$p.value, error = function(e) NA_real_), .groups = "drop")
    cat("\nGSE130435 模組分數 Wilcoxon：\n"); print(as.data.frame(st), row.names = FALSE, digits = 3)
    panels$a <- list(d = s130[, c("fac", "grp", "val")], lab = st)
  }
}

f203 <- find_file("GSE203191_MHC2_modulescore.csv")
if (is.na(f203)) cat("!! 找不到 GSE203191_MHC2_modulescore.csv（由 gse203191_validation.R 產生）\n") else {
  s203 <- read.csv(f203, check.names = FALSE); cat("讀取:", f203, "（", nrow(s203), "列 ）\n")
  cg <- pick(s203, c("pheno", "condition", "group")); vg <- pick(s203, c("score", "module", "MHC2"))
  if (any(is.na(c(cg, vg)))) cat("!! 欄位對不上，實際欄位：", paste(names(s203), collapse = ", "), "\n") else {
    s203$grp <- factor(ifelse(grepl("^c", s203[[cg]], ignore.case = TRUE), "Control", "Endometriosis"),
                       levels = c("Control", "Endometriosis"))
    s203$fac <- "GSE203191 (menstrual effluent myeloid)"; s203$val <- s203[[vg]]
    st <- s203 %>% dplyr::group_by(fac) %>%
      dplyr::summarise(P = tryCatch(wilcox.test(val ~ grp)$p.value, error = function(e) NA_real_), .groups = "drop")
    cat("\nGSE203191 模組分數 Wilcoxon：\n"); print(as.data.frame(st), row.names = FALSE, digits = 3)
    panels$b <- list(d = s203[, c("fac", "grp", "val")], lab = st)
  }
}

if (length(panels)) {
  dd <- do.call(rbind, lapply(panels, function(x) x$d))
  ll <- do.call(rbind, lapply(panels, function(x) x$lab))
  ll$lab <- sprintf("Wilcoxon P = %.2f", ll$P)
  write.csv(dd, file.path(OUT, "FigS7_module_scores_v17e.csv"), row.names = FALSE)
  pS7 <- ggplot(dd, aes(grp, val)) +
    geom_boxplot(aes(fill = grp), outlier.shape = NA, alpha = 0.3, width = 0.55, color = "grey30") +
    geom_point(aes(fill = grp), shape = 21, size = 2, color = "grey15", stroke = 0.3,
               position = position_jitter(width = 0.1, height = 0, seed = 12)) +
    geom_text(data = ll, aes(x = 1.5, y = Inf, label = lab), vjust = 1.5, size = 2.8, inherit.aes = FALSE) +
    facet_wrap(~ fac, scales = "free_y", labeller = label_wrap_gen(26)) +
    scale_fill_manual(values = c(Control = "#5DADE2", Endometriosis = "#E74C3C"), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.2))) +
    labs(x = NULL, y = "Donor-level class II module score") + theme_e +
    theme(axis.text.x = element_text(angle = 15, hjust = 1))
  w <- max(5, 2.6 * length(unique(dd$fac)))
  ggsave(file.path(OUT, "Figure_S7_external_modules.png"), pS7, width = w, height = 4, dpi = 300, bg = "white")
  ggsave(file.path(OUT, "Figure_S7_external_modules.pdf"), pS7, width = w, height = 4)
  cat("\n已存 Figure_S7_external_modules.png／.pdf\n")
  cat("稿件寫「Donor-level class II module scores showed no group difference in either dataset」",
      "\n——請核對上面每個面板的 Wilcoxon P 都 > 0.05。\n")
} else cat("\n!! 兩個模組分數檔都讀不到，Fig. S7 未產生。\n")

cat("\n結束時間:", format(Sys.time()), "\n")
sink()
message("完成。請上傳 ", file.path(OUT, "v17e_log.txt"), " 與產生的 png")
