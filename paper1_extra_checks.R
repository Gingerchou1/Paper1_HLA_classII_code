## =============================================================================
## paper1_extra_checks.R — Paper 1 投稿前的兩項補強分析
##
##   A. EndoAtlas（60 位）的 class II 檢驗（含方向 A 的低多型性模組）
##   B. Huang 13 位：用分子週期重做 phase-matched 檢查
##
## 只讀 ~/scRNA_paper2/cache_s2（EndoAtlas）與 ~/scRNA_paper2/cache（Huang，Paper 2 第 1 階段），
## 不寫入任何既有資料夾。兩部分各自獨立，一部分失敗不影響另一部分。
## 用法：RStudio Console → source(file.choose(), encoding = "UTF-8")。約 10–20 分鐘。
## 跑完上傳：~/scRNA_paper2/paper1_extra_report.zip
##
## ---- 判準（看結果前鎖定，跑完不得更動）------------------------------------------
## 基因：多型性高 HIGH = HLA-DRB1、HLA-DQA1、HLA-DQB1（Paper 1 的焦點）
##       多型性低 LOW  = HLA-DRA、CD74、HLA-DMA、HLA-DMB（無相近旁系基因，不受 multi-mapper 平分影響）
## Huang（v17b，13 位）巨噬 LFC：DQB1 1.31、DQA1 1.62、DRB1 1.43、DRA 0.66
##
## A. EndoAtlas 巨噬（MΦ1-LYVE1、MΦ3-APOE、MΦ4-infiltrated、MΦ5-activated；排除 14 個 MΦ2-peritoneal）
##    每位 donor ≥ 20 個巨噬才納入（若不足 40 位，改 ≥ 10 並註明）。主模型 ~ phase3 + seqb + status。
##    A1 疾病效應（HIGH 各基因）：LFC > 0 且 padj < 0.05 ＝重現；95% CI 上限 < Huang LFC 的一半
##       ＝有資訊的未重現；其餘＝不確定。
##    A2 方向 A：LOW 模組（四基因 log2CPM 平均）以 lm 校正同樣共變項。
##       係數 > 0 且 P < 0.05 ＝上升；< 0 且 P < 0.05 ＝下降；95% CI 上限 < 0.33（Huang DRA 的一半）
##       ＝有資訊的不變；其餘＝不確定。
##    A3 donor 間變異：偏移量 = log2CPM(基因) − log2CPM(DRA)，先扣除 phase3、seqb、status 再取 SD。
##       比值 = HIGH 最小 SD ÷ 低多型性偏移（CD74、DMA、DMB）最大 SD；比值 ≥ 2 且 bootstrap 95% CI
##       下限 ≥ 1.5 ＝變異集中在多型性基因；比值 < 1.5 ＝未見；其餘＝方向一致但不確定。
##    A4 跨細胞類型指紋：巨噬 vs 內皮、巨噬 vs cDC 的殘差偏移量 Spearman。該細胞類型需 DRA ≥ 200 reads、
##       基因 ≥ 50 reads。n ≥ 20 位且 HIGH 三基因中 ≥ 2 個 ρ ≥ 0.5 ＝重現；n < 20 ＝無法評估；其餘＝未重現。
##    A5 週期：偏移量中 phase3 的 partial η²（描述，不判讀）。
##    A6 IFN-γ 模組（STAT1、IRF1、GBP1/2/4/5、TAP1、PSMB9、CXCL9、CXCL10、IDO1）：
##       係數 > 0 且 P < 0.05 ＝有 IFN-γ 上升；其餘＝與「無協調 IFN-γ 反應」一致。
##    敏感度（只報告）：不加共變項；排除 minor exclusion；只用 proliferative。
##
## B. Huang 巨噬：在 Paper 2 第 1 階段的 Myeloid compartment 內重新分群，依標記分數取巨噬群。
##    B0 把關：13 位 ~ condition 的 HIGH 三基因 LFC 皆 > 0 且與 Huang 值相差 ≤ 0.5，巨噬 700–1,700 個。
##       沒過就只列數字、不判讀（表示重建的巨噬與 Paper 1 不同）。
##    分子週期（依 Paper 2 第 1 階段 06_phase_markers_by_donor.tsv 判讀；看過標記後才定，屬探索性）：
##       secretory_like：N1、EMS3、EMS6；prolif_like：N2、N3、N4、N6、N7、EMS1、EMS2、EMS4、EMS5；N5 無法判定
##    B1 只用 prolif_like（5 vs 4）；B2 排除 N5 的 12 位 ~ mol_phase + condition；
##    B3 EMS3 改列 prolif_like（5 vs 5）；B4 prolif_like 且 NovaSeq（3 vs 4）；
##    B5 原標籤的已知週期 9 位 ~ phase_label + condition（對照 v29 的 Check 3）。
##    判讀：B1 與 B2 中 HIGH 三基因的 LFC 都 > 0，且各 ≥ B0 LFC 的一半 ＝週期配對後方向保持；
##          否則＝週期配對後減弱。P 值只報告，不判讀（樣本太少）。
## =============================================================================

options(warn = 1, stringsAsFactors = FALSE)
OUT_DIR <- Sys.getenv("P2_OUT", path.expand("~/scRNA_paper2"))
REPORT  <- file.path(OUT_DIR, "report_p1_extra")
unlink(REPORT, recursive = TRUE); dir.create(REPORT, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
LOG <- file(file.path(REPORT, "run_log.txt"), open = "wt"); sink(LOG, split = TRUE)
step <- function(x) cat("\n==== [", format(Sys.time(), "%H:%M:%S"), "] ", x, " ====\n", sep = "")
tsv  <- function(x, n) utils::write.table(x, file.path(REPORT, n), sep = "\t", quote = FALSE, row.names = FALSE)
suppressPackageStartupMessages({ library(Matrix); library(DESeq2); library(ggplot2) })
SEED <- 20261104; set.seed(SEED)

HIGH  <- c("HLA-DRB1", "HLA-DQA1", "HLA-DQB1")
LOW   <- c("HLA-DRA", "CD74", "HLA-DMA", "HLA-DMB")
OTHER <- c("HLA-DPA1", "HLA-DPB1", "CIITA", "HLA-DRB5", "HLA-DQA2", "HLA-DQB2")
IFNG  <- c("STAT1", "IRF1", "GBP1", "GBP2", "GBP4", "GBP5", "TAP1", "PSMB9", "CXCL9", "CXCL10", "IDO1")
FOCUS <- c(HIGH, LOW, OTHER, IFNG)
HUANG <- c(`HLA-DQB1` = 1.31, `HLA-DQA1` = 1.62, `HLA-DRB1` = 1.43, `HLA-DRA` = 0.66)
SUMMARY <- c("Paper 1 補強分析", format(Sys.time(), "%Y-%m-%d %H:%M"))
addsum <- function(...) SUMMARY <<- c(SUMMARY, sprintf(...))

lcpm <- function(m) log2(t(t(m) / pmax(colSums(m), 1)) * 1e6 + 1)
pbulk <- function(cts, idx, donor, min_cells) {
  dn <- donor[idx]; tb <- table(dn); keep <- names(tb)[tb >= min_cells]
  if (!length(keep)) return(NULL)
  i <- idx[dn %in% keep]; f <- factor(donor[i], levels = keep)
  as.matrix(cts[, i, drop = FALSE] %*% Matrix::t(Matrix::fac2sparse(f)))
}
fit_de <- function(m, cd, design, var, lv, tag) {
  s <- intersect(colnames(m), rownames(cd)); cd <- droplevels(cd[s, , drop = FALSE]); m <- m[, s, drop = FALSE]
  for (x in all.vars(design)) if (x != var && is.factor(cd[[x]]) && nlevels(cd[[x]]) < 2)
    design <- update(design, as.formula(paste("~ . -", x)))
  if (!all(lv %in% levels(cd[[var]])) || min(table(cd[[var]])) < 3) { cat("  ", tag, "：每組不足 3 位，略過\n"); return(NULL) }
  X <- model.matrix(design, cd)
  if (qr(X)$rank < ncol(X)) { cat("  ", tag, "：設計矩陣不滿秩，略過\n"); return(NULL) }
  keep <- rowSums(m >= 10) >= min(table(cd[[var]])) | rownames(m) %in% FOCUS
  m <- round(m[keep & rowSums(m) > 0, , drop = FALSE]); storage.mode(m) <- "integer"
  dds <- DESeqDataSetFromMatrix(m, cd, design = design)
  dds <- tryCatch(suppressMessages(DESeq(dds, quiet = TRUE)),
                  error = function(e) suppressMessages(DESeq(dds, sfType = "poscounts", quiet = TRUE)))
  r <- as.data.frame(results(dds, contrast = c(var, lv[2], lv[1]), alpha = 0.05)); r$gene <- rownames(r)
  r$ci_lo <- r$log2FoldChange - 1.96 * r$lfcSE; r$ci_hi <- r$log2FoldChange + 1.96 * r$lfcSE
  n <- table(cd[[var]])
  cat(sprintf("  %-28s %s %d vs %s %d；顯著基因 %d\n", tag, lv[1], n[lv[1]], lv[2], n[lv[2]], sum(r$padj < 0.05, na.rm = TRUE)))
  attr(r, "n") <- paste0(lv[1], " ", n[lv[1]], " vs ", lv[2], " ", n[lv[2]])
  r
}
pick <- function(r, genes, model) {
  if (is.null(r)) return(NULL)
  x <- r[match(genes, r$gene), c("gene", "baseMean", "log2FoldChange", "lfcSE", "ci_lo", "ci_hi", "pvalue", "padj")]
  x$gene <- genes; x[, -1] <- signif(x[, -1], 4); cbind(model = model, n = attr(r, "n"), x)
}
lmcoef <- function(y, d, term) {
  f <- lm(y ~ ., data = d); s <- summary(f)$coefficients
  if (!term %in% rownames(s)) return(c(est = NA, lo = NA, hi = NA, p = NA))
  ci <- unname(suppressMessages(confint(f)[term, ]))
  c(est = unname(s[term, 1]), lo = ci[1], hi = ci[2], p = unname(s[term, 4]))
}

## =============================================================================
## A. EndoAtlas
## =============================================================================
run_A <- function() {
  step("A0. 讀取 EndoAtlas")
  CACHE <- file.path(OUT_DIR, "cache_s2")
  f1 <- file.path(CACHE, "endoatlas_counts.rds"); f2 <- file.path(CACHE, "endoatlas_meta.rds")
  if (!all(file.exists(f1, f2))) stop("找不到 ", CACHE, " 的 endoatlas_counts.rds／endoatlas_meta.rds")
  cts <- readRDS(f1); meta <- readRDS(f2)
  if (ncol(cts) != nrow(meta)) stop("counts 與 metadata 的細胞數不同")
  if (!is.null(rownames(meta)) && !is.null(colnames(cts)) && !identical(colnames(cts), rownames(meta)))
    stop("counts 與 metadata 的細胞順序不同")
  cat(sprintf("%d 基因 × %d 細胞\n", nrow(cts), ncol(cts)))
  miss <- setdiff(FOCUS, rownames(cts)); if (length(miss)) cat("找不到的基因：", paste(miss, collapse = ", "), "\n")
  if (!all(c(HIGH, LOW) %in% rownames(cts))) stop("缺少 HIGH 或 LOW 基因")

  need <- c("sample", "EndometriosisStatus", "MenstrualCyclePhase", "MenstrualCyclePhase_main",
            "sequencing.batch", "Minor.exclusion.criteria.logical")
  st <- unique(data.frame(lapply(meta[, need], as.character), check.names = FALSE))
  if (anyDuplicated(st$sample)) stop("同一個 sample 對應到多組 metadata")
  rownames(st) <- st$sample
  st$status <- factor(st$EndometriosisStatus, levels = c("CTL", "Endo"))
  st$phase3 <- factor(st$MenstrualCyclePhase_main, levels = c("proliferative", "periovulatory", "secretory"))
  st$seqb   <- factor(st$sequencing.batch)
  st$minor  <- st$Minor.exclusion.criteria.logical == "TRUE"
  cat("donors：", nrow(st), "（CTL", sum(st$status == "CTL"), "／Endo", sum(st$status == "Endo"), "）\n")

  donor <- as.character(meta$sample); ref <- as.character(meta$AnnotationRefined)
  EC_LAB <- c("EC-aPCV", "EC-artery", "EC-capillary", "EC-HEV", "EC-PCV", "EC-tip")
  lin <- rep(NA_character_, length(ref))
  lin[grepl("Phi\\$[1345]-", ref)] <- "Macrophage"
  lin[ref %in% c("cDC1", "cDC2", "pre-cDC2", "DC3", "mDC")] <- "cDC"
  lin[ref %in% EC_LAB] <- "Endothelial"
  lin[ref %in% c("monocytes-CD16-", "monocytes-CD16+")] <- "Monocyte"
  cat("\n細胞數：\n"); print(table(lin, useNA = "no"))
  cnt <- as.data.frame.matrix(table(factor(donor, levels = st$sample), factor(lin, levels = c("Macrophage", "cDC", "Endothelial", "Monocyte"))))
  tsv(cbind(sample = rownames(cnt), status = as.character(st[rownames(cnt), "status"]), cnt), "A1_cells_by_donor.tsv")

  min_mac <- 20
  if (sum(cnt$Macrophage >= 20) < 40) { min_mac <- 10; cat("巨噬 ≥ 20 的 donor 不足 40 位，改用 ≥ 10\n") }
  step("A1. donor pseudobulk")
  PB <- list(Macrophage  = pbulk(cts, which(lin == "Macrophage"), donor, min_mac),
             cDC         = pbulk(cts, which(lin == "cDC"), donor, 10),
             Endothelial = pbulk(cts, which(lin == "Endothelial"), donor, 20))
  rm(cts); invisible(gc(FALSE))
  for (k in names(PB)) cat(sprintf("  %-12s donors %d\n", k, if (is.null(PB[[k]])) 0 else ncol(PB[[k]])))
  M <- PB$Macrophage; if (is.null(M) || ncol(M) < 20) stop("巨噬可用 donor 太少")
  ms <- colnames(M); nC <- sum(st[ms, "status"] == "CTL"); nE <- sum(st[ms, "status"] == "Endo")
  addsum(""); addsum("== A. EndoAtlas（巨噬 ≥ %d 個／donor：%d 位，CTL %d、Endo %d）", min_mac, length(ms), nC, nE)

  ## ---- A1 疾病效應 ----
  step("A1. 巨噬疾病效應（DESeq2 MLE）")
  cd <- st[, c("status", "phase3", "seqb")]
  R <- list(primary   = fit_de(M, cd, ~ phase3 + seqb + status, "status", c("CTL", "Endo"), "primary"),
            no_cov    = fit_de(M, cd, ~ status, "status", c("CTL", "Endo"), "no_covariates"),
            no_minor  = fit_de(M[, ms[!st[ms, "minor"]]], cd, ~ phase3 + seqb + status, "status", c("CTL", "Endo"), "no_minor_exclusion"),
            prolif    = fit_de(M[, ms[st[ms, "phase3"] %in% "proliferative"], drop = FALSE], cd, ~ seqb + status, "status", c("CTL", "Endo"), "proliferative_only"))
  foc <- do.call(rbind, lapply(names(R), function(k) pick(R[[k]], FOCUS, k)))
  tsv(foc, "A2_macrophage_classII_DE.tsv")
  allp <- R$primary[order(R$primary$pvalue), c("gene", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")]
  gz <- gzfile(file.path(REPORT, "A2_macrophage_DE_all_primary.tsv.gz"), "w")
  utils::write.table(allp, gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
  p1 <- foc[foc$model == "primary" & foc$gene %in% c(HIGH, LOW), ]
  print(p1[, c("gene", "log2FoldChange", "ci_lo", "ci_hi", "pvalue", "padj")], row.names = FALSE)
  cls <- vapply(HIGH, function(g) {
    x <- p1[p1$gene == g, ]
    if (isTRUE(x$log2FoldChange > 0 && x$padj < 0.05)) "重現"
    else if (isTRUE(x$ci_hi < 0.5 * HUANG[g])) "有資訊的未重現" else "不確定"
  }, character(1))
  a1 <- if (all(cls == "重現")) "疾病效應重現" else if (any(cls == "重現")) sprintf("部分重現（%d/3）", sum(cls == "重現")) else
        if (all(cls == "有資訊的未重現")) "有資訊的未重現" else "不確定"
  addsum("A1 疾病效應：%s（%s）", a1, paste(sprintf("%s %s：LFC %.2f [%.2f, %.2f]", sub("HLA-", "", HIGH), cls,
         p1$log2FoldChange[match(HIGH, p1$gene)], p1$ci_lo[match(HIGH, p1$gene)], p1$ci_hi[match(HIGH, p1$gene)]), collapse = "；"))

  ## ---- A2 低多型性模組（方向 A）----
  L <- lcpm(M); d0 <- data.frame(phase3 = st[ms, "phase3"], seqb = st[ms, "seqb"], status = st[ms, "status"])
  d0 <- droplevels(d0)
  lowmod <- colMeans(L[LOW, , drop = FALSE]); a2c <- lmcoef(lowmod, d0, "statusEndo")
  a2 <- if (isTRUE(a2c["est"] > 0 && a2c["p"] < 0.05)) "上升" else if (isTRUE(a2c["est"] < 0 && a2c["p"] < 0.05)) "下降" else
        if (isTRUE(a2c["hi"] < 0.33)) "有資訊的不變" else "不確定"
  addsum("A2 方向 A 低多型性模組（DRA、CD74、DMA、DMB）：%s（係數 %.2f [%.2f, %.2f]，P %.3g）", a2, a2c["est"], a2c["lo"], a2c["hi"], a2c["p"])

  ## ---- A3 donor 間變異 ----
  step("A3. 偏移量與 donor 間變異")
  OFFG <- c(HIGH, "CD74", "HLA-DMA", "HLA-DMB")
  resid_off <- function(Lm, s) {
    dd <- droplevels(data.frame(phase3 = st[s, "phase3"], seqb = st[s, "seqb"], status = st[s, "status"]))
    for (x in names(dd)) if (nlevels(dd[[x]]) < 2) dd[[x]] <- NULL
    sapply(OFFG, function(g) { y <- Lm[g, s] - Lm["HLA-DRA", s]; if (ncol(dd)) resid(lm(y ~ ., data = dd)) else y - mean(y) })
  }
  OFF <- resid_off(L, ms)
  raw_off <- sapply(OFFG, function(g) L[g, ms] - L["HLA-DRA", ms])
  reads <- sapply(c("HLA-DRA", OFFG), function(g) stats::median(M[g, ]))
  cat("各基因每位 donor 的 reads 中位數：\n"); print(round(reads))
  sdv <- apply(OFF, 2, sd)
  ratio_f <- function(O) min(apply(O[, HIGH, drop = FALSE], 2, sd)) / max(apply(O[, setdiff(OFFG, HIGH), drop = FALSE], 2, sd))
  rt <- ratio_f(OFF)
  bs <- replicate(2000, { i <- sample(nrow(OFF), replace = TRUE); ratio_f(OFF[i, , drop = FALSE]) })
  bci <- stats::quantile(bs, c(0.025, 0.975))
  a3 <- if (rt >= 2 && bci[1] >= 1.5) "變異集中在多型性基因" else if (rt < 1.5) "未見" else "方向一致但不確定"
  tsv(data.frame(gene = OFFG, residual_sd = round(sdv, 3), median_reads = round(reads[OFFG])), "A3_offset_variance.tsv")
  tsv(data.frame(sample = ms, status = as.character(st[ms, "status"]), phase3 = as.character(st[ms, "phase3"]),
                 round(raw_off, 3), check.names = FALSE), "A3_offsets_by_donor.tsv")
  addsum("A3 donor 間變異：%s（HIGH 最小 SD ÷ 低多型性最大 SD = %.2f，95%% CI %.2f–%.2f；SD：%s）", a3, rt, bci[1], bci[2],
         paste(sprintf("%s %.2f", sub("HLA-", "", OFFG), sdv), collapse = "、"))

  ## ---- A4 跨細胞類型指紋 ----
  step("A4. 跨細胞類型指紋")
  fp <- list(); a4 <- character()
  for (k in c("Endothelial", "cDC")) {
    P <- PB[[k]]; if (is.null(P)) { a4[k] <- "無法評估（無資料）"; next }
    s <- intersect(ms, colnames(P))
    s <- s[P["HLA-DRA", s] >= 200 & M["HLA-DRA", s] >= 200]
    Lk <- lcpm(P)
    rows <- lapply(OFFG, function(g) {
      ok <- s[P[g, s] >= 50 & M[g, s] >= 50]
      if (length(ok) < 5) return(data.frame(pair = paste0("Macrophage_vs_", k), gene = g, n = length(ok), rho = NA, p = NA))
      a <- resid_off(L, ok)[, g]; b <- resid_off(Lk, ok)[, g]
      ct <- suppressWarnings(cor.test(a, b, method = "spearman"))
      data.frame(pair = paste0("Macrophage_vs_", k), gene = g, n = length(ok), rho = round(unname(ct$estimate), 3), p = signif(ct$p.value, 3))
    })
    fp[[k]] <- do.call(rbind, rows); h <- fp[[k]][fp[[k]]$gene %in% HIGH, ]
    a4[k] <- if (min(h$n) < 20) sprintf("無法評估（n = %s）", paste(h$n, collapse = "/")) else
             if (sum(h$rho >= 0.5, na.rm = TRUE) >= 2) "重現" else "未重現"
    print(fp[[k]], row.names = FALSE)
  }
  tsv(do.call(rbind, fp), "A4_fingerprint.tsv")
  hh <- do.call(rbind, fp); hh <- hh[hh$gene %in% HIGH, ]
  addsum("A4 指紋：巨噬 vs 內皮 %s；巨噬 vs cDC %s（%s）", a4["Endothelial"], a4["cDC"],
         paste(sprintf("%s %s ρ %.2f n %d", sub("Macrophage_vs_", "", hh$pair), sub("HLA-", "", hh$gene), hh$rho, hh$n), collapse = "；"))

  ## ---- A5 週期 ----
  eta <- sapply(HIGH, function(g) {
    y <- raw_off[, g]; f <- lm(y ~ phase3 + seqb + status, data = d0); a <- anova(f)
    c(eta2 = a["phase3", "Sum Sq"] / (a["phase3", "Sum Sq"] + a["Residuals", "Sum Sq"]), p = a["phase3", "Pr(>F)"])
  })
  tsv(data.frame(gene = HIGH, partial_eta2 = round(eta["eta2", ], 3), p = signif(eta["p", ], 3)), "A5_phase.tsv")
  addsum("A5 週期（偏移量的 partial η²，描述）：%s", paste(sprintf("%s %.2f（P %.2g）", sub("HLA-", "", HIGH), eta["eta2", ], eta["p", ]), collapse = "、"))

  ## ---- A6 IFN-γ ----
  ig <- intersect(IFNG, rownames(L)); igm <- colMeans(L[ig, , drop = FALSE]); a6c <- lmcoef(igm, d0, "statusEndo")
  a6 <- if (isTRUE(a6c["est"] > 0 && a6c["p"] < 0.05)) "有 IFN-γ 上升" else "與「無協調 IFN-γ 反應」一致"
  addsum("A6 IFN-γ 模組（%d 基因）：%s（係數 %.2f [%.2f, %.2f]，P %.3g）", length(ig), a6, a6c["est"], a6c["lo"], a6c["hi"], a6c["p"])
  tsv(data.frame(test = c("A2_low_module", "A6_ifng_module"), rbind(round(a2c, 4), round(a6c, 4))), "A6_modules.tsv")

  ## ---- 圖 ----
  fd <- p1[p1$gene %in% c(HIGH, LOW), ]; fd$gene <- factor(fd$gene, levels = rev(c(HIGH, LOW)))
  hd <- data.frame(gene = factor(names(HUANG), levels = levels(fd$gene)), lfc = unname(HUANG))
  g1 <- ggplot(fd, aes(log2FoldChange, gene)) + geom_vline(xintercept = 0, colour = "grey60") +
    geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), width = 0.2) + geom_point(size = 2.5) +
    geom_point(data = hd, aes(lfc, gene), shape = 4, size = 3, colour = "#E45756") +
    labs(x = "log2 fold change, endometriosis vs control (95% CI)", y = NULL,
         caption = "Points: EndoAtlas macrophages. Crosses: Huang2023 (13 donors).") + theme_classic(base_size = 11)
  ggsave(file.path(REPORT, "A_forest_macrophage_classII.png"), g1, width = 6.5, height = 3.8, dpi = 200)
  od <- data.frame(gene = rep(OFFG, each = nrow(OFF)), offset = as.vector(OFF),
                   class = rep(ifelse(OFFG %in% HIGH, "High polymorphism", "Low polymorphism"), each = nrow(OFF)))
  od$gene <- factor(sub("HLA-", "", od$gene), levels = sub("HLA-", "", OFFG))
  g2 <- ggplot(od, aes(gene, offset, colour = class)) + geom_jitter(width = 0.15, height = 0, size = 1.2) +
    scale_colour_manual(values = c("High polymorphism" = "#E45756", "Low polymorphism" = "#4C78A8")) +
    labs(x = NULL, y = "Offset relative to HLA-DRA (residual, log2)", colour = NULL) + theme_classic(base_size = 11) +
    theme(legend.position = "bottom")
  ggsave(file.path(REPORT, "A_offsets_by_gene.png"), g2, width = 6, height = 4, dpi = 200)
  invisible(TRUE)
}

## =============================================================================
## B. Huang 分子週期 phase-matched
## =============================================================================
run_B <- function() {
  step("B0. 讀取 Huang（Paper 2 第 1 階段 cache）")
  suppressPackageStartupMessages({ library(Seurat); library(harmony) })
  CACHE <- file.path(OUT_DIR, "cache")
  f1 <- file.path(CACHE, "02_counts_qc.rds"); f2 <- file.path(CACHE, "03_annotation.rds")
  if (!all(file.exists(f1, f2))) stop("找不到 ", CACHE, " 的 02_counts_qc.rds／03_annotation.rds")
  X <- readRDS(f1); A <- readRDS(f2); stopifnot(identical(A$cells, colnames(X$counts)))
  cts <- X$counts; donor <- sub("_.*$", "", colnames(cts)); comp <- A$compartment
  DL <- c("EMS1", "EMS2", "EMS3", "EMS4", "EMS5", "EMS6", "N1", "N2", "N3", "N4", "N5", "N6", "N7")
  DON <- data.frame(row.names = DL, condition = factor(ifelse(grepl("^EMS", DL), "EM", "Ctrl"), levels = c("Ctrl", "EM")),
                    batch = factor(ifelse(DL %in% c("N5", "N6", "N7"), "HiSeq", "NovaSeq")),
                    phase_label = c("secretory", "proliferative", "proliferative", "proliferative", "secretory", "secretory",
                                    "secretory", "secretory", "unknown", "proliferative", "unknown", "unknown", "unknown"),
                    mol = c("prolif_like", "prolif_like", "secretory_like", "prolif_like", "prolif_like", "secretory_like",
                            "secretory_like", "prolif_like", "prolif_like", "prolif_like", NA, "prolif_like", "prolif_like"))
  if (!all(unique(donor) %in% DL)) stop("cache 裡有未知的 donor：", paste(setdiff(unique(donor), DL), collapse = ", "))

  ## 週期標記：重新列出，方便核對分子分類
  PHM <- c("MKI67", "TOP2A", "PAEP", "GPX3", "DPP4", "IGFBP1", "SPP1")
  pm <- do.call(rbind, lapply(c("Epithelial", "Stromal"), function(k) {
    P <- pbulk(cts, which(comp == k), donor, 20); if (is.null(P)) return(NULL)
    Lk <- lcpm(P); g <- intersect(PHM, rownames(Lk))
    data.frame(compartment = k, donor = colnames(Lk), phase_label = DON[colnames(Lk), "phase_label"],
               mol = DON[colnames(Lk), "mol"], round(t(Lk[g, , drop = FALSE]), 2), check.names = FALSE)
  }))
  tsv(pm, "B3_phase_markers.tsv")

  step("B1. Myeloid 重新分群，取巨噬")
  my <- which(comp == "Myeloid"); cat("Myeloid 細胞：", length(my), "\n")
  obj <- CreateSeuratObject(cts[, my], meta.data = data.frame(donor = donor[my], row.names = colnames(cts)[my]),
                            min.cells = 0, min.features = 0)
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  npcs <- min(20, ncol(obj) - 2, length(VariableFeatures(obj)) - 1)
  obj <- RunPCA(obj, npcs = npcs, verbose = FALSE)
  obj <- harmony::RunHarmony(obj, group.by.vars = "donor", verbose = FALSE)
  obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:npcs, verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.8, random.seed = SEED, verbose = FALSE)
  cl <- as.character(obj$seurat_clusters)
  MK <- list(Macrophage = c("C1QA", "C1QB", "C1QC", "APOE", "FOLR2", "CD163", "SEPP1", "SELENOP", "MS4A7"),
             Monocyte   = c("FCN1", "S100A8", "S100A9", "VCAN", "S100A12", "CD300E"),
             Neutrophil = c("CXCR2", "FCGR3B", "CMTM2", "PROK2", "CSF3R", "G0S2"),
             DC         = c("CD1C", "CLEC10A", "FCER1A", "CLEC9A", "XCR1", "LAMP3", "CCR7"),
             Mast       = c("TPSAB1", "CPA3", "KIT", "MS4A2"),
             Other      = c("CD3E", "NKG7", "MS4A1", "EPCAM", "DCN", "PECAM1"))
  d <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
  mk <- intersect(unlist(MK), rownames(d)); cls <- sort(unique(cl))
  av <- vapply(cls, function(k) Matrix::rowMeans(d[mk, cl == k, drop = FALSE]), numeric(length(mk))); rownames(av) <- mk
  z <- t(scale(t(av))); z[!is.finite(z)] <- 0
  sc <- vapply(MK, function(s) { g <- intersect(s, mk); if (!length(g)) return(rep(NA_real_, length(cls))); colMeans(z[g, , drop = FALSE]) },
               numeric(length(cls)))
  if (!is.matrix(sc)) sc <- matrix(sc, nrow = length(cls), dimnames = list(NULL, names(MK)))
  rownames(sc) <- cls; sc[is.na(sc)] <- -Inf
  o <- t(apply(sc, 1, order, decreasing = TRUE)); top <- colnames(sc)[o[, 1]]
  gap <- sc[cbind(seq_along(cls), o[, 1])] - sc[cbind(seq_along(cls), o[, 2])]
  lab <- ifelse(gap < 0.3, "Ambiguous", top); names(lab) <- cls
  ctab <- data.frame(cluster = cls, n_cells = as.integer(table(cl)[cls]), label = lab, gap = round(gap, 2), round(sc, 2), check.names = FALSE)
  print(ctab, row.names = FALSE); tsv(ctab, "B1_myeloid_clusters.tsv")
  mac <- my[lab[cl] == "Macrophage"]
  cnt <- table(factor(donor[mac], levels = DL)); print(cnt)
  tsv(data.frame(donor = DL, macrophages = as.integer(cnt), condition = DON$condition, mol = DON$mol), "B1_macrophages_by_donor.tsv")
  rm(obj, d); invisible(gc(FALSE))
  M <- pbulk(cts, mac, donor, 10); rm(cts); invisible(gc(FALSE))
  cat("巨噬總數：", length(mac), "；可用 donor：", ncol(M), "\n")

  step("B2. 把關與 phase-matched 模型")
  R <- list()
  R$B0  <- fit_de(M, DON, ~ condition, "condition", c("Ctrl", "EM"), "B0_all13")
  R$B0b <- fit_de(M, DON, ~ batch + condition, "condition", c("Ctrl", "EM"), "B0_all13_batch")
  pl <- rownames(DON)[DON$mol %in% "prolif_like"]
  R$B1 <- fit_de(M[, intersect(colnames(M), pl), drop = FALSE], DON, ~ condition, "condition", c("Ctrl", "EM"), "B1_prolif_like")
  D2 <- DON[!is.na(DON$mol), ]; D2$mol <- factor(D2$mol)
  R$B2 <- fit_de(M[, intersect(colnames(M), rownames(D2)), drop = FALSE], D2, ~ mol + condition, "condition", c("Ctrl", "EM"), "B2_mol_adjusted")
  D3 <- DON; D3$mol[rownames(D3) == "EMS3"] <- "prolif_like"; pl3 <- rownames(D3)[D3$mol %in% "prolif_like"]
  R$B3 <- fit_de(M[, intersect(colnames(M), pl3), drop = FALSE], D3, ~ condition, "condition", c("Ctrl", "EM"), "B3_prolif_EMS3")
  pl4 <- intersect(pl, rownames(DON)[DON$batch == "NovaSeq"])
  R$B4 <- fit_de(M[, intersect(colnames(M), pl4), drop = FALSE], DON, ~ condition, "condition", c("Ctrl", "EM"), "B4_prolif_NovaSeq")
  D5 <- DON[DON$phase_label != "unknown", ]; D5$phase_label <- factor(D5$phase_label)
  R$B5 <- fit_de(M[, intersect(colnames(M), rownames(D5)), drop = FALSE], D5, ~ phase_label + condition, "condition", c("Ctrl", "EM"), "B5_label_adjusted")
  tab <- do.call(rbind, lapply(names(R), function(k) pick(R[[k]], c(HIGH, LOW, "HLA-DQA2", "CIITA"), k)))
  tsv(tab, "B2_phase_checks.tsv")
  print(tab[tab$gene %in% HIGH, c("model", "n", "gene", "log2FoldChange", "pvalue")], row.names = FALSE)

  g0 <- tab[tab$model == "B0" & tab$gene %in% HIGH, ]; g0 <- g0[match(HIGH, g0$gene), ]
  gate <- nrow(g0) == 3 && all(!is.na(g0$log2FoldChange)) && all(g0$log2FoldChange > 0) && all(abs(g0$log2FoldChange - HUANG[HIGH]) <= 0.5) && length(mac) >= 700 && length(mac) <= 1700
  addsum(""); addsum("== B. Huang 分子週期 phase-matched")
  addsum("B0 把關：%s（巨噬 %d 個；13 位 LFC %s；Paper 1 為 DRB1 1.43、DQA1 1.62、DQB1 1.31）", if (gate) "通過" else "未通過",
         length(mac), paste(sprintf("%s %.2f", sub("HLA-", "", HIGH), g0$log2FoldChange), collapse = "、"))
  hold <- function(k) {
    x <- tab[tab$model == k & tab$gene %in% HIGH, ]; if (nrow(x) < 3) return(NA)
    x <- x[match(HIGH, x$gene), ]; all(x$log2FoldChange > 0) && all(x$log2FoldChange >= 0.5 * g0$log2FoldChange)
  }
  vb <- if (!gate) "不判讀（重建的巨噬與 Paper 1 不一致）" else if (isTRUE(hold("B1")) && isTRUE(hold("B2"))) "週期配對後方向保持" else "週期配對後減弱"
  addsum("判讀：%s", vb)
  for (k in c("B1", "B2", "B3", "B4", "B5")) {
    x <- tab[tab$model == k & tab$gene %in% HIGH, ]
    if (!nrow(x)) { addsum("  %s：無法估計", k); next }
    x <- x[match(HIGH, x$gene), ]
    addsum("  %s（%s）：%s", k, x$n[1], paste(sprintf("%s %.2f（P %.2g）", sub("HLA-", "", HIGH), x$log2FoldChange, x$pvalue), collapse = "、"))
  }
  ## DQA2 讀段狀態：週期配對後兩組的組成
  sh <- 100 * M["HLA-DQA2", ] / pmax(M["HLA-DQA1", ] + M["HLA-DQA2", ], 1)
  ds <- data.frame(donor = colnames(M), condition = DON[colnames(M), "condition"], mol = DON[colnames(M), "mol"],
                   batch = DON[colnames(M), "batch"], DQA2_share_pct = round(sh, 2), status = ifelse(sh > 20, "high", "low"))
  tsv(ds, "B4_DQA2_status_by_donor.tsv")
  x <- ds[ds$mol %in% "prolif_like", ]
  addsum("  prolif_like 的 DQA2 狀態：Ctrl high %d／low %d；EM high %d／low %d",
         sum(x$condition == "Ctrl" & x$status == "high"), sum(x$condition == "Ctrl" & x$status == "low"),
         sum(x$condition == "EM" & x$status == "high"), sum(x$condition == "EM" & x$status == "low"))
  invisible(TRUE)
}

okA <- tryCatch({ run_A(); TRUE }, error = function(e) { cat("\n!! A 部分失敗：", conditionMessage(e), "\n"); addsum(""); addsum("A 部分失敗：%s", conditionMessage(e)); FALSE })
okB <- tryCatch({ run_B(); TRUE }, error = function(e) { cat("\n!! B 部分失敗：", conditionMessage(e), "\n"); addsum(""); addsum("B 部分失敗：%s", conditionMessage(e)); FALSE })
addsum(""); addsum("注意：A 的方向 A 舊腳本（gse266265_validation.R）若曾看過結果，這次不算盲測，稿件要照實寫。")
writeLines(SUMMARY, file.path(REPORT, "00_SUMMARY.txt")); cat("\n", paste(SUMMARY, collapse = "\n"), "\n", sep = "")
capture.output(sessionInfo(), file = file.path(REPORT, "session_info.txt"))
sink(); close(LOG)
zf <- file.path(OUT_DIR, "paper1_extra_report.zip"); zc <- Sys.which("zip")
if (nzchar(zc)) {
  old <- setwd(OUT_DIR); if (file.exists(zf)) file.remove(zf)
  utils::zip(basename(zf), "report_p1_extra", flags = "-r9Xq", zip = zc); setwd(old)
  cat("完成。請上傳：", zf, "\n")
} else cat("完成，請把這個資料夾壓縮後上傳：", REPORT, "\n")
