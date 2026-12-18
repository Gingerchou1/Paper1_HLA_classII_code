## =============================================================================
## Paper 2 第 1 階段：內皮訊號分流（Huang2023 13 位 donor）
##
## 要回答的問題：
##   先前 eutopic 內皮的 SERPINE1／PLAUR／VEGFA／ADM 訊號，是疾病訊號，還是
##   定序批次、基因名稱、組織處理壓力、ambient RNA 或週期造成的？
##
## 判斷標準在看結果之前就定好（見下方 CRITERIA 區塊與專案紀錄
## claude/Paper2_audit_record.md），跑完不得更動。
##
## 用法（RStudio）：
##   source("paper2_s1_endothelial_triage.R")
## 預估 1–2 小時（尚未在真實資料上量過），大部分是 doublet 偵測與整合。
## 中斷後重跑會從 cache 接續。
##
## 跑完請上傳：~/scRNA_paper2/paper2_s1_report.zip
##
## 這支腳本刻意不用任何舊物件，只讀 13 位 donor 的原始矩陣，也不寫入舊資料夾。
## =============================================================================

options(warn = 1, stringsAsFactors = FALSE)

## ---- 路徑（環境變數只有測試時才會用到）---------------------------------------
DATA_DIR   <- Sys.getenv("P2_DATA",   "/Users/ycchou/Documents/endometriosis_analysis/data/GSE214411")
OUT_DIR    <- Sys.getenv("P2_OUT",    path.expand("~/scRNA_paper2"))
PAPER1_DIR <- Sys.getenv("P2_PAPER1", "/Users/ycchou/Documents/scRNA")

CACHE  <- file.path(OUT_DIR, "cache")
REPORT <- file.path(OUT_DIR, "report")
dir.create(CACHE,  recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT, recursive = TRUE, showWarnings = FALSE)

## 畫面與檔案同時留紀錄；失敗時訊息不會只留在畫面上
while (sink.number() > 0) sink()     # 上一次中斷留下的 sink 先關掉
LOG <- file(file.path(REPORT, "run_log.txt"), open = "wt")
sink(LOG, split = TRUE)

say  <- function(...) cat(sprintf(...), "\n", sep = "")
step <- function(x) cat("\n==== [", format(Sys.time(), "%H:%M:%S"), "] ", x, " ====\n", sep = "")

## 先寫暫存檔再改名，中斷時不會留下半成品被當成完成
save_atomic <- function(obj, path) {
  tmp <- paste0(path, ".tmp")
  saveRDS(obj, tmp)
  stopifnot(file.size(tmp) > 0)
  file.rename(tmp, path)
  invisible(path)
}
write_tsv <- function(x, name, row.names = FALSE) {
  utils::write.table(x, file.path(REPORT, name), sep = "\t", quote = FALSE,
                     row.names = row.names, col.names = TRUE)
}

## ---- 事前鎖定的設定 ---------------------------------------------------------
SEED <- 20261102
set.seed(SEED)

## 13 位 donor：批次與週期沿用 Paper 1 Table S5（看結果前就固定）
DONORS <- data.frame(
  label = c("EMS1","EMS2","EMS3","EMS4","EMS5","EMS6","N1","N2","N3","N4","N5","N6","N7"),
  file_label = c("EMS1","EMS2","EMS3","EMS4","EMS5","EMS6","N1","N2","N3","N4","N-5","N-6","N-7"),
  gsm = c("GSM6605431","GSM6605432","GSM6605433","GSM6605434","GSM6605435","GSM6605436",
          "GSM6605437","GSM6605438","GSM6605439","GSM6605440",
          "GSM7277296","GSM7277297","GSM7277298"),
  condition = c(rep("EM", 6), rep("Ctrl", 7)),
  batch = c(rep("NovaSeq_batch1", 10), rep("HiSeq_batch2", 3)),
  phase = c("secretory","proliferative","proliferative","proliferative","secretory","secretory",
            "secretory","secretory","unknown","proliferative","unknown","unknown","unknown")
)
rownames(DONORS) <- DONORS$label

## QC 與 Paper 1 重建版相同
QC_MIN_FEAT <- 200; QC_MAX_FEAT <- 7500; QC_MAX_MT <- 20
MIN_CELLS_PER_DONOR <- 20    # 某 compartment 少於這個細胞數的 donor 不進 pseudobulk

## 焦點基因：先前訊號＋mIHC panel
PRIMARY_GENE <- "SERPINE1"
FOCUS_GENES  <- c("SERPINE1","VEGFA","PLAUR","ADM","CAV1","CAV2")

## 組織處理／壓力程式（刻意不含焦點基因，避免循環論證）
IEG_SET <- c("FOS","FOSB","JUN","JUNB","ATF3","EGR1","IER2","IER3","DUSP1","NR4A1",
             "ZFP36","SOCS3","KLF4","KLF6","HSPA1A","HSPA1B","DNAJB1","NFKBIA")
HYPOXIA_SET <- c("NDRG1","BNIP3","BNIP3L","DDIT4","SLC2A1","SLC2A3","PFKFB3","PFKFB4",
                 "EGLN3","ANKRD37","P4HA1","KDM3A")

## ambient 估計用的「內皮不該表現」基因
AMBIENT_GENES <- c("DCN","LUM","COL1A1","COL1A2","COL3A1","EPCAM","KRT8","KRT18","KRT19")

## 週期標記（只列表，協助判讀 N3、N5–N7 的 unknown）
PHASE_MARKERS <- c("MKI67","TOP2A","PAEP","DPP4","GPX3","SPP1","IGFBP1","PRL")

## compartment 標記
MARKERS <- list(
  Endothelial  = c("PECAM1","VWF","CDH5","CLDN5","EMCN"),
  Lymphatic    = c("LYVE1","PROX1","CCL21"),
  Mural        = c("RGS5","NOTCH3","MCAM","ACTA2","MYH11","TAGLN"),
  Stromal      = c("DCN","LUM","COL1A1","COL3A1","PDGFRA"),
  Epithelial   = c("EPCAM","KRT8","KRT18","KRT19","CDH1"),
  TNK          = c("CD3D","CD3E","NKG7","GNLY","KLRD1"),
  Myeloid      = c("CD68","CD14","LYZ","C1QA","FCER1G"),
  OtherImmune  = c("MS4A1","CD79A","MZB1","TPSAB1")
)
TEST_COMPARTMENTS <- c("Endothelial","Mural","Stromal","Epithelial","TNK","Myeloid")
NONVASCULAR       <- c("Stromal","Epithelial","TNK","Myeloid")

## CRITERIA：事前鎖定，跑完不得更動
CRIT <- list(
  c1_padj = 0.05, c1_lfc = 1.0,       # C1 主要對比 4v6：SERPINE1 上升
  c2_max_nonsig = 1,                  # C2 剔除任一 donor：方向全同，名目 P ≥ 0.05 最多一次
  c3_ambient_share = 0.25,            # C3 ambient 可解釋的比例，兩組中位數都要低於此值
  c4_retain = 0.5,                    # C4 校正壓力分數後保留至少一半效應，且 P < 0.05
  c4_global_lfc = 0.5, c4_global_n = 3, # 非血管 compartment 中 ≥3 個壓力基因中位 LFC > 0.5 視為全樣本壓力
  c5_retain = 0.5                     # C5 校正週期後同方向，且保留至少一半效應
)

## ---- 0. 預檢 -----------------------------------------------------------------
step("0. 預檢")
need <- c("Seurat","harmony","Matrix","scDblFinder","SingleCellExperiment","DESeq2","ggplot2")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("缺少套件：", paste(miss, collapse = ", "),
                       "\n請先安裝後重跑（Bioconductor 套件用 BiocManager::install）。")
suppressPackageStartupMessages({
  library(Matrix); library(Seurat); library(ggplot2)
  library(SingleCellExperiment); library(DESeq2)
})
say("Seurat %s｜DESeq2 %s｜harmony %s｜scDblFinder %s",
    packageVersion("Seurat"), packageVersion("DESeq2"),
    packageVersion("harmony"), packageVersion("scDblFinder"))

paths <- function(i) {
  d <- file.path(DATA_DIR, DONORS$gsm[i]); pre <- paste0(DONORS$gsm[i], "_", DONORS$file_label[i], "_")
  c(mtx = file.path(d, paste0(pre, "matrix.mtx.gz")),
    bc  = file.path(d, paste0(pre, "barcodes.tsv.gz")),
    fe  = file.path(d, paste0(pre, "features.tsv.gz")))
}
bad <- character(0)
for (i in seq_len(nrow(DONORS))) for (f in paths(i)) {
  ok <- file.exists(f) && !inherits(try(readBin(f, "raw", 16), silent = TRUE), "try-error")
  if (!ok) bad <- c(bad, f)
}
if (length(bad)) stop("讀不到以下檔案：\n", paste(bad, collapse = "\n"))
say("13 位 donor、39 個原始檔都讀得到")

## ---- 1. 兩個參考版本的基因表比較 ---------------------------------------------
step("1. 比較 13 位 donor 的基因表")
read_features <- function(i) {
  fe <- utils::read.delim(gzfile(paths(i)["fe"]), header = FALSE, quote = "")
  if (ncol(fe) < 2 || !all(grepl("^ENS", fe[[1]])))
    stop(DONORS$label[i], " 的 features 第一欄不是 Ensembl ID，無法依 ID 合併")
  colnames(fe)[1:2] <- c("id", "symbol")
  fe$id <- sub("\\.\\d+", "", fe$id)      # 萬一帶版本號（ENSG….5）
  fe$type <- if (ncol(fe) >= 3) fe[[3]] else "Gene Expression"
  fe[, c("id", "symbol", "type")]
}
FEAT <- lapply(seq_len(nrow(DONORS)), read_features); names(FEAT) <- DONORS$label
key  <- vapply(FEAT, function(f) paste(f$id, f$symbol, collapse = "|"), "")
say("基因表種類數：%d", length(unique(key)))
fs <- data.frame(donor = DONORS$label, batch = DONORS$batch,
                 n_features = vapply(FEAT, nrow, 1L), table_group = match(key, unique(key)))
write_tsv(fs, "01_feature_tables_by_donor.tsv"); print(fs, row.names = FALSE)
g <- split(DONORS$label, match(key, unique(key)))
if (length(g) == 1) {
  say("13 位 donor 的基因表完全相同：不存在改名問題，只剩 N5–N7 的批次差異要處理")
} else if (!any(vapply(g, function(x) setequal(x, c("N5","N6","N7")), TRUE))) {
  say("!! 注意：基因表分組不是 N5–N7 對其餘十位，請看 01_feature_tables_by_donor.tsv")
}

fe3 <- FEAT[["N1"]]; fe4 <- FEAT[["N5"]]
fe3 <- fe3[fe3$type == "Gene Expression", ]; fe4 <- fe4[fe4$type == "Gene Expression", ]
both <- intersect(fe3$id, fe4$id)
s3 <- fe3$symbol[match(both, fe3$id)]; s4 <- fe4$symbol[match(both, fe4$id)]
renamed <- data.frame(id = both[s3 != s4], symbol_e93 = s3[s3 != s4], symbol_e98 = s4[s3 != s4])
only3 <- fe3[!fe3$id %in% fe4$id, c("id", "symbol")]
only4 <- fe4[!fe4$id %in% fe3$id, c("id", "symbol")]
write_tsv(renamed, "01_renamed_genes_e93_vs_e98.tsv")
only_tab <- rbind(data.frame(id = only3$id, symbol = only3$symbol, only_in = rep("N1_table", nrow(only3))),
                  data.frame(id = only4$id, symbol = only4$symbol, only_in = rep("N5_table", nrow(only4))))
write_tsv(only_tab, "01_ref_specific_genes.tsv")
say("N1 與 N5 基因表：共有 ID %d；同 ID 不同名稱 %d；只在 N1 %d；只在 N5 %d",
    length(both), nrow(renamed), nrow(only3), nrow(only4))

## 判斷實際用的是哪一版參考：基因數與命名風格（CTGF／CCN2、舊式 RP 名稱）
sent <- do.call(rbind, lapply(c("N1", "N5"), function(d) {
  f <- FEAT[[d]][FEAT[[d]]$type == "Gene Expression", ]
  data.frame(table = d, n_genes = nrow(f), has_CTGF = "CTGF" %in% f$symbol, has_CCN2 = "CCN2" %in% f$symbol,
             has_HIST1H4C = "HIST1H4C" %in% f$symbol, has_H4C3 = "H4C3" %in% f$symbol,
             n_RP_style_names = sum(grepl("^RP[0-9]+-", f$symbol)))
}))
write_tsv(sent, "01_reference_fingerprint.tsv"); print(sent, row.names = FALSE)
chk <- renamed[renamed$symbol_e93 %in% c("CTGF","CYR61","WARS","H2AFZ"), ]
if (nrow(chk)) print(chk, row.names = FALSE)

## 基因鍵：一律用 Ensembl ID 對齊；基因表相同時這一步不改變任何結果
all_ids <- union(fe3$id, fe4$id)
disp    <- fe3$symbol[match(all_ids, fe3$id)]
disp[is.na(disp)] <- fe4$symbol[match(all_ids[is.na(disp)], fe4$id)]
disp <- make.unique(gsub("_", "-", disp))
GENES <- data.frame(id = all_ids, gene = disp,
                    in_e93 = all_ids %in% fe3$id, in_e98 = all_ids %in% fe4$id)
GENES$both_refs <- GENES$in_e93 & GENES$in_e98
rownames(GENES) <- GENES$gene

## 順帶查 Paper 1 的 DEG 表裡有沒有這批改名基因（只回報，不改任何檔）
if (dir.exists(PAPER1_DIR)) {
  tabs <- list.files(PAPER1_DIR, pattern = "TableS[13].*\\.csv$", recursive = TRUE, full.names = TRUE)
  tabs <- tabs[!grepl("ARCHIVE|github_release", tabs)]
  hit <- list()
  affected <- unique(c(renamed$symbol_e93, renamed$symbol_e98, only3$symbol, only4$symbol))
  for (f in tabs) {
    x <- try(utils::read.csv(f, check.names = FALSE), silent = TRUE)
    if (inherits(x, "try-error")) next
    cols <- c(list(rownames(x)), x[vapply(x, is.character, TRUE)])
    h <- unique(unlist(lapply(cols, function(v) intersect(v, affected))))
    if (length(h)) hit[[f]] <- data.frame(file = sub(paste0(PAPER1_DIR, "/"), "", f, fixed = TRUE), gene = h)
  }
  res <- if (length(hit)) do.call(rbind, hit) else data.frame(file = character(0), gene = character(0))
  write_tsv(res, "01_paper1_tables_vs_renamed_genes.tsv")
  say("Paper 1 表格查了 %d 個，含改名／單一版本基因者 %d 筆", length(tabs), nrow(res))
}

## ---- 2. 讀取、QC、去 doublet、依 Ensembl ID 合併 -----------------------------
step("2. 讀取與 QC（scDblFinder 每位 donor 各跑一次）")
f_counts <- file.path(CACHE, "02_counts_qc.rds")
if (file.exists(f_counts)) {
  say("使用 cache：%s", f_counts); X <- readRDS(f_counts)
} else {
  mats <- list(); qc <- list()
  for (i in seq_len(nrow(DONORS))) {
    lab <- DONORS$label[i]; p <- paths(i)
    m  <- as(Matrix::readMM(p["mtx"]), "CsparseMatrix")
    fe <- FEAT[[lab]]
    bc <- readLines(gzfile(p["bc"]))
    if (nrow(m) != nrow(fe) || ncol(m) != length(bc)) stop(lab, "：矩陣與 features／barcodes 維度不合")
    keep <- fe$type == "Gene Expression"
    m <- m[keep, , drop = FALSE]; fe <- fe[keep, ]
    rownames(m) <- fe$id; colnames(m) <- paste(lab, bc, sep = "_")
    n0 <- ncol(m)

    mt <- grepl("^MT-", fe$symbol)
    nf <- Matrix::colSums(m > 0); nc <- Matrix::colSums(m)
    pm <- 100 * Matrix::colSums(m[mt, , drop = FALSE]) / pmax(nc, 1)
    pass <- nf > QC_MIN_FEAT & nf < QC_MAX_FEAT & pm < QC_MAX_MT
    m <- m[, pass, drop = FALSE]; n1 <- ncol(m)

    set.seed(SEED + i)
    sce <- SingleCellExperiment(list(counts = m))
    sce <- scDblFinder::scDblFinder(sce, verbose = FALSE)
    single <- sce$scDblFinder.class == "singlet"
    m <- m[, single, drop = FALSE]; n2 <- ncol(m)
    rm(sce); gc(FALSE)

    ## 重排到共同的 Ensembl ID 空間
    idx <- match(rownames(m), all_ids)
    tm  <- as(m, "TsparseMatrix")
    mats[[lab]] <- Matrix::sparseMatrix(i = idx[tm@i + 1L], j = tm@j + 1L, x = tm@x,
                                        dims = c(length(all_ids), ncol(m)),
                                        dimnames = list(all_ids, colnames(m)))
    qc[[lab]] <- data.frame(donor = lab, raw = n0, after_qc = n1, singlet = n2,
                            med_nFeature = median(nf[pass]), med_pct_mt = round(median(pm[pass]), 2))
    say("  %-5s %6d → QC %6d → singlet %6d", lab, n0, n1, n2)
  }
  X <- list(counts = do.call(cbind, mats), qc = do.call(rbind, qc))
  rownames(X$counts) <- GENES$gene[match(rownames(X$counts), GENES$id)]
  save_atomic(X, f_counts)
}
write_tsv(X$qc, "02_qc_by_donor.tsv"); print(X$qc, row.names = FALSE)
cell_donor <- sub("_.*$", "", colnames(X$counts))

## ---- 3. 整合與 compartment 註釋（Harmony 只為註釋，不做任何統計）-------------
step("3. 整合與 compartment 註釋")
f_obj <- file.path(CACHE, "03_annotation.rds")
if (file.exists(f_obj)) {
  say("使用 cache：%s", f_obj); A <- readRDS(f_obj)
} else {
  meta <- data.frame(donor = cell_donor, row.names = colnames(X$counts))
  meta$condition <- DONORS[meta$donor, "condition"]; meta$batch <- DONORS[meta$donor, "batch"]
  obj <- CreateSeuratObject(counts = X$counts, meta.data = meta, min.cells = 0, min.features = 0)
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
  ## 只存在單一版本的基因不能進 HVG，否則會直接變成批次軸
  VariableFeatures(obj) <- intersect(VariableFeatures(obj), GENES$gene[GENES$both_refs])
  obj <- ScaleData(obj, verbose = FALSE)
  npcs <- min(30, ncol(obj) - 2, length(VariableFeatures(obj)) - 1)
  obj <- RunPCA(obj, npcs = npcs, verbose = FALSE)
  obj <- harmony::RunHarmony(obj, group.by.vars = "donor", verbose = FALSE)
  obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:npcs, verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.5, random.seed = SEED, verbose = FALSE)
  obj <- RunUMAP(obj, reduction = "harmony", dims = 1:npcs, seed.use = SEED, verbose = FALSE)

  cl <- as.character(obj$seurat_clusters)
  d  <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
  mk <- intersect(unlist(MARKERS), rownames(d))
  if (length(mk) < 20) stop("標記基因只找到 ", length(mk), " 個，基因鍵可能有誤")
  cls <- sort(unique(cl))
  av <- vapply(cls, function(k) Matrix::rowMeans(d[mk, cl == k, drop = FALSE]), numeric(length(mk)))
  rownames(av) <- mk
  z <- t(scale(t(av))); z[!is.finite(z)] <- 0
  sc <- vapply(MARKERS, function(s) colMeans(z[intersect(s, mk), , drop = FALSE]), numeric(length(cls)))
  rownames(sc) <- cls
  o   <- t(apply(sc, 1, order, decreasing = TRUE))
  top <- colnames(sc)[o[, 1]]
  gap <- sc[cbind(seq_along(cls), o[, 1])] - sc[cbind(seq_along(cls), o[, 2])]
  ## 第一、二名差距太小的 cluster 多為 doublet 或過渡態，排除
  label <- ifelse(gap < 0.3, "Ambiguous", top); names(label) <- cls
  tab <- data.frame(cluster = cls, n_cells = as.integer(table(cl)[cls]),
                    label = label, top = top, second = colnames(sc)[o[, 2]],
                    gap = round(gap, 2), round(sc, 2), check.names = FALSE)
  write_tsv(tab, "03_cluster_annotation.tsv")
  A <- list(cluster = cl, compartment = unname(label[cl]),
            umap = Embeddings(obj, "umap")[, 1:2], cluster_table = tab, cells = colnames(obj))
  save_atomic(A, f_obj); rm(obj, d); gc(FALSE)
}
stopifnot(identical(A$cells, colnames(X$counts)))
print(A$cluster_table[, c("cluster","n_cells","label","second","gap")], row.names = FALSE)
comp <- A$compartment
cnt <- as.data.frame.matrix(table(cell_donor, comp))
cnt <- cnt[DONORS$label, , drop = FALSE]
write_tsv(cbind(donor = rownames(cnt), cnt), "03_cells_by_donor_compartment.tsv")
print(cnt)

p <- ggplot(data.frame(A$umap, comp = comp), aes(.data[[colnames(A$umap)[1]]], .data[[colnames(A$umap)[2]]], colour = comp)) +
  geom_point(size = 0.05) + guides(colour = guide_legend(override.aes = list(size = 3))) +
  labs(x = "UMAP 1", y = "UMAP 2", colour = NULL) + theme_classic(base_size = 11)
ggsave(file.path(REPORT, "03_umap_compartment.png"), p, width = 7, height = 5.5, dpi = 150)

## ---- 4. donor × compartment pseudobulk ---------------------------------------
step("4. donor pseudobulk")
pb_sum <- function(cells) {
  dn <- cell_donor[cells]
  use <- intersect(DONORS$label, names(which(table(dn) >= MIN_CELLS_PER_DONOR)))
  if (!length(use)) return(NULL)
  m <- vapply(use, function(d) Matrix::rowSums(X$counts[, cells[dn == d], drop = FALSE]),
              numeric(nrow(X$counts)))
  rownames(m) <- rownames(X$counts); m
}
PB <- lapply(TEST_COMPARTMENTS, function(k) pb_sum(which(comp == k)))
names(PB) <- TEST_COMPARTMENTS
for (k in names(PB)) say("  %-12s donors %d", k, if (is.null(PB[[k]])) 0L else ncol(PB[[k]]))
if (is.null(PB$Endothelial)) stop("沒有任何 donor 有足夠內皮細胞，請看 03_cluster_annotation.tsv")

## ---- 5. 差異分析（MLE log2FC，不 shrink）--------------------------------------
fit_de <- function(mat, samples, design = ~condition, drop_ref_specific = TRUE,
                   coef_contrast = c("condition", "EM", "Ctrl"), keep_gene = NULL) {
  samples <- intersect(samples, colnames(mat))
  cd <- DONORS[samples, , drop = FALSE]
  cd$condition <- factor(cd$condition, levels = c("Ctrl", "EM"))
  cd$batch <- factor(cd$batch)
  extra <- attr(design, "cd")
  if (!is.null(extra)) for (n in names(extra)) cd[[n]] <- extra[[n]][samples]
  min_n <- min(table(cd[[coef_contrast[1]]]))
  if (nrow(cd) < 4 || min_n < 2) return(NULL)
  m <- mat[, samples, drop = FALSE]
  if (drop_ref_specific) m <- m[GENES[rownames(m), "both_refs"], , drop = FALSE]
  keep <- rowSums(m >= 10) >= min_n
  if (!is.null(keep_gene)) keep <- keep | rownames(m) %in% keep_gene
  m <- round(m[keep & rowSums(m) > 0, , drop = FALSE])
  storage.mode(m) <- "integer"
  dds <- DESeqDataSetFromMatrix(m, cd, design = design)
  dds <- tryCatch(suppressMessages(DESeq(dds, quiet = TRUE)),
                  error = function(e) suppressMessages(DESeq(dds, sfType = "poscounts", quiet = TRUE)))
  r <- as.data.frame(results(dds, contrast = coef_contrast, alpha = 0.05))
  r$gene <- rownames(r)
  r[, c("gene", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")]
}

ctrl_all <- DONORS$label[DONORS$condition == "Ctrl"]
em_all   <- DONORS$label[DONORS$condition == "EM"]
SETS <- list(
  `4v6_primary` = c(setdiff(ctrl_all, c("N5","N6","N7")), em_all),  # 單一平台
  `7v6`         = c(ctrl_all, em_all),
  `6v6_noN3`    = c(setdiff(ctrl_all, "N3"), em_all)                # 當初 386 基因的樣本組成
)

step("5. 差異分析")
f_de <- file.path(CACHE, "05_de.rds")
if (file.exists(f_de)) {
  say("使用 cache：%s", f_de); DE <- readRDS(f_de)
} else {
  DE <- list()
  for (s in names(SETS)) for (k in names(PB)) {
    if (is.null(PB[[k]])) next
    say("  %s｜%s", s, k)
    DE[[s]][[k]] <- fit_de(PB[[k]], SETS[[s]], drop_ref_specific = s != "4v6_primary",
                           keep_gene = FOCUS_GENES)
  }
  ## 不牽涉疾病的批次對照：對照組內 N5–N7 對 N1–N4
  say("  control_batch｜N5–N7 vs N1–N4")
  DE$control_batch <- lapply(PB, function(m) {
    if (is.null(m)) return(NULL)
    fit_de(m, ctrl_all, design = ~batch, coef_contrast = c("batch", "HiSeq_batch2", "NovaSeq_batch1"),
           keep_gene = FOCUS_GENES)
  })
  save_atomic(DE, f_de)
}
sig_n <- function(r) if (is.null(r)) NA_integer_ else sum(r$padj < 0.05, na.rm = TRUE)
summ <- do.call(rbind, lapply(names(DE), function(s) data.frame(
  contrast = s, compartment = names(DE[[s]]),
  n_sig = vapply(DE[[s]], sig_n, 1L),
  up = vapply(DE[[s]], function(r) if (is.null(r)) NA_integer_ else sum(r$padj < 0.05 & r$log2FoldChange > 0, na.rm = TRUE), 1L),
  genes_tested = vapply(DE[[s]], function(r) if (is.null(r)) NA_integer_ else nrow(r), 1L))))
write_tsv(summ, "05_de_counts.tsv"); print(summ, row.names = FALSE)
for (s in names(DE)) for (k in names(DE[[s]])) if (!is.null(DE[[s]][[k]])) {
  r <- DE[[s]][[k]]; r <- r[order(r$pvalue), ]
  utils::write.csv(r, gzfile(file.path(REPORT, sprintf("05_DE_%s_%s.csv.gz", s, k))), row.names = FALSE)
}

focus <- do.call(rbind, lapply(names(DE), function(s) do.call(rbind, lapply(names(DE[[s]]), function(k) {
  r <- DE[[s]][[k]]; if (is.null(r)) return(NULL)
  x <- r[match(FOCUS_GENES, r$gene), ]; x$gene <- FOCUS_GENES
  cbind(contrast = s, compartment = k, x)
}))))
write_tsv(focus, "05_focus_genes_all_contrasts.tsv")
print(focus[focus$compartment %in% c("Endothelial", "Mural"), ], row.names = FALSE, digits = 3)

top40 <- DE$`4v6_primary`$Endothelial
top40 <- top40[order(top40$pvalue), ][seq_len(min(40, nrow(top40))), ]
write_tsv(top40, "05_top40_endothelial_4v6.tsv")

## ---- 6. 每位 donor 的實際數值 -------------------------------------------------
step("6. donor 層級數值與細胞層級分布")
lcpm <- function(m) log2(t(t(m) / pmax(colSums(m), 1)) * 1e6 + 1)
LC <- lapply(PB, function(m) if (is.null(m)) NULL else lcpm(m))
perdonor <- do.call(rbind, lapply(names(LC), function(k) {
  m <- LC[[k]]; if (is.null(m)) return(NULL)
  g <- intersect(FOCUS_GENES, rownames(m))
  d <- expand.grid(gene = g, donor = colnames(m), stringsAsFactors = FALSE)
  d$log2cpm <- m[cbind(d$gene, d$donor)]
  d$compartment <- k; d$condition <- DONORS[d$donor, "condition"]; d$batch <- DONORS[d$donor, "batch"]; d
}))
write_tsv(perdonor, "06_focus_genes_by_donor.tsv")
pp <- perdonor[perdonor$compartment %in% c("Endothelial", "Mural", "Stromal"), ]
p <- ggplot(pp, aes(condition, log2cpm, colour = condition, shape = batch)) +
  geom_jitter(width = 0.12, height = 0, size = 2) +
  facet_grid(compartment ~ gene, scales = "free_y") +
  scale_colour_manual(values = c(Ctrl = "#4C78A8", EM = "#E45756")) +
  labs(x = NULL, y = "log2(CPM + 1)", colour = NULL, shape = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom", panel.grid = element_blank())
ggsave(file.path(REPORT, "06_focus_genes_by_donor.png"), p, width = 11, height = 6.5, dpi = 150)

ec_cells <- which(comp == "Endothelial")
ec_det <- do.call(rbind, lapply(intersect(FOCUS_GENES, rownames(X$counts)), function(g) {
  v <- X$counts[g, ec_cells]; dn <- cell_donor[ec_cells]
  do.call(rbind, lapply(intersect(DONORS$label, unique(dn)), function(d) {
    y <- v[dn == d]
    data.frame(gene = g, donor = d, condition = DONORS[d, "condition"], batch = DONORS[d, "batch"],
               n_ec = length(y), pct_cells_detected = round(100 * mean(y > 0), 1),
               mean_umi_in_pos = if (any(y > 0)) round(mean(y[y > 0]), 2) else NA)
  }))
}))
write_tsv(ec_det, "06_endothelial_detection_by_donor.tsv")

## 週期標記：協助判讀 unknown 的 donor
pm <- do.call(rbind, lapply(c("Epithelial", "Stromal"), function(k) {
  m <- LC[[k]]; if (is.null(m)) return(NULL)
  g <- intersect(PHASE_MARKERS, rownames(m)); if (!length(g)) return(NULL)
  cbind(compartment = k, donor = colnames(m), phase_table = DONORS[colnames(m), "phase"],
        round(as.data.frame(t(m[g, , drop = FALSE])), 2))
}))
if (!is.null(pm)) write_tsv(pm, "06_phase_markers_by_donor.tsv")

## ---- 7. C2：剔除任一 donor ----------------------------------------------------
step("7. leave-one-donor-out（4v6，內皮）")
f_loo <- file.path(CACHE, "07_loo.rds")
if (file.exists(f_loo)) { LOO <- readRDS(f_loo) } else {
  s0 <- intersect(SETS$`4v6_primary`, colnames(PB$Endothelial))
  LOO <- do.call(rbind, lapply(s0, function(d) {
    r <- fit_de(PB$Endothelial, setdiff(s0, d), drop_ref_specific = FALSE, keep_gene = FOCUS_GENES)
    if (is.null(r)) return(NULL)
    x <- r[match(FOCUS_GENES, r$gene), c("gene", "log2FoldChange", "pvalue", "padj")]
    x$gene <- FOCUS_GENES; cbind(dropped = d, x)
  }))
  save_atomic(LOO, f_loo)
}
write_tsv(LOO, "07_leave_one_out_endothelial.tsv")

## ---- 8. C3：ambient 上限估計 --------------------------------------------------
step("8. ambient 上限估計")
## 只有 filtered 矩陣，沒有空液滴，所以用全樣本 pseudobulk 近似 soup。
## 用「內皮不該表現」的基因估 rho；這些基因若有少量真實表現，rho 會偏高，
## 因此結果是 ambient 的上限。
amb_g <- intersect(AMBIENT_GENES, rownames(X$counts))
amb <- do.call(rbind, lapply(intersect(DONORS$label, colnames(PB$Endothelial)), function(d) {
  all_c <- which(cell_donor == d)
  soup  <- Matrix::rowSums(X$counts[, all_c, drop = FALSE]); soup <- soup / sum(soup)
  ec    <- PB$Endothelial[, d]; n <- sum(ec)
  rho   <- sum(ec[amb_g]) / (n * sum(soup[amb_g]))
  g     <- intersect(FOCUS_GENES, names(ec))
  data.frame(donor = d, condition = DONORS[d, "condition"], batch = DONORS[d, "batch"],
             rho = round(rho, 4), gene = g,
             obs_cpm = round(1e6 * ec[g] / n, 1),
             ambient_cpm = round(1e6 * rho * soup[g], 1),
             ambient_share = round(pmin(1, rho * soup[g] / pmax(ec[g] / n, 1e-12)), 3))
}))
write_tsv(amb, "08_ambient_upper_bound.tsv")

## ---- 9. C4：壓力程式 -----------------------------------------------------------
step("9. 壓力／缺氧程式")
score_of <- function(m, set) { g <- intersect(set, rownames(m)); if (!length(g)) return(NULL); colMeans(m[g, , drop = FALSE]) }
sc_tab <- do.call(rbind, lapply(names(LC), function(k) {
  m <- LC[[k]]; if (is.null(m)) return(NULL)
  data.frame(compartment = k, donor = colnames(m),
             condition = DONORS[colnames(m), "condition"], batch = DONORS[colnames(m), "batch"],
             IEG = score_of(m, IEG_SET), hypoxia = score_of(m, HYPOXIA_SET))
}))
write_tsv(sc_tab, "09_stress_scores_by_donor.tsv")

set_lfc <- function(r, set) { x <- r$log2FoldChange[r$gene %in% set]; if (length(x)) median(x, na.rm = TRUE) else NA_real_ }
wp <- function(k, col) {
  d <- sc_tab[sc_tab$compartment == k & sc_tab$donor %in% SETS$`4v6_primary`, ]
  if (min(table(d$condition)) < 2) return(NA_real_)
  suppressWarnings(wilcox.test(d[[col]] ~ d$condition)$p.value)
}
stress <- do.call(rbind, lapply(names(DE$`4v6_primary`), function(k) {
  r <- DE$`4v6_primary`[[k]]; if (is.null(r)) return(NULL)
  data.frame(compartment = k,
             IEG_median_lfc = round(set_lfc(r, IEG_SET), 3), IEG_wilcox_p = round(wp(k, "IEG"), 4),
             hypoxia_median_lfc = round(set_lfc(r, HYPOXIA_SET), 3), hypoxia_wilcox_p = round(wp(k, "hypoxia"), 4))
}))
write_tsv(stress, "09_stress_by_compartment_4v6.tsv"); print(stress, row.names = FALSE)

## 跨 lineage 指紋：組內去平均後，同一位 donor 的壓力分數在不同 lineage 是否同步
wide <- reshape(sc_tab[, c("compartment", "donor", "IEG")], idvar = "donor",
                timevar = "compartment", direction = "wide")
rownames(wide) <- wide$donor; wide$donor <- NULL
colnames(wide) <- sub("^IEG\\.", "", colnames(wide))
wide <- wide[intersect(SETS$`4v6_primary`, rownames(wide)), , drop = FALSE]
cond <- DONORS[rownames(wide), "condition"]
res <- apply(wide, 2, function(v) v - ave(v, cond, FUN = function(x) mean(x, na.rm = TRUE)))
fp <- suppressWarnings(cor(res, method = "spearman", use = "pairwise.complete.obs"))
write_tsv(cbind(compartment = rownames(fp), round(as.data.frame(fp), 2)), "09_IEG_cross_lineage_within_group.tsv")
fp_med <- median(fp[upper.tri(fp)], na.rm = TRUE)
say("組內跨 lineage IEG 相關中位數：%.2f", fp_med)

## 校正內皮自身的壓力分數
ec_ieg <- sc_tab[sc_tab$compartment == "Endothelial", ]
z_ieg <- setNames(as.numeric(scale(ec_ieg$IEG)), ec_ieg$donor)
design_ieg <- ~z_ieg + condition; attr(design_ieg, "cd") <- list(z_ieg = z_ieg)
r_ieg <- fit_de(PB$Endothelial, SETS$`4v6_primary`, design = design_ieg,
                drop_ref_specific = FALSE, keep_gene = FOCUS_GENES)
adj_ieg <- if (is.null(r_ieg)) NULL else r_ieg[match(FOCUS_GENES, r_ieg$gene), ]

## ---- 10. C5：週期 --------------------------------------------------------------
step("10. 週期校正（只用週期已知的 donor）")
known <- intersect(SETS$`4v6_primary`, DONORS$label[DONORS$phase != "unknown"])
say("週期已知：%s", paste(sprintf("%s(%s,%s)", known, DONORS[known, "condition"],
                                 substr(DONORS[known, "phase"], 1, 4)), collapse = " "))
ph <- setNames(factor(DONORS$phase), DONORS$label)
design_ph <- ~phase_f + condition; attr(design_ph, "cd") <- list(phase_f = ph)
r_ph <- fit_de(PB$Endothelial, known, design = design_ph, drop_ref_specific = FALSE, keep_gene = FOCUS_GENES)
adj_ph <- if (is.null(r_ph)) NULL else r_ph[match(FOCUS_GENES, r_ph$gene), ]
adj <- rbind(if (!is.null(adj_ieg)) cbind(model = "4v6_adjust_IEG", adj_ieg),
             if (!is.null(adj_ph))  cbind(model = "known_phase_adjust_phase", adj_ph))
if (!is.null(adj)) write_tsv(adj, "10_adjusted_models_endothelial.tsv")

## ---- 11. 內皮 pseudobulk 的主要變異軸 -----------------------------------------
step("11. 內皮 PCA（13 位 donor，只用兩版都有的基因）")
m <- PB$Endothelial[GENES[rownames(PB$Endothelial), "both_refs"], , drop = FALSE]
m <- m[rowSums(m >= 10) >= 3, , drop = FALSE]
v <- lcpm(m); v <- v[order(apply(v, 1, var), decreasing = TRUE)[seq_len(min(500, nrow(v)))], , drop = FALSE]
pc <- prcomp(t(v), scale. = FALSE)
pv <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
pcs <- data.frame(donor = rownames(pc$x), pc$x[, 1:min(3, ncol(pc$x)), drop = FALSE],
                  condition = DONORS[rownames(pc$x), "condition"], batch = DONORS[rownames(pc$x), "batch"],
                  phase = DONORS[rownames(pc$x), "phase"], IEG = z_ieg[rownames(pc$x)])
write_tsv(pcs, "11_endothelial_pca.tsv")
p <- ggplot(pcs, aes(PC1, PC2, colour = condition, shape = batch, label = donor)) +
  geom_point(size = 3) + geom_text(vjust = -0.9, size = 3, show.legend = FALSE) +
  scale_colour_manual(values = c(Ctrl = "#4C78A8", EM = "#E45756")) +
  labs(x = sprintf("PC1 (%.1f%%)", pv[1]), y = sprintf("PC2 (%.1f%%)", pv[2]), colour = NULL, shape = NULL) +
  theme_classic(base_size = 11)
ggsave(file.path(REPORT, "11_endothelial_pca.png"), p, width = 6.5, height = 5, dpi = 150)

## ---- 12. 判讀（照事前標準，機械式）--------------------------------------------
step("12. 判讀")
get1 <- function(r, g) { i <- match(g, r$gene); if (is.na(i)) return(NULL); r[i, ] }
prim <- get1(DE$`4v6_primary`$Endothelial, PRIMARY_GENE)
lfc0 <- if (is.null(prim)) NA else prim$log2FoldChange
padj0 <- if (is.null(prim)) NA else prim$padj
pval0 <- if (is.null(prim)) NA else prim$pvalue

C1 <- if (is.null(prim) || is.na(lfc0) || is.na(pval0)) "FAIL" else
  if (lfc0 >= CRIT$c1_lfc && !is.na(padj0) && padj0 < CRIT$c1_padj) "PASS" else
  if (lfc0 >= CRIT$c1_lfc && pval0 < 0.05) "WEAK" else "FAIL"

lo <- LOO[LOO$gene == PRIMARY_GENE, ]
C2 <- if (nrow(lo) && all(lo$log2FoldChange > 0, na.rm = TRUE) && !anyNA(lo$log2FoldChange) &&
          sum(is.na(lo$pvalue) | lo$pvalue >= 0.05) <= CRIT$c2_max_nonsig) "PASS" else "FAIL"

am <- amb[amb$gene == PRIMARY_GENE, ]
am_med <- tapply(am$ambient_share, am$condition, median, na.rm = TRUE)
C3 <- if (nrow(am) && all(am_med < CRIT$c3_ambient_share, na.rm = TRUE)) "PASS" else "FAIL"

ai <- if (is.null(adj_ieg)) NULL else get1(adj_ieg, PRIMARY_GENE)
c4a <- !is.null(ai) && !is.na(ai$log2FoldChange) && !is.na(lfc0) && lfc0 > 0 &&
  ai$log2FoldChange >= CRIT$c4_retain * lfc0 && !is.na(ai$pvalue) && ai$pvalue < 0.05
nv <- stress[stress$compartment %in% NONVASCULAR, ]
n_global <- sum(nv$IEG_median_lfc > CRIT$c4_global_lfc, na.rm = TRUE)
c4b <- n_global < CRIT$c4_global_n
C4 <- if (c4a && c4b) "PASS" else "FAIL"

ap <- if (is.null(adj_ph)) NULL else get1(adj_ph, PRIMARY_GENE)
C5 <- if (!is.null(ap) && !is.na(ap$log2FoldChange) && !is.na(lfc0) && lfc0 > 0 &&
          ap$log2FoldChange >= CRIT$c5_retain * lfc0) "PASS" else "FAIL"

VERDICT <- if (C1 == "FAIL") "NO-GO" else
  if (C1 == "PASS" && all(c(C2, C3, C4, C5) == "PASS")) "GO" else "HOLD"

cb <- get1(DE$control_batch$Endothelial, PRIMARY_GENE)

## 改名基因的實際表現量，以及 CTGF 這個具體例子
renamed$gene <- GENES$gene[match(renamed$id, GENES$id)]
renamed$total_umi <- as.numeric(Matrix::rowSums(X$counts[renamed$gene, , drop = FALSE]))
renamed <- renamed[order(-renamed$total_umi), ]
write_tsv(renamed, "01_renamed_genes_e93_vs_e98.tsv")
ct4 <- get1(DE$`4v6_primary`$Stromal, "CTGF"); ct6 <- get1(DE$`6v6_noN3`$Stromal, "CTGF")
fmt <- function(x, d = 3) if (is.null(x) || length(x) == 0 || is.na(x)) "NA" else format(round(x, d), nsmall = d)
fmtp <- function(x) if (is.null(x) || length(x) == 0 || is.na(x)) "NA" else format(x, digits = 3)

lines <- c(
  "Paper 2 第 1 階段：內皮訊號分流",
  sprintf("主要基因 %s｜主要對比 N1–N4 vs EMS1–6（單一平台，排除 N5–N7）", PRIMARY_GENE),
  "",
  sprintf("C1 4v6 訊號存活          %s  LFC %s  padj %s  P %s", C1, fmt(lfc0), fmtp(padj0), fmtp(pval0)),
  sprintf("C2 不靠單一 donor        %s  LFC 範圍 %s 至 %s，名目 P≥0.05 共 %d 次", C2,
          fmt(min(lo$log2FoldChange, na.rm = TRUE)), fmt(max(lo$log2FoldChange, na.rm = TRUE)),
          sum(is.na(lo$pvalue) | lo$pvalue >= 0.05)),
  sprintf("C3 ambient 上限 < %.0f%%    %s  中位比例 %s", 100 * CRIT$c3_ambient_share, C3,
          paste(names(am_med), round(am_med, 3), collapse = "｜")),
  sprintf("C4 非全樣本壓力          %s  校正後 LFC %s（P %s）；非血管 compartment 壓力中位 LFC > %.1f 者 %d 個；組內跨 lineage 相關 %s",
          C4, fmt(if (is.null(ai)) NA else ai$log2FoldChange), fmtp(if (is.null(ai)) NA else ai$pvalue),
          CRIT$c4_global_lfc, n_global, fmt(fp_med, 2)),
  sprintf("C5 非週期造成            %s  校正後 LFC %s（週期已知 %d 位）", C5,
          fmt(if (is.null(ap)) NA else ap$log2FoldChange), length(known)),
  "",
  sprintf("判讀：%s", VERDICT),
  "",
  "不涉及判讀、但要一起看的數字：",
  sprintf("  對照組內 N5–N7 vs N1–N4，內皮 DE 基因 %d 個；%s LFC %s（padj %s）",
          sig_n(DE$control_batch$Endothelial), PRIMARY_GENE,
          fmt(if (is.null(cb)) NA else cb$log2FoldChange), fmtp(if (is.null(cb)) NA else cb$padj)),
  sprintf("  內皮 DE 基因數：4v6 %d、7v6 %d、6v6 %d（當初 386 來自 6v6）",
          sig_n(DE$`4v6_primary`$Endothelial), sig_n(DE$`7v6`$Endothelial), sig_n(DE$`6v6_noN3`$Endothelial)),
  sprintf("  基因表種類 %d；同 ID 不同名稱 %d 個（其中總 UMI ≥ 1000 者 %d 個），只在單一表 %d 個",
          length(unique(key)), nrow(renamed), sum(renamed$total_umi >= 1000), nrow(only3) + nrow(only4)),
  sprintf("  基質 CTGF LFC：4v6 %s；6v6 %s（當初 6v6 為 +1.64）",
          fmt(if (is.null(ct4)) NA else ct4$log2FoldChange), fmt(if (is.null(ct6)) NA else ct6$log2FoldChange)),
  sprintf("  內皮細胞總數 %d，每位 donor %s", sum(comp == "Endothelial"),
          paste(sprintf("%s=%d", rownames(cnt), cnt[, "Endothelial"]), collapse = " "))
)
writeLines(lines, file.path(REPORT, "00_SUMMARY.txt"))
cat(paste(lines, collapse = "\n"), "\n")

utils::capture.output(sessionInfo(), file = file.path(REPORT, "session_info.txt"))

## ---- 打包 ---------------------------------------------------------------------
step("打包")
zf <- file.path(OUT_DIR, "paper2_s1_report.zip")
sink(); close(LOG)
zc <- Sys.which("zip")
if (nzchar(zc)) {
  old <- setwd(OUT_DIR)
  if (file.exists(zf)) file.remove(zf)
  utils::zip(basename(zf), "report", flags = "-r9Xq", zip = zc)
  setwd(old)
  cat("完成。請上傳：", zf, "\n")
} else {
  cat("完成，但找不到 zip 指令。請把這個資料夾壓縮後上傳：", REPORT, "\n")
}
