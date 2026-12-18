## =============================================================================
## gse203191_inspect.R
## 月經血(menstrual effluent)scRNA,endo vs control —— 檢視 + 可行性評估
## 平台:Illumina NextSeq 500 (10x scRNA)
## 目的:先確認 (1) 檔案格式 (2) case/control 標籤 (3) 每樣本巨噬細胞數夠不夠
##       —— 夠 → 再做 MHC-II module score / pseudobulk;不夠 → 放棄這個驗證
## 在 C:/Users/yccho/scRNA 下跑(32GB 可)。檢視優先,分段。
## -----------------------------------------------------------------------------
## ⚠ 組織 caveat:ME 含脫落組織+經血,myeloid 可能混入「外周血單核/巨噬細胞」,
##   不是純內膜巨噬細胞 —— 這點之後要誠實寫進 limitation。
## =============================================================================

setwd("C:/Users/yccho/scRNA")
suppressPackageStartupMessages({
  library(GEOquery); library(Seurat); library(Matrix); library(dplyr)
})
options(timeout = 7200)
gse_id <- "GSE203191"

## ===== STEP 1. 下載 + 檢視結構(先只跑這段,把印出的貼回來)================
## 1a. metadata:找 case/control 標籤與樣本數
g  <- getGEO(gse_id, GSEMatrix = TRUE)[[1]]
md <- pData(g)
cat("\n===== 樣本 metadata(找 disease/condition、case/control/symptomatic)=====\n")
print(md[, grep("title|characteristics|source", colnames(md), ignore.case = TRUE)])

## 1b. supplementary 檔案格式(10x mtx?合併矩陣?rds/h5?)
sup <- file.path(gse_id)
if (!dir.exists(sup)) getGEOSuppFiles(gse_id, baseDir = ".")
cat("\n===== supplementary 檔案(看是 .mtx/.h5/.rds/.txt)=====\n")
print(list.files(sup, recursive = TRUE, full.names = TRUE))

## >>> 跑到這裡停。把上面 (1a) metadata 與 (1b) 檔案清單貼回來,
##     我再依實際格式把 STEP 2 的「載入」鎖死。<<<

setwd("C:/Users/yccho/scRNA")
mf <- read.delim("GSE203191/GSE203191_Shih_endo_meta_frame.tsv.gz",
                 sep = "\t", check.names = FALSE)
cat("維度:", dim(mf)[1], "cells ×", dim(mf)[2], "欄\n")
cat("欄位名:\n"); print(colnames(mf))
cat("\n前幾列:\n"); print(head(mf, 3))

## 找關鍵欄:cell type / cluster、case-control、sample/donor
for (k in c("type","cluster","cell","ident","anno",      # 細胞類型/cluster
            "case","control","disease","group","condition","status","dx",  # 分組
            "sample","donor","subject","patient","orig")) {        # 樣本
  hit <- grep(k, colnames(mf), ignore.case = TRUE, value = TRUE)
  if (length(hit)) cat(sprintf("  [%s] → %s\n", k, paste(hit, collapse=", ")))
}

## (1) pheno 有哪些值、各幾顆?(看 case/control/symptomatic 怎麼編碼)
cat("== pheno ==\n"); print(table(mf$pheno))

## (2) 有哪些 cell type?找出 myeloid/macrophage 的 clusterID
cat("\n== clusterID ==\n"); print(sort(table(mf$clusterID), decreasing = TRUE))

## (3) 幾個 subject?
cat("\n== subject 數 ==\n"); print(length(unique(mf$subjectID)))
cat("subject × pheno:\n"); print(table(mf$subjectID, mf$pheno))

## 依上面 clusterID 實際命名調整 pattern(先看 (2) 的輸出)
mye <- mf[grepl("Myeloid|Macro|Mono|DC|Mac", mf$clusterID, ignore.case = TRUE), ]
cat("myeloid clusterID:\n"); print(table(mye$clusterID))
cat("\n每 subject × pheno 的 myeloid 細胞數(可行性關卡):\n")
print(table(mye$subjectID, mye$pheno))

setwd("C:/Users/yccho/scRNA")
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(DESeq2)
  library(dplyr); library(ggplot2); library(tidyr); library(patchwork) })
OUT <- "supplementary"; dir.create(OUT, showWarnings = FALSE)

## ---- 1. 解壓 RAW.tar，看裡面結構 ----
untar("GSE203191/GSE203191_RAW.tar", exdir = "GSE203191/raw")
cat("RAW 內容:\n"); print(head(list.files("GSE203191/raw", recursive = TRUE), 20))
## >>> 先看印出來是什麼(每樣本 10x 三件組?還是合併檔?)
##     貼回來我幫你對載入方式;若是標準 10x，下面 (2) 直接可用 <

setwd("C:/Users/yccho/scRNA")
mf <- read.delim("GSE203191/GSE203191_Shih_endo_meta_frame.tsv.gz", sep="\t", check.names=FALSE)

## meta_frame 的 barcode 長相 + run 對應
cat("barcode 範例:\n"); print(head(mf$barcode, 3)); print(tail(mf$barcode, 3))
cat("\nrun 的值:\n"); print(table(mf$run))
cat("\nrun × prep:\n"); print(table(mf$run, mf$prep))

## 看一個 .h5 的 barcode 長相,跟 mf 比對
library(Seurat)
h5 <- list.files("GSE203191/raw", pattern="\\.h5$", full.names=TRUE)
m1 <- Read10X_h5(h5[2])              # 取 MEtissue1 當樣本
cat("\n.h5 barcode 範例:\n"); print(head(colnames(m1), 3))
cat(".h5 基因數 × 細胞數:", nrow(m1), "×", ncol(m1), "\n")

## 關鍵:mf$barcode 是否帶 run/sample 後綴?直接交集看看
cat("\n直接交集(.h5 barcode ∩ mf barcode):", length(intersect(colnames(m1), mf$barcode)), "\n")

## meta_frame 裡每個 barcode 是否唯一?還是要靠 run 一起 key?
cat("mf barcode 是否唯一:", !any(duplicated(mf$barcode)),
    "(總", nrow(mf), "唯一", length(unique(mf$barcode)), ")\n")
cat("mf$run 的值:\n"); print(table(mf$run))

setwd("C:/Users/yccho/scRNA")
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(dplyr) })

mye_types <- c("Myeloid1","Myeloid2","Myeloid3")        # pDC 不算
mf_mye <- mf[mf$clusterID %in% mye_types &
               mf$pheno %in% c("Control","Diagnosed"), ]   # symptomatic 排除
cat("目標 myeloid 細胞(Control+Diagnosed):", nrow(mf_mye), "\n")

h5 <- list.files("GSE203191/raw", pattern="\\.h5$", full.names=TRUE)
mat_list <- lapply(h5, function(f){
  m <- Read10X_h5(f)
  if (is.list(m)) m <- m[["Gene Expression"]]            # 若有多 assay
  keep <- intersect(colnames(m), mf_mye$barcode)         # 只留目標 myeloid barcode
  if (length(keep)) m[, keep, drop=FALSE] else NULL
})
mat <- do.call(cbind, mat_list[!sapply(mat_list, is.null)])
cat("取到的 myeloid 表現矩陣:", nrow(mat), "×", ncol(mat), "\n")

## 帶回 metadata（barcode 對 subjectID/pheno/Phase）
meta_mye <- mf_mye[match(colnames(mat), mf_mye$barcode),
                   c("subjectID","pheno","Phase","clusterID")]
rownames(meta_mye) <- colnames(mat)
seu_mye <- CreateSeuratObject(mat, meta.data = meta_mye)
seu_mye$pheno <- factor(seu_mye$pheno, levels = c("Control","Diagnosed"))

cat("\n每樣本 myeloid 數(最終):\n")
print(table(seu_mye$subjectID, seu_mye$pheno))
saveRDS(seu_mye, "GSE203191/myeloid_subset.rds")
cat("\n已存 GSE203191/myeloid_subset.rds —— 細胞數", ncol(seu_mye), "\n")

setwd("C:/Users/yccho/scRNA")
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(dplyr) })

mye_types <- c("Myeloid1","Myeloid2","Myeloid3")
mf_mye <- mf[mf$clusterID %in% mye_types & mf$pheno %in% c("Control","Diagnosed"), ]
mf_mye$key <- paste(mf_mye$run, mf_mye$barcode, sep = "|")   # run+barcode 複合鍵
cat("目標 myeloid(Control+Diagnosed):", nrow(mf_mye), "\n")

h5 <- list.files("GSE203191/raw", pattern="\\.h5$", full.names=TRUE)

## 從 .h5 檔名抽出 run token,對到 mf$run
run_of <- function(f) {
  b <- basename(f)
  for (r in unique(mf$run)) if (grepl(r, b, fixed = TRUE)) return(r)
  NA
}

mat_list <- lapply(h5, function(f){
  r <- run_of(f)
  if (is.na(r)) { cat("跳過(對不到 run):", basename(f), "\n"); return(NULL) }
  m <- Read10X_h5(f); if (is.list(m)) m <- m[["Gene Expression"]]
  want <- mf_mye$barcode[mf_mye$run == r]                 # 只取「這個 run 的」myeloid barcode
  keep <- intersect(colnames(m), want)
  if (!length(keep)) return(NULL)
  m <- m[, keep, drop=FALSE]
  colnames(m) <- paste(r, keep, sep = "|")               # 加 run 前綴 → 全域唯一
  cat(sprintf("  %-18s run=%-16s 取 %d myeloid\n", basename(f), r, length(keep)))
  m
})

mat <- do.call(cbind, mat_list[!sapply(mat_list, is.null)])
cat("\n合併 myeloid 矩陣:", nrow(mat), "×", ncol(mat), "\n")

## 用複合鍵帶回 metadata(這次不會撞號)
meta_mye <- mf_mye[match(colnames(mat), mf_mye$key),
                   c("subjectID","pheno","Phase","clusterID","run")]
rownames(meta_mye) <- colnames(mat)
stopifnot(!any(is.na(meta_mye$subjectID)))               # 確認全對到

seu_mye <- CreateSeuratObject(mat, meta.data = meta_mye)
seu_mye$pheno <- factor(seu_mye$pheno, levels = c("Control","Diagnosed"))

cat("\n每樣本 myeloid 數(最終):\n"); print(table(seu_mye$subjectID, seu_mye$pheno))
cat("總 myeloid:", ncol(seu_mye), " 樣本數:", length(unique(seu_mye$subjectID)), "\n")
saveRDS(seu_mye, "GSE203191/myeloid_subset.rds")

suppressPackageStartupMessages({ library(Seurat); library(DESeq2); library(Matrix)
  library(dplyr); library(ggplot2); library(tidyr); library(patchwork) })
OUT <- "supplementary"; dir.create(OUT, showWarnings = FALSE)
mhc2 <- c("HLA-DRA","HLA-DRB1","HLA-DQA1","HLA-DQB1","CD74","CIITA")
mhc2 <- intersect(mhc2, rownames(seu_mye)); cat("命中:", paste(mhc2, collapse=", "), "\n")

## ---- (1) per-sample pseudobulk → DESeq2 ----
counts <- GetAssayData(seu_mye, layer = "counts")
pb <- t(rowsum(t(as.matrix(counts)), group = seu_mye$subjectID))   # gene × subject
samp <- seu_mye@meta.data %>% distinct(subjectID, pheno)
samp <- samp[match(colnames(pb), samp$subjectID), ]
samp$pheno <- factor(samp$pheno, levels = c("Control","Diagnosed"))

dds <- DESeqDataSetFromMatrix(round(pb), samp, ~ pheno)
dds <- dds[rowSums(counts(dds) >= 5) >= 5, ]            # 過濾低表現
dds <- DESeq(dds, quiet = TRUE)
res <- as.data.frame(results(dds, contrast=c("pheno","Diagnosed","Control")))[mhc2, ]
res$gene <- mhc2
cat("\n===== pseudobulk DESeq2:Diagnosed vs Control =====\n")
print(res[, c("gene","log2FoldChange","pvalue","padj")], row.names = FALSE)
write.csv(res, file.path(OUT,"GSE203191_MHC2_pseudobulk.csv"), row.names = FALSE)

## ---- (2) MHC-II module score(per-cell → 每樣本平均 → Wilcoxon)----
seu_mye <- NormalizeData(seu_mye, verbose = FALSE)
seu_mye <- AddModuleScore(seu_mye, features = list(mhc2), name = "MHC2")
sc <- seu_mye@meta.data %>% group_by(subjectID, pheno) %>%
  summarise(score = mean(MHC21), n = n(), .groups = "drop")
pval <- wilcox.test(score ~ pheno, data = sc)$p.value
cat(sprintf("\nMHC-II module score: Control %.3f vs Diagnosed %.3f, Wilcoxon p=%.3f\n",
            mean(sc$score[sc$pheno=="Control"]), mean(sc$score[sc$pheno=="Diagnosed"]), pval))
write.csv(sc, file.path(OUT,"GSE203191_MHC2_modulescore.csv"), row.names = FALSE)

## ---- (3) 出圖 ----
pA <- ggplot(sc, aes(pheno, score, fill = pheno)) +
  geom_boxplot(outlier.shape=NA, alpha=.6, width=.6) + geom_jitter(width=.12, size=2) +
  scale_fill_manual(values=c(Control="#6A8EC9", Diagnosed="#B40426")) +
  labs(x=NULL, y="MHC-II module score", title="GSE203191 ME myeloid: MHC-II",
       subtitle=sprintf("Diagnosed vs Control, Wilcoxon p=%.3f", pval)) +
  theme_bw(base_size=11) + theme(legend.position="none")

vsd <- assay(vst(dds, blind=TRUE))[mhc2, ]
el <- as.data.frame(vsd) %>% mutate(gene=rownames(.)) %>%
  pivot_longer(-gene, names_to="subjectID", values_to="vst") %>%
  left_join(samp, by="subjectID")
pB <- ggplot(el, aes(gene, vst, fill=pheno)) +
  geom_boxplot(outlier.shape=NA, alpha=.6, position=position_dodge(.8)) +
  geom_point(position=position_dodge(.8), size=1, alpha=.6) +
  scale_fill_manual(values=c(Control="#6A8EC9", Diagnosed="#B40426")) +
  labs(x=NULL, y="VST (pseudobulk)", fill=NULL, title="MHC-II genes (pseudobulk)") +
  theme_bw(base_size=10) + theme(axis.text.x=element_text(angle=45,hjust=1,face="italic"))

ggsave(file.path(OUT,"GSE203191_MHC2_validation.png"), pA/pB, width=8, height=9, dpi=300)
ggsave(file.path(OUT,"GSE203191_MHC2_validation.pdf"), pA/pB, width=8, height=9)
cat("\n完成。輸出 supplementary/GSE203191_MHC2_*\n")

suppressPackageStartupMessages({ library(Matrix); library(DESeq2) })

## 稀疏聚合:gene × subject（不轉 dense，省記憶體）
counts <- GetAssayData(seu_mye, layer = "counts")
subj   <- factor(seu_mye$subjectID)
ind    <- sparse.model.matrix(~ 0 + subj)              # cell × subject 指示矩陣
colnames(ind) <- levels(subj)
pb     <- as.matrix(counts %*% ind)                    # gene × subject
storage.mode(pb) <- "integer"
cat("pseudobulk:", nrow(pb), "×", ncol(pb), "\n")

## samp 嚴格對齊 pb 的欄序
samp <- seu_mye@meta.data %>% dplyr::distinct(subjectID, pheno)
samp <- samp[match(colnames(pb), samp$subjectID), ]
rownames(samp) <- samp$subjectID                       # ← 關鍵:rownames = colnames(pb)
samp$pheno <- factor(samp$pheno, levels = c("Control","Diagnosed"))
stopifnot(identical(colnames(pb), rownames(samp)))     # 確認一致

dds <- DESeqDataSetFromMatrix(pb, samp, ~ pheno)
dds <- dds[rowSums(counts(dds) >= 5) >= 5, ]
dds <- DESeq(dds, quiet = TRUE)

mhc2 <- intersect(c("HLA-DRA","HLA-DRB1","HLA-DQA1","HLA-DQB1","CD74","CIITA"), rownames(dds))
res  <- as.data.frame(results(dds, contrast=c("pheno","Diagnosed","Control")))[mhc2, ]
res$gene <- mhc2
cat("\n===== pseudobulk DESeq2:Diagnosed vs Control =====\n")
print(res[, c("gene","log2FoldChange","pvalue","padj")], row.names = FALSE)
write.csv(res, "supplementary/GSE203191_MHC2_pseudobulk.csv", row.names = FALSE)


## ---- (2) MHC-II module score(per-cell → 每樣本平均 → Wilcoxon)----
seu_mye <- NormalizeData(seu_mye, verbose = FALSE)
seu_mye <- AddModuleScore(seu_mye, features = list(mhc2), name = "MHC2")
sc <- seu_mye@meta.data %>% group_by(subjectID, pheno) %>%
  summarise(score = mean(MHC21), n = n(), .groups = "drop")
pval <- wilcox.test(score ~ pheno, data = sc)$p.value
cat(sprintf("\nMHC-II module score: Control %.3f vs Diagnosed %.3f, Wilcoxon p=%.3f\n",
            mean(sc$score[sc$pheno=="Control"]), mean(sc$score[sc$pheno=="Diagnosed"]), pval))
write.csv(sc, file.path(OUT,"GSE203191_MHC2_modulescore.csv"), row.names = FALSE)

## ---- (3) 出圖 ----
pA <- ggplot(sc, aes(pheno, score, fill = pheno)) +
  geom_boxplot(outlier.shape=NA, alpha=.6, width=.6) + geom_jitter(width=.12, size=2) +
  scale_fill_manual(values=c(Control="#6A8EC9", Diagnosed="#B40426")) +
  labs(x=NULL, y="MHC-II module score", title="GSE203191 ME myeloid: MHC-II",
       subtitle=sprintf("Diagnosed vs Control, Wilcoxon p=%.3f", pval)) +
  theme_bw(base_size=11) + theme(legend.position="none")

vsd <- assay(vst(dds, blind=TRUE))[mhc2, ]
el <- as.data.frame(vsd) %>% mutate(gene=rownames(.)) %>%
  pivot_longer(-gene, names_to="subjectID", values_to="vst") %>%
  left_join(samp, by="subjectID")
pB <- ggplot(el, aes(gene, vst, fill=pheno)) +
  geom_boxplot(outlier.shape=NA, alpha=.6, position=position_dodge(.8)) +
  geom_point(position=position_dodge(.8), size=1, alpha=.6) +
  scale_fill_manual(values=c(Control="#6A8EC9", Diagnosed="#B40426")) +
  labs(x=NULL, y="VST (pseudobulk)", fill=NULL, title="MHC-II genes (pseudobulk)") +
  theme_bw(base_size=10) + theme(axis.text.x=element_text(angle=45,hjust=1,face="italic"))

ggsave(file.path(OUT,"GSE203191_MHC2_validation.png"), pA/pB, width=8, height=9, dpi=300)
ggsave(file.path(OUT,"GSE203191_MHC2_validation.pdf"), pA/pB, width=8, height=9)
cat("\n完成。輸出 supplementary/GSE203191_MHC2_*\n")















