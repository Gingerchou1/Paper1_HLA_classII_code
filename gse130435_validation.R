## =============================================================================
## gse130435_validation.R
## 外部正交驗證:FACS-sorted eutopic 內膜巨噬細胞(M1/M2)bulk RNA-seq
## 驗證 EM vs control 的 MHC-II program:HLA-DRA/DRB1/DQA1/DQB1 + CD74 + CIITA
## 平台:Illumina HiSeq 4000(bulk RNA-seq)
## 在 C:/Users/yccho/scRNA 下跑(32GB 即可)
## -----------------------------------------------------------------------------
## 用法:先跑【STEP 1】下載+檢視 → 把 console 印出的 metadata/矩陣結構貼回來,
##       確認【STEP 2】的欄位名與分組 → 再跑【STEP 2/3】分析+出圖。
## =============================================================================

setwd("C:/Users/yccho/scRNA")
suppressPackageStartupMessages({
  library(GEOquery); library(DESeq2); library(ggplot2); library(dplyr); library(tidyr); library(patchwork)
})
OUT <- "supplementary"; dir.create(OUT, showWarnings = FALSE)
options(timeout = 3600)

## ===== STEP 1. 下載 + 檢視結構 ==============================================
gse_id <- "GSE130435"

## 1a. 樣本 metadata(M1/M2、endo/control 標籤在這裡)
g  <- getGEO(gse_id, GSEMatrix = TRUE)[[1]]
md <- pData(g)
cat("\n===== 樣本 metadata(看 title 與 characteristics 欄,找 M1/M2 與 endo/control)=====\n")
print(md[, grep("title|characteristics|source", colnames(md), ignore.case = TRUE)])

## 1b. 表現矩陣(bulk RNA-seq 通常在 supplementary,不在 series matrix)
sup_dir <- file.path(gse_id)
if (!dir.exists(sup_dir)) getGEOSuppFiles(gse_id, baseDir = ".")
cat("\n===== supplementary 檔案 =====\n"); print(list.files(sup_dir, full.names = TRUE))

## 1c. 嘗試讀入矩陣(依實際檔名調整;先看上面印出的檔名)
##     常見:counts.txt.gz / FPKM.csv.gz / raw_counts.tsv 之類
fp <- list.files(sup_dir, pattern = "(count|fpkm|tpm|matrix|expr).*\\.(txt|csv|tsv)(\\.gz)?$",
                 ignore.case = TRUE, full.names = TRUE)[1]
cat("\n讀取矩陣檔:", fp, "\n")
## 自動判斷分隔符
sep <- if (grepl("csv", fp, ignore.case = TRUE)) "," else "\t"
expr <- read.delim(fp, row.names = 1, check.names = FALSE, sep = sep)
cat("矩陣維度(基因 × 樣本):", dim(expr)[1], "×", dim(expr)[2], "\n")
cat("前幾個基因名:", paste(head(rownames(expr)), collapse = ", "), "\n")
cat("數值看起來像 counts(整數)還是 normalized?\n"); print(summary(as.numeric(expr[,1])))
cat("欄名(樣本):\n"); print(colnames(expr))

## >>> 跑到這裡,把上面印出的 metadata + 矩陣維度/欄名貼回來,確認下面 STEP 2 的設定 <<<

## ===== STEP 2–5(定稿,直接接 STEP 1 跑)====================================
suppressPackageStartupMessages({ library(DESeq2); library(ggplot2); library(dplyr); library(tidyr); library(patchwork) })
OUT <- "supplementary"; dir.create(OUT, showWarnings = FALSE)

## (1) 從欄名解析分組
meta <- data.frame(sample = colnames(expr),
                   subset = sub("_.*", "", colnames(expr)),                 # M1 / M2
                   condition = ifelse(grepl("Ctrl", colnames(expr)), "control", "endo"),
                   stringsAsFactors = FALSE)
meta$condition <- factor(meta$condition, levels = c("control","endo"))
cat("分組:\n"); print(table(meta$subset, meta$condition))

## (2) MHC-II 基因 → Ensembl(矩陣是 ENSG)
mhc2_map <- c("HLA-DRA"="ENSG00000204287","HLA-DRB1"="ENSG00000196126",
              "HLA-DQA1"="ENSG00000196735","HLA-DQB1"="ENSG00000179344",
              "CD74"="ENSG00000019582","CIITA"="ENSG00000179583")
mhc2_map <- mhc2_map[mhc2_map %in% rownames(expr)]
cat("命中:", paste(names(mhc2_map), collapse=", "), "\n")
cts <- round(as.matrix(expr))

## (3) DESeq2:M1、M2、合併(~subset+condition);endo vs control
run_de <- function(samples, design, label) {
  cd  <- meta[match(samples, meta$sample), ]
  dds <- DESeq(DESeqDataSetFromMatrix(cts[, samples], cd, design), quiet = TRUE)
  res <- as.data.frame(results(dds, contrast = c("condition","endo","control")))[mhc2_map, ]
  data.frame(comparison=label, gene=names(mhc2_map),
             log2FC=res$log2FoldChange, pvalue=res$pvalue, padj=res$padj)
}
de <- rbind(run_de(meta$sample[meta$subset=="M1"], ~condition, "M1"),
            run_de(meta$sample[meta$subset=="M2"], ~condition, "M2"),
            run_de(meta$sample, ~subset + condition, "M1+M2 combined"))
cat("\n===== per-gene DESeq2(endo vs control)=====\n"); print(de, row.names=FALSE)
write.csv(de, file.path(OUT,"GSE130435_MHC2_pergene.csv"), row.names=FALSE)

## (4) MHC-II module score(VST → z-score → 樣本平均)
vsd <- assay(vst(DESeqDataSetFromMatrix(cts, meta, ~1), blind=TRUE))[mhc2_map, ]
score <- data.frame(meta, score = colMeans(t(scale(t(vsd))), na.rm=TRUE))
st <- score %>% group_by(subset) %>%
  summarise(ctrl=mean(score[condition=="control"]), endo=mean(score[condition=="endo"]),
            p=wilcox.test(score~condition)$p.value, .groups="drop")
cat("\n===== MHC-II module score =====\n"); print(as.data.frame(st))
write.csv(score, file.path(OUT,"GSE130435_MHC2_modulescore.csv"), row.names=FALSE)

cat("\n完成。輸出 supplementary/GSE130435_MHC2_*\n")

## (5) 圖
el <- as.data.frame(vsd) %>% mutate(gene=names(mhc2_map)) %>%
  pivot_longer(-gene, names_to="sample", values_to="vst") %>% left_join(meta, by="sample")
pA <- ggplot(el, aes(gene, vst, fill=condition)) +
  geom_boxplot(outlier.shape=NA, alpha=.6, position=position_dodge(.8)) +
  geom_point(position=position_dodge(.8), size=1, alpha=.6) + facet_wrap(~subset) +
  scale_fill_manual(values=c(control="#6A8EC9", endo="#B40426")) +
  labs(x=NULL, y="VST expr", fill=NULL,
       title="GSE130435: MHC-II in sorted eutopic endometrial macrophages") +
  theme_bw(base_size=10) + theme(axis.text.x=element_text(angle=45,hjust=1,face="italic"))
pB <- ggplot(score, aes(condition, score, fill=condition)) +
  geom_boxplot(outlier.shape=NA, alpha=.6) + geom_point(size=1.6, alpha=.7) + facet_wrap(~subset) +
  scale_fill_manual(values=c(control="#6A8EC9", endo="#B40426")) +
  labs(x=NULL, y="MHC-II module score (z)", title="MHC-II module score") +
  theme_bw(base_size=10) + theme(legend.position="none")
ggsave(file.path(OUT,"GSE130435_MHC2_validation.png"), pA/pB, width=9, height=8, dpi=300)
ggsave(file.path(OUT,"GSE130435_MHC2_validation.pdf"), pA/pB, width=9, height=8)
cat("\n完成。輸出 supplementary/GSE130435_MHC2_*\n")













