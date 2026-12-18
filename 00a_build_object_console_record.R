## =============================================================================
## 00a_build_object_console_record.R
## How paper1_immune_annotated.rds was built (2026-11-01).
##
## The object was built interactively, one block at a time, in the R console.
## This file puts those blocks together in the order they were run, with the same
## parameters. It is a record of the procedure. scDblFinder, Harmony and the
## clustering steps are stochastic, so a re-run may not reproduce the same cells,
## cluster numbers or labels. To obtain the analysed object exactly, use
## 00b_object_from_cell_table.R with data/paper1_cells.csv.gz.
##
## Seurat 5.5.1, SeuratObject 5.4.0, harmony 2.0.5, scDblFinder 1.26.7, R 4.6.1.
## =============================================================================

BASE <- Sys.getenv("PAPER1_BASE", ".")
DATA <- Sys.getenv("P1_DATA", "data/GEO")
setwd(BASE)
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(Matrix); library(harmony)
  library(scDblFinder); library(SingleCellExperiment)
})
dir.create("objects", showWarnings = FALSE)
meta32 <- read.csv("data/metadata_32samples_VERIFIED.csv")   # 32 samples: GSM, Case, dataset, group2, condition, platform, hormone

## ---- Step 1. Per-sample QC and doublet removal ---------------------------------
qc_sample <- function(mat, gsm, cell_prefix) {
  s <- CreateSeuratObject(mat, project = gsm, min.cells = 3, min.features = 200)
  s[["percent.mt"]] <- PercentageFeatureSet(s, pattern = "^MT-")
  n0 <- ncol(s)
  s <- subset(s, subset = nFeature_RNA > 200 & nFeature_RNA < 7500 & percent.mt < 20)
  n1 <- ncol(s)
  sce <- as.SingleCellExperiment(s); sce <- scDblFinder(sce)
  s$scDblFinder.class <- sce$scDblFinder.class
  s <- subset(s, subset = scDblFinder.class == "singlet")
  m <- meta32[meta32$GSM == gsm, ]
  s$GSM <- gsm; s$Case <- m$Case; s$dataset <- m$dataset
  s$condition <- m$condition; s$group2 <- m$group2; s$platform <- m$platform
  s <- RenameCells(s, add.cell.id = cell_prefix)
  cat(sprintf("%s: %d -> QC %d -> singlet %d\n", gsm, n0, n1, ncol(s)))
  s
}

## Huang2023 (GSE214411); file labels for N5-N7 contain a hyphen; cell prefix EMS1 ... N7
huang_lab <- c(GSM6605431 = "EMS1", GSM6605432 = "EMS2", GSM6605433 = "EMS3", GSM6605434 = "EMS4",
               GSM6605435 = "EMS5", GSM6605436 = "EMS6", GSM6605437 = "N1", GSM6605438 = "N2",
               GSM6605439 = "N3", GSM6605440 = "N4", GSM7277296 = "N-5", GSM7277297 = "N-6", GSM7277298 = "N-7")
huang_list <- list()
for (gsm in names(huang_lab)) {
  d <- file.path(DATA, "GSE214411", gsm); p <- paste0(gsm, "_", huang_lab[[gsm]], "_")
  mat <- ReadMtx(mtx = file.path(d, paste0(p, "matrix.mtx.gz")), cells = file.path(d, paste0(p, "barcodes.tsv.gz")),
                 features = file.path(d, paste0(p, "features.tsv.gz")))
  huang_list[[gsm]] <- qc_sample(mat, gsm, gsub("-", "", huang_lab[[gsm]]))
}

## Tan2022 (GSE179640): the two hormone-naive samples; cell prefix from Case (2534, 2537)
tan_h5 <- c(GSM6102534 = "GSM6102534_C03_Ctrl_filtered_feature_bc_matrix.h5",
            GSM6102537 = "GSM6102537_E01_EuE_filtered_feature_bc_matrix.h5")
tan_list <- list()
for (gsm in names(tan_h5)) {
  mat <- Read10X_h5(file.path(DATA, "GSE179640", tan_h5[[gsm]]))
  tan_list[[gsm]] <- qc_sample(mat, gsm, gsub("Case_", "", meta32$Case[meta32$GSM == gsm]))
}

## Fonseca2023 (GSE213216): 17 samples; GSM6690474 is deposited as loose files
fon_sample <- c(GSM6574528 = "sample24", GSM6574539 = "sample35", GSM6574542 = "sample38",
                GSM6574519 = "sample15", GSM6574525 = "sample21", GSM6574537 = "sample33",
                GSM6574510 = "sample5", GSM6574511 = "sample7", GSM6574520 = "sample16",
                GSM6574523 = "sample19", GSM6574530 = "sample26", GSM6574541 = "sample37",
                GSM6690474 = "sample6", GSM6574518 = "sample14", GSM6574521 = "sample17",
                GSM6574529 = "sample25", GSM6574531 = "sample27")
fon_dir <- file.path(DATA, "GSE213216")
fon_list <- list()
for (gsm in names(fon_sample)) {
  sn <- fon_sample[[gsm]]
  mat <- if (gsm == "GSM6690474") {
    ReadMtx(mtx = file.path(fon_dir, paste0(gsm, "_", sn, "_matrix.mtx.gz")),
            cells = file.path(fon_dir, paste0(gsm, "_", sn, "_barcodes.tsv.gz")),
            features = file.path(fon_dir, paste0(gsm, "_", sn, "_features.tsv.gz")))
  } else Read10X(file.path(fon_dir, sn, "outs/filtered_feature_bc_matrix"))
  fon_list[[gsm]] <- qc_sample(mat, gsm, gsub("Case_", "", meta32$Case[meta32$GSM == gsm]))
}

## ---- Step 2. Merge and integrate all cells (233,726 cells; 26 clusters) -------------
all_list <- c(huang_list, tan_list, fon_list)
merged <- merge(all_list[[1]], all_list[-1])
merged[["RNA"]] <- JoinLayers(merged[["RNA"]])
merged <- NormalizeData(merged, verbose = FALSE)
merged <- FindVariableFeatures(merged, nfeatures = 2000, verbose = FALSE)
merged <- ScaleData(merged, verbose = FALSE)
merged <- RunPCA(merged, npcs = 30, verbose = FALSE)
merged <- RunHarmony(merged, group.by.vars = "GSM", verbose = FALSE)
merged <- FindNeighbors(merged, reduction = "harmony", dims = 1:30, verbose = FALSE)
merged <- FindClusters(merged, resolution = 0.5, verbose = FALSE)
merged <- RunUMAP(merged, reduction = "harmony", dims = 1:30, verbose = FALSE)
cat("cells:", ncol(merged), " clusters:", length(levels(merged$seurat_clusters)), "\n")
saveRDS(merged, "objects/paper1_32samples_integrated.rds")

## ---- Step 3. Select immune clusters (58,956 cells) ---------------------------------
## Compartment scores per cluster; immune = mean expression of the immune markers > 0.3.
## In the original run this gave clusters 1, 5, 9, 12, 14; cluster 21 (score 0.28) was
## added after inspection (PTPRC 1.55, CD3D 0.11, EPCAM 0.10, PECAM1 0.16, DCN 0.20).
expr <- GetAssayData(merged, assay = "RNA", layer = "data")
mk <- list(immune = c("PTPRC", "CD3D", "CD3E", "CD68", "C1QA", "NKG7", "MS4A1", "CD79A"),
           stromal = c("DCN", "COL1A1", "COL3A1", "ACTA2"), epithelial = c("EPCAM", "KRT18", "KRT8", "MUC1"),
           endothelial = c("PECAM1", "VWF", "CDH5"))
mk <- lapply(mk, function(g) g[g %in% rownames(expr)])
comp <- t(sapply(levels(merged$seurat_clusters), function(cl) {
  cells <- colnames(merged)[merged$seurat_clusters == cl]
  sapply(mk, function(g) mean(colMeans(expr[g, cells, drop = FALSE])))
}))
print(round(comp, 2))
immune_clusters <- rownames(comp)[comp[, "immune"] > 0.3]
c21 <- colnames(merged)[merged$seurat_clusters == "21"]
if (mean(expr["PTPRC", c21]) > 0.2 &&
    max(mean(expr["CD3D", c21]), mean(expr["CD68", c21]), mean(expr["NKG7", c21])) > mean(expr["EPCAM", c21]))
  immune_clusters <- c(immune_clusters, "21")
immune <- subset(merged, subset = seurat_clusters %in% immune_clusters)
cat("immune clusters:", paste(immune_clusters, collapse = ", "), " cells:", ncol(immune), "\n")
rm(merged, expr); invisible(gc())

## ---- Step 4. Re-cluster immune cells (23 clusters at resolution 0.6) ---------------
DefaultAssay(immune) <- "RNA"
immune <- NormalizeData(immune, verbose = FALSE)
immune <- FindVariableFeatures(immune, nfeatures = 2000, verbose = FALSE)
immune <- ScaleData(immune, verbose = FALSE)
immune <- RunPCA(immune, npcs = 30, verbose = FALSE)
immune <- RunHarmony(immune, group.by.vars = "GSM", verbose = FALSE)
immune <- FindNeighbors(immune, reduction = "harmony", dims = 1:30, verbose = FALSE)
immune <- FindClusters(immune, resolution = 0.6, verbose = FALSE)
immune <- RunUMAP(immune, reduction = "harmony", dims = 1:30, verbose = FALSE)

## Marker scores used to assign clusters
expr <- GetAssayData(immune, assay = "RNA", layer = "data")
markers <- list(CD4_T = c("CD3D", "CD4", "IL7R"), CD8_T = c("CD3D", "CD8A", "CD8B"), Treg = c("FOXP3", "IL2RA", "CTLA4"),
                NK = c("NKG7", "GNLY", "KLRD1"), Macrophage = c("CD68", "C1QA", "C1QB"), Monocyte = c("FCN1", "S100A8", "VCAN"),
                B_cell = c("MS4A1", "CD79A"), Plasma = c("MZB1", "IGHG1"), cDC = c("CD1C", "FCER1A"), Mast = c("TPSAB1", "CPA3"))
score_mat <- t(sapply(levels(immune$seurat_clusters), function(cl) {
  cells <- colnames(immune)[immune$seurat_clusters == cl]
  sapply(markers, function(g) { g <- g[g %in% rownames(expr)]; mean(colMeans(expr[g, cells, drop = FALSE])) })
}))
print(round(score_mat, 2))

## ---- Step 5. Annotation (assigned after inspecting score_mat) -----------------------
## These cluster numbers refer to the original run. The analysis scripts relabel
## cluster 18 as neutrophils, 21 as cDCs and 22 as pDCs (lineage_v2; see
## v33_paper1_fig2_patch.R section 1).
cluster_annot <- c("0" = "CD8_T", "1" = "CD4_T", "2" = "CD4_T", "3" = "NK", "4" = "NK", "5" = "Monocyte",
                   "6" = "NK", "7" = "CD4_T", "8" = "Macrophage", "9" = "B_cell", "10" = "cDC", "11" = "Treg",
                   "12" = "Macrophage", "13" = "Monocyte", "14" = "CD4_T", "15" = "CD4_T", "16" = "NK",
                   "17" = "CD4_T", "18" = "Monocyte", "19" = "Plasma", "20" = "NK", "21" = "CD4_T", "22" = "Plasma")
new_labels <- cluster_annot[as.character(immune$seurat_clusters)]
names(new_labels) <- colnames(immune)
immune <- AddMetaData(immune, metadata = new_labels, col.name = "immune_subtype")
print(table(immune$immune_subtype, immune$group2))
saveRDS(immune, "objects/paper1_immune_annotated.rds")
