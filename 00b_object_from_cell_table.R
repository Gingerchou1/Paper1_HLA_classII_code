## =============================================================================
## 00b_object_from_cell_table.R
## Rebuilds paper1_immune_annotated.rds (58,956 immune cells) from the GEO count
## matrices and the deposited cell table, without re-running the stochastic steps
## (scDblFinder, Harmony, clustering, UMAP). Checked on 2026-12-17 against the object
## used for all analyses: identical cells, genes and counts (see README).
##
## Inputs
##   data/paper1_cells.csv.gz   one row per cell: cell name, sample (GSM), dataset,
##                              sample group, clusters, labels, UMAP coordinates
##   P1_DATA                    folder with GSE214411/, GSE179640/, GSE213216/ as
##                              downloaded from GEO (layout below)
## Output
##   objects/paper1_immune_annotated.rds  (read by the analysis scripts)
##
## Layout of P1_DATA
##   GSE214411/<GSM>/<GSM>_<label>_{matrix.mtx.gz,barcodes.tsv.gz,features.tsv.gz}
##   GSE179640/<GSM>_<label>_filtered_feature_bc_matrix.h5
##   GSE213216/<sample>/outs/filtered_feature_bc_matrix/ (GSM6690474: loose files)
## =============================================================================
## ---- Rebuild the analysed immune object from GEO count matrices + cell table ----
## Deterministic: the cells, their labels and the UMAP coordinates come from the cell
## table (paper1_cells.csv.gz); counts come from the GEO matrices. Per-sample gene
## filtering repeats the original CreateSeuratObject(min.cells = 3, min.features = 200)
## call, so the gene set matches the analysed object.
build_paper1_object <- function(cells, data_dir) {
  suppressPackageStartupMessages({ library(Seurat); library(Matrix) })
  old_opt <- options(Seurat.object.assay.version = "v5")   # the analysed object uses v5 assays
  on.exit(options(old_opt), add = TRUE)
  huang_file_label <- c(GSM6605431 = "EMS1", GSM6605432 = "EMS2", GSM6605433 = "EMS3", GSM6605434 = "EMS4",
                        GSM6605435 = "EMS5", GSM6605436 = "EMS6", GSM6605437 = "N1", GSM6605438 = "N2",
                        GSM6605439 = "N3", GSM6605440 = "N4", GSM7277296 = "N-5", GSM7277297 = "N-6",
                        GSM7277298 = "N-7")
  tan_h5 <- c(GSM6102534 = "GSM6102534_C03_Ctrl_filtered_feature_bc_matrix.h5",
              GSM6102537 = "GSM6102537_E01_EuE_filtered_feature_bc_matrix.h5")
  fonseca_sample <- c(GSM6574528 = "sample24", GSM6574539 = "sample35", GSM6574542 = "sample38",
                      GSM6574519 = "sample15", GSM6574525 = "sample21", GSM6574537 = "sample33",
                      GSM6574510 = "sample5", GSM6574511 = "sample7", GSM6574520 = "sample16",
                      GSM6574523 = "sample19", GSM6574530 = "sample26", GSM6574541 = "sample37",
                      GSM6690474 = "sample6", GSM6574518 = "sample14", GSM6574521 = "sample17",
                      GSM6574529 = "sample25", GSM6574531 = "sample27")
  read_sample <- function(gsm) {
    if (gsm %in% names(huang_file_label)) {
      d <- file.path(data_dir, "GSE214411", gsm); p <- paste0(gsm, "_", huang_file_label[[gsm]], "_")
      return(ReadMtx(mtx = file.path(d, paste0(p, "matrix.mtx.gz")), cells = file.path(d, paste0(p, "barcodes.tsv.gz")),
                     features = file.path(d, paste0(p, "features.tsv.gz"))))
    }
    if (gsm %in% names(tan_h5)) return(Read10X_h5(file.path(data_dir, "GSE179640", tan_h5[[gsm]])))
    if (gsm %in% names(fonseca_sample)) {
      d <- file.path(data_dir, "GSE213216"); sn <- fonseca_sample[[gsm]]
      if (gsm == "GSM6690474") {
        p <- paste0(gsm, "_", sn, "_")
        return(ReadMtx(mtx = file.path(d, paste0(p, "matrix.mtx.gz")), cells = file.path(d, paste0(p, "barcodes.tsv.gz")),
                       features = file.path(d, paste0(p, "features.tsv.gz"))))
      }
      return(Read10X(file.path(d, sn, "outs", "filtered_feature_bc_matrix")))
    }
    stop("unknown sample ", gsm)
  }
  gsms <- c(names(huang_file_label), names(tan_h5), names(fonseca_sample))
  gsms <- gsms[gsms %in% cells$GSM]
  if (!setequal(gsms, unique(cells$GSM))) stop("cell table contains samples not handled here")
  objs <- list()
  for (gsm in gsms) {
    mat <- read_sample(gsm)
    s <- CreateSeuratObject(mat, project = gsm, min.cells = 3, min.features = 200)
    cc <- cells$cell[cells$GSM == gsm]
    bc <- sub("^.*_", "", cc)
    miss <- setdiff(bc, colnames(s))
    if (length(miss)) stop(gsm, ": ", length(miss), " barcodes of the cell table are not in the matrix")
    s <- subset(s, cells = bc)
    s <- RenameCells(s, new.names = cc[match(colnames(s), bc)])
    objs[[gsm]] <- s
    message(sprintf("%s: %d cells", gsm, ncol(s)))
  }
  obj <- if (length(objs) > 1) merge(objs[[1]], objs[-1]) else objs[[1]]
  if (inherits(obj[["RNA"]], "Assay5")) obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
  obj <- obj[, cells$cell]
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  keep <- setdiff(names(cells), c("cell", "UMAP_1", "UMAP_2", "nCount_RNA", "nFeature_RNA", "percent.mt"))
  for (k in keep) obj[[k]] <- cells[[k]]
  obj <- NormalizeData(obj, verbose = FALSE)
  if (all(c("UMAP_1", "UMAP_2") %in% names(cells))) {
    emb <- as.matrix(cells[, c("UMAP_1", "UMAP_2")]); rownames(emb) <- cells$cell; colnames(emb) <- c("umap_1", "umap_2")
    obj[["umap"]] <- CreateDimReducObject(embeddings = emb, key = "umap_", assay = "RNA")
  }
  obj
}

## ---- run ----------------------------------------------------------------------
data_dir <- Sys.getenv("P1_DATA", "data/GEO")
cells <- read.csv(Sys.getenv("P1_CELLS", "data/paper1_cells.csv.gz"), stringsAsFactors = FALSE, check.names = FALSE)
obj <- build_paper1_object(cells, data_dir)
dir.create("objects", showWarnings = FALSE)
saveRDS(obj, file.path("objects", "paper1_immune_annotated.rds"))
message("Saved objects/paper1_immune_annotated.rds: ", ncol(obj), " cells, ", nrow(obj), " genes")
