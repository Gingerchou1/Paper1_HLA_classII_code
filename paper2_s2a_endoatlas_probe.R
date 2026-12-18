## =============================================================================
## Paper 2 第 2a 階段：EndoAtlas（GSE266265）結構檢查與瘦身
##
## 只做兩件事：
##   1. 讀一次完整物件，回報欄位與標籤，確認 ENDO／CTL、註釋、週期有沒有
##   2. 只存 raw counts 與 metadata，之後的分析不必再載入完整物件
##
## 這支腳本不做任何差異分析，也不看任何基因的組間結果。複現規格已先鎖定在
## 專案的 claude/Paper2_audit_record.md。
##
## 用法：下載完成、大小確認後，source(file.choose(), encoding = "UTF-8")
## 載入很吃記憶體，請先關掉其他 R session 與大型程式。
## 跑完上傳 ~/scRNA_paper2/paper2_s2a_report.zip
## =============================================================================
options(warn = 1, stringsAsFactors = FALSE)
OUT_DIR <- Sys.getenv("P2_OUT", path.expand("~/scRNA_paper2"))
ATLAS   <- Sys.getenv("P2_ATLAS", file.path(OUT_DIR, "GSE266265", "GSE266265_EndoAtlas.rds"))
EXPECT  <- as.numeric(Sys.getenv("P2_ATLAS_SIZE", "41729517596"))
CACHE   <- file.path(OUT_DIR, "cache_s2")
REPORT  <- file.path(OUT_DIR, "report_s2a")
dir.create(CACHE,  recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
LOG <- file(file.path(REPORT, "run_log.txt"), open = "wt"); sink(LOG, split = TRUE)
step <- function(x) cat("\n==== [", format(Sys.time(), "%H:%M:%S"), "] ", x, " ====\n", sep = "")

step("0. 檔案檢查")
if (!file.exists(ATLAS)) stop("找不到 ", ATLAS)
sz <- file.size(ATLAS)
cat(sprintf("%s\n大小 %.0f bytes（應為 %.0f）\n", ATLAS, sz, EXPECT))
if (sz != EXPECT) stop("檔案大小不對，下載尚未完成。請先用 curl 續傳，不要載入。")
suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })

step("1. 判斷檔案格式")
hex <- function(b) paste(sprintf("%02x", as.integer(b)), collapse = " ")
asc <- function(b) { x <- as.integer(b); x[x < 32L | x > 126L] <- 46L; rawToChar(as.raw(x)) }
has <- function(b, x) { x <- as.raw(x); length(b) >= length(x) && identical(b[seq_along(x)], x) }
peek <- function(con, n = 64L) { on.exit(close(con)); readBin(con, "raw", n) }

con <- file(ATLAS, "rb", raw = TRUE)
h <- readBin(con, "raw", 64L); seek(con, sz - 32, origin = "start"); tl <- readBin(con, "raw", 32L); close(con)
cat("開頭 hex  ：", hex(h[1:24]), "\n開頭 ascii：", asc(h[1:24]), "\n結尾 hex  ：", hex(tl), "\n")
ft <- suppressWarnings(tryCatch(system2("file", shQuote(ATLAS), stdout = TRUE, stderr = TRUE), error = function(e) ""))
cat("file 指令 ：", ft, "\n")

outer <- if (has(h, c(0x1f, 0x8b))) "gzip" else if (has(h, charToRaw("BZh"))) "bzip2" else
  if (has(h, c(0xfd, 0x37, 0x7a, 0x58, 0x5a))) "xz" else if (has(h, c(0x28, 0xb5, 0x2f, 0xfd))) "zstd" else
  if (has(h, c(0x89, 0x48, 0x44, 0x46))) "hdf5" else if (has(h, charToRaw("PK"))) "zip" else "none"
inner <- h; nested <- FALSE
if (outer %in% c("gzip", "bzip2", "xz")) {
  inner <- peek(gzfile(ATLAS, "rb"))
  cat("解壓後開頭：", hex(inner[1:24]), "\n          ：", asc(inner[1:24]), "\n")
  if (has(inner, c(0x1f, 0x8b))) {
    nested <- TRUE
    inner <- peek(gzcon(gzfile(ATLAS, "rb")))
    cat("第二層開頭：", hex(inner[1:24]), "\n          ：", asc(inner[1:24]), "\n")
  }
}
kind <- if (has(inner, charToRaw("RDX")) || has(inner, charToRaw("RDA")) || has(inner, charToRaw("RDB"))) "rdata" else
  if (has(inner, charToRaw("X\n")) || has(inner, charToRaw("A\n")) || has(inner, charToRaw("B\n"))) "rds" else "unknown"
cat(sprintf("判定：外層 %s，內容 %s%s\n", outer, kind, if (nested) "（兩層 gzip）" else ""))
if (kind == "unknown")
  stop("無法自動判定格式，先不要重新下載。請把上面「開頭 hex」到「判定」這幾行貼給我。")

step("2. 載入完整物件（可能要 10–30 分鐘）")
t0 <- Sys.time()
src <- function() if (nested) gzcon(gzfile(ATLAS, "rb")) else ATLAS
if (kind == "rds") {
  x <- src(); obj <- readRDS(x); if (inherits(x, "connection")) close(x)
} else {
  e <- new.env(parent = emptyenv()); x <- src()
  nm <- load(x, envir = e); if (inherits(x, "connection")) close(x)
  cat("檔案內的物件：", paste(nm, collapse = ", "), "\n")
  cat("類別：", paste(vapply(nm, function(n) class(e[[n]])[1], ""), collapse = ", "), "\n")
  hit <- nm[vapply(nm, function(n) inherits(e[[n]], "Seurat"), TRUE)]
  if (!length(hit)) stop("檔案內沒有 Seurat 物件，請把上面兩行貼給我")
  obj <- e[[hit[1]]]; rm(e)
}
cat("載入耗時：", format(round(difftime(Sys.time(), t0, units = "mins"), 1)), "\n")
cat("物件類別：", paste(class(obj), collapse = ", "), "\n")
if (!inherits(obj, "Seurat")) {
  utils::str(obj, max.level = 1, give.attr = FALSE)
  stop("不是 Seurat 物件，請把上面的結構貼給我")
}
cat("Seurat 物件版本：", tryCatch(as.character(obj@version), error = function(e) "未知"), "\n")
if (any(vapply(SeuratObject::Assays(obj), function(a)
  is.null(tryCatch(SeuratObject::Layers(obj[[a]]), error = function(e) NULL)), TRUE))) {
  cat("舊版物件，更新結構\n"); obj <- SeuratObject::UpdateSeuratObject(obj)
}

asy <- SeuratObject::Assays(obj)
cat("assays：", paste(asy, collapse = ", "), "\n")
cat("預設 assay：", SeuratObject::DefaultAssay(obj), "\n")
cat("reductions：", paste(SeuratObject::Reductions(obj), collapse = ", "), "\n")
for (a in asy) cat(sprintf("  %s（%s）layers：%s\n", a, class(obj[[a]])[1],
                           paste(SeuratObject::Layers(obj[[a]]), collapse = ", ")))

step("3. 取出 raw counts")
use <- if ("RNA" %in% asy) "RNA" else asy[1]
ly  <- grep("^counts", SeuratObject::Layers(obj[[use]]), value = TRUE)
if (!length(ly)) stop(use, " 沒有 counts layer，請把上面的 layers 貼給我")
cat("使用 assay", use, "，counts layers", length(ly), "個\n")
if (length(ly) == 1) {
  cts <- SeuratObject::LayerData(obj, assay = use, layer = ly)
} else {
  parts <- lapply(ly, function(l) SeuratObject::LayerData(obj, assay = use, layer = l))
  g <- rownames(obj[[use]])
  parts <- lapply(parts, function(m) {
    idx <- match(rownames(m), g); tm <- as(m, "TsparseMatrix")
    Matrix::sparseMatrix(i = idx[tm@i + 1L], j = tm@j + 1L, x = tm@x,
                         dims = c(length(g), ncol(m)), dimnames = list(g, colnames(m)))
  })
  cts <- do.call(cbind, parts); rm(parts)
}
cts  <- as(cts, "CsparseMatrix")
meta <- obj[[]]
cat(sprintf("counts：%d 基因 × %d 細胞\n", nrow(cts), ncol(cts)))
if (ncol(cts) != nrow(meta) || !setequal(colnames(cts), rownames(meta)))
  stop("counts 與 metadata 的細胞對不起來")
cts <- cts[, rownames(meta)]
smp <- cts@x[seq_len(min(1e6, length(cts@x)))]
cat(sprintf("數值檢查：最小 %.3f，最大 %.0f，整數比例 %.3f\n", min(smp), max(smp), mean(smp == round(smp))))
if (mean(smp == round(smp)) < 0.999) cat("!! 看起來不是 raw counts，請先別往下做\n")

step("4. 存瘦身檔，釋放記憶體")
save_atomic <- function(x, path) { tmp <- paste0(path, ".tmp"); saveRDS(x, tmp); invisible(file.rename(tmp, path)) }
save_atomic(cts,  file.path(CACHE, "endoatlas_counts.rds"))
save_atomic(meta, file.path(CACHE, "endoatlas_meta.rds"))
cat(sprintf("counts 檔 %.1f GB，metadata 檔 %.2f GB\n",
            file.size(file.path(CACHE, "endoatlas_counts.rds")) / 1e9,
            file.size(file.path(CACHE, "endoatlas_meta.rds")) / 1e9))
genes <- rownames(cts)
rm(obj, cts); invisible(gc(FALSE))

step("5. metadata 結構（只列欄位與標籤，不做組間比較）")
summ <- do.call(rbind, lapply(colnames(meta), function(k) {
  v <- meta[[k]]
  data.frame(column = k, type = class(v)[1], n_unique = length(unique(v)), n_na = sum(is.na(v)),
             examples = paste(utils::head(unique(as.character(v)), 6), collapse = " | "))
}))
utils::write.table(summ, file.path(REPORT, "1_metadata_columns.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(summ, row.names = FALSE, right = FALSE)

lab <- summ$column[summ$n_unique <= 100 & summ$type %in% c("character", "factor", "logical", "integer")]
vals <- do.call(rbind, lapply(lab, function(k) {
  t <- table(as.character(meta[[k]]), useNA = "ifany")
  data.frame(column = k, value = names(t), n_cells = as.integer(t))
}))
utils::write.table(vals, file.path(REPORT, "2_metadata_values.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n=== 可能的組別欄位 ===\n")
for (k in lab) {
  u <- unique(as.character(meta[[k]]))
  if (any(grepl("ENDO|CTL|control|endometriosis", u, ignore.case = TRUE))) cat(k, "：", paste(utils::head(u, 8), collapse = ", "), "\n")
}
cat("\n=== 可能的週期欄位 ===\n")
for (k in colnames(meta)) if (grepl("phase|cycle|stage", k, ignore.case = TRUE)) {
  cat(k, "：", paste(utils::head(unique(as.character(meta[[k]])), 8), collapse = ", "), "\n")
}
for (k in setdiff(lab, grep("phase|cycle|stage", colnames(meta), ignore.case = TRUE, value = TRUE))) {
  u <- unique(as.character(meta[[k]]))
  if (any(grepl("prolif|secret", u, ignore.case = TRUE))) cat(k, "（依內容）：", paste(utils::head(u, 8), collapse = ", "), "\n")
}
cat("\n=== 可能的內皮／血管註釋 ===\n")
for (k in lab) {
  u <- unique(as.character(meta[[k]]))
  h <- u[grepl("endo.?thel|^EC|vascul|venous|arter|capill|lymphatic|peri.?cyte|smooth|mural|SMC", u, ignore.case = TRUE)]
  if (length(h)) cat(k, "：", paste(h, collapse = ", "), "\n")
}
writeLines(genes, file.path(REPORT, "3_gene_names.txt"))
utils::capture.output(sessionInfo(), file = file.path(REPORT, "session_info.txt"))

zf <- file.path(OUT_DIR, "paper2_s2a_report.zip")
sink(); close(LOG)
zc <- Sys.which("zip")
if (nzchar(zc)) {
  old <- setwd(OUT_DIR); if (file.exists(zf)) file.remove(zf)
  utils::zip(basename(zf), "report_s2a", flags = "-r9Xq", zip = zc); setwd(old)
  cat("完成。請上傳：", zf, "\n")
} else cat("完成，請壓縮後上傳：", REPORT, "\n")
