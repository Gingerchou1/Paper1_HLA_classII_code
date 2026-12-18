## =============================================================================
## make_fig6.R — Figure 6 (independent cohort, GSE266265)
## Draws Figure 6 from the tables written by paper1_extra_checks.R (part A):
## A2_macrophage_classII_DE.tsv, A3_offsets_by_donor.tsv, A3_offset_variance.tsv,
## A4_fingerprint.tsv. The Huang2023 estimates shown for comparison are the
## macrophage log2 fold changes reported in Table S7.
## Usage: Rscript make_fig6.R  (set P1_EXTRA_REPORT to the folder with the tables)
## =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
R <- Sys.getenv("P1_EXTRA_REPORT", "report_p1_extra"); OUT <- Sys.getenv("P1_FIG_OUT", "figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) read.delim(file.path(R, f), check.names = FALSE, stringsAsFactors = FALSE)

HIGH <- c("HLA-DQA1", "HLA-DQB1", "HLA-DRB1"); DP <- c("HLA-DPB1", "HLA-DPA1")
LOW <- c("HLA-DRA", "CD74", "HLA-DMA", "HLA-DMB")
cls <- function(g) factor(ifelse(g %in% HIGH, "Highly\npolymorphic", ifelse(g %in% DP, "Polymorphic\n(DP)", "Minimally\npolymorphic\nor non-HLA")),
                          levels = c("Highly\npolymorphic", "Polymorphic\n(DP)", "Minimally\npolymorphic\nor non-HLA"))
COL <- c(Control = "#4F9BD9", Endometriosis = "#E2483D")
th <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
                                       axis.text.y = element_text(face = "italic"))

## ---- A: macrophage log2 fold changes (GSE266265 primary model) with Huang2023 ----
de <- rd("A2_macrophage_classII_DE.tsv"); de <- de[de$model == "primary" & de$gene %in% c(HIGH, DP, LOW), ]
huang <- c(`HLA-DQA1` = 1.62, `HLA-DQB1` = 1.31, `HLA-DRB1` = 1.43, `HLA-DPB1` = 0.66, `HLA-DPA1` = 0.82,
           `HLA-DRA` = 0.66, CD74 = 0.37, `HLA-DMA` = 0.20, `HLA-DMB` = -0.01)       # Table S7 (Huang2023, 7 vs 6 donors)
ord <- rev(c(HIGH, DP, LOW))
a <- rbind(data.frame(gene = de$gene, lfc = de$log2FoldChange, lo = de$ci_lo, hi = de$ci_hi, src = "GSE266265 (23 vs 33 donors)"),
           data.frame(gene = names(huang), lfc = unname(huang), lo = NA, hi = NA, src = "Huang2023 (7 vs 6 donors)"))
a$gene <- factor(a$gene, levels = ord); a$cls <- cls(as.character(a$gene))
a$src <- factor(a$src, levels = c("GSE266265 (23 vs 33 donors)", "Huang2023 (7 vs 6 donors)"))
pA <- ggplot(a, aes(lfc, gene)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbar(data = a[!is.na(a$lo), ], aes(xmin = lo, xmax = hi), width = 0.25, colour = "grey20") +
  geom_point(aes(shape = src), size = 2.6, fill = "white", stroke = 0.9) +
  scale_shape_manual(values = c(16, 21), name = NULL) +
  facet_grid(cls ~ ., scales = "free_y", space = "free_y", switch = NULL) +
  labs(x = "log2 fold change in macrophages,\nendometriosis vs control (95% CI)", y = NULL) +
  th + theme(legend.position = "bottom", legend.direction = "vertical", strip.text.y = element_text(angle = 0, size = 8.5))

## ---- C (bottom): donor offsets relative to HLA-DRA, centred on each gene's median ----
off <- rd("A3_offsets_by_donor.tsv")
gb <- c(HIGH, "CD74", "HLA-DMA", "HLA-DMB")
b <- do.call(rbind, lapply(gb, function(g) data.frame(gene = g, status = off$status, y = off[[g]] - median(off[[g]]))))
b$status <- ifelse(b$status == "CTL", "Control", "Endometriosis")
b$gene <- factor(b$gene, levels = gb)
b$cls <- factor(ifelse(b$gene %in% HIGH, "Highly polymorphic", "Minimally polymorphic or non-HLA"),
                levels = c("Highly polymorphic", "Minimally polymorphic or non-HLA"))
sdv <- rd("A3_offset_variance.tsv"); sdl <- setNames(sprintf("SD %.2f", sdv$residual_sd), sdv$gene)
lab <- data.frame(gene = factor(gb, levels = gb), cls = factor(ifelse(gb %in% HIGH, "Highly polymorphic", "Minimally polymorphic or non-HLA"),
                  levels = levels(b$cls)), y = max(b$y) + 0.35, txt = sdl[gb])
set.seed(1)
pB <- ggplot(b, aes(gene, y)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_point(aes(fill = status), shape = 21, colour = "grey15", stroke = 0.3, size = 2,
             position = position_jitter(width = 0.18, height = 0)) +
  geom_text(data = lab, aes(gene, y, label = txt), size = 3, colour = "grey25") +
  scale_fill_manual(values = COL, name = NULL) +
  facet_grid(. ~ cls, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "Macrophage offset relative to HLA-DRA,\nlog2(CPM + 1), centred on the median") +
  th + theme(axis.text.y = element_text(face = "plain"), axis.text.x = element_text(face = "italic"), legend.position = "bottom")

## ---- B (top right): Spearman correlation of residual offsets, macrophages vs other populations ----
fp <- rd("A4_fingerprint.tsv")
fp$pop <- ifelse(grepl("cDC$", fp$pair), "cDC", "Endothelial")
fp$gene <- factor(fp$gene, levels = rev(gb))
fp$txt <- ifelse(is.na(fp$rho) | fp$n < 20, sprintf("n = %d", fp$n), sprintf("%.2f\n(n = %d)", fp$rho, fp$n))
fp$rho_show <- ifelse(fp$n < 20, NA, fp$rho)
pC <- ggplot(fp, aes(pop, gene, fill = rho_show)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = txt), size = 3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1),
                       na.value = "grey85", name = "Spearman\nρ") +
  labs(x = "Population compared with macrophages", y = NULL) +
  th + theme(panel.grid = element_blank())

fig <- (pA | pC) / pB + plot_layout(heights = c(1.15, 1)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 15))
## panel tags follow the patchwork layout: A = pA, B = pC, C = pB
ggsave(file.path(OUT, "Figure_6.png"), fig, width = 11, height = 10, dpi = 300)
## PDF copy (optional): cairo_pdf is not available in every R build (e.g. some macOS installations)
pdf_ok <- tryCatch({ ggsave(file.path(OUT, "Figure_6.pdf"), fig, width = 11, height = 10, device = cairo_pdf)
                     file.exists(file.path(OUT, "Figure_6.pdf")) },
                   warning = function(w) FALSE, error = function(e) FALSE)
if (!pdf_ok) message("Figure_6.pdf not written (cairo_pdf unavailable); Figure_6.png is complete")
cat("ok\n")
