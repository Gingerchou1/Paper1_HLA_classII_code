# Donor-associated variation complicates interpretation of HLA class II expression in endometriosis single-cell data — analysis code

Code and cell-level annotations for the reanalysis of public single-cell RNA-seq data of eutopic endometrium
(Huang2023, Tan2022, Fonseca2023), the external datasets GSE130435 and GSE203191, the independent cohort
GSE266265, and the in-silico read-assignment simulation.

All files are in the top folder of the repository. Scripts are deposited as they were run. File names are the ones used during the analysis; comments and console
messages are partly in Chinese. Paths default to the authors' machine (`/Users/ycchou/Documents/scRNA`); most
scripts read the base folder from the environment variable `PAPER1_BASE`.

## Data

| Source | Accession / release | Used for |
|---|---|---|
| Huang et al. 2023 | GEO GSE214411 (13 donors) | discovery cohort (7 control vs 6 endometriosis) |
| Tan et al. 2022 | GEO GSE179640 (GSM6102534, GSM6102537) | annotation |
| Fonseca et al. 2023 | GEO GSE213216 (17 samples) | annotation |
| FACS-sorted endometrial macrophages | GEO GSE130435 | external dataset (Fig. 5A, Fig. S7) |
| Menstrual effluent | GEO GSE203191 | external dataset (Fig. 5, Fig. S7, Table S10) |
| EndoAtlas | GEO GSE266265 (`GSE266265_EndoAtlas.rds`) | independent cohort (Fig. 6, Table S11) |
| IPD-IMGT/HLA | release 3.66.0 | simulation (Table S5) |
| Ensembl gene annotation | releases 93 and 98 (Cell Ranger references) | Table S2, simulation |

`metadata_32samples_VERIFIED.csv` lists the 32 samples with dataset, sample group, platform and hormone status.
`paper1_cells.csv.gz` has one row per analysed immune cell (58,956 cells): cell name, sample (GSM), dataset,
sample group, QC metrics, cluster (resolution 0.6), original label (`immune_subtype`), final label (`lineage_v2`)
and UMAP coordinates.

## The analysed object

All analyses start from `objects/paper1_immune_annotated.rds`.

- `00b_object_from_cell_table.R` rebuilds it from the GEO count matrices and `paper1_cells.csv.gz`.
  Checked on 2026-12-17 against the object used for all analyses: the same 58,956 cells and 35,520 genes,
  identical UMI counts (202,722,112 in total; no cell–gene value differs) and identical normalized values,
  QC metrics and labels.
- `00a_build_object_console_record.R` records how the object was first built (per-sample QC and
  scDblFinder, Harmony integration of 233,726 cells, selection of immune clusters, re-clustering and annotation).
  These steps were run interactively in the R console; scDblFinder, Harmony and clustering are stochastic, so a
  re-run may not give identical cells or cluster numbers.

## Run order

1. `00b_object_from_cell_table.R`
2. `v33_paper1_fig2_patch.R` — main analysis (sections 1–7). Then, in the same R session:
   `v33d_supp_figs.R`, `v17c_macrophage_pca.R`, `v17f_assembly.R`, `v17g_fixes.R`.
   `v17b_patch.R` reads the tables written by the main script from `SUBMISSION_7v6/v17_outputs`; the v33 main
   script writes to `SUBMISSION_7v6/v33_outputs`, so point one of them at the other folder.
   `v12_fill_values.R` (macrophage DE re-run and GO enrichment) and `paper1_figS1_qc.R` run on their own.
3. External datasets: `gse130435_validation.R`, `gse203191_inspect.R` (write the per-gene,
   pseudobulk and module-score tables to `supplementary/`), then `v17e_external.R` and `v17h_figure5.R`.
4. Independent cohort and molecular cycle phase: `paper2_s2a_endoatlas_probe.R` (extracts counts and metadata
   from `GSE266265_EndoAtlas.rds`), `paper2_s1_endothelial_triage.R` (Huang2023 counts and compartment annotation
   used for macrophage re-identification), then `paper1_extra_checks.R` (part A, GSE266265; part B, marker-based
   cycle phase) and `make_fig6.R`.
5. Simulation (Python): `hla_tools.py build-panel`, `simulate` and `sim-summary` produce the per-sequence files
   `insilico_allele_e93.tsv` and `insilico_allele_e98.tsv`; `make_s5.py e93=insilico_allele_e93.tsv
   e98=insilico_allele_e98.tsv` writes Table S5; `hla_tools.py cmp-gtf` writes Table S2.
   Settings: 60 reads of 150 nt per sequence, read start 350 ± 120 nt upstream of the 3′ end, 0.2% base errors,
   seed 7; STAR (default parameters); featureCounts `-s 1 -R CORE --fracOverlap 0.5`, multi-mapping reads not
   counted. `sim-summary` averages over all sequences of an allele group, counting sequences without reads in a
   category as zero (versions before 2026-12-16 did not and should not be used).

## Figures and tables

| Item | Script |
|---|---|
| Fig. 1 | `v33_paper1_fig2_patch.R` §2, assembled in `v17f_assembly.R` §5 |
| Fig. 2 | `v33_paper1_fig2_patch.R` §4 |
| Fig. 3 | `v17b_patch.R` (within-group correlations and permutation tests) |
| Fig. 4 | `v33_paper1_fig2_patch.R` §6 |
| Fig. 5 | `v17e_external.R` (5B), `v17h_figure5.R` (final figure) |
| Fig. 6 | `paper1_extra_checks.R` part A → `make_fig6.R` |
| Fig. S1 | `paper1_figS1_qc.R` |
| Fig. S2, S5 | `v33d_supp_figs.R` |
| Fig. S3 | `v17c_macrophage_pca.R` |
| Fig. S4 | `v17b_patch.R` |
| Fig. S6 | `v33_paper1_fig2_patch.R` §7 |
| Fig. S7 | `v17e_external.R` |
| Table S1 | `v33_paper1_fig2_patch.R` §6 (count-based markers, cDC-only HLA-DQA2 share) |
| Table S2 | `hla_tools.py cmp-gtf` |
| Table S3 | `v33_paper1_fig2_patch.R` §3 |
| Table S4 | `v17b_patch.R` |
| Table S5 | `make_s5.py` |
| Table S6 | `v33_paper1_fig2_patch.R` §1 |
| Table S7 | `v17g_fixes.R` (unfiltered macrophage results, including CIITA) |
| Table S8 | `v12_fill_values.R` §9 |
| Table S9a | `v33_paper1_fig2_patch.R` §6 |
| Table S9b–f | `paper1_extra_checks.R` part B |
| Table S10 | `v17e_external.R` |
| Table S11a–g | `paper1_extra_checks.R` part A |

## Script history

- `v33_paper1_fig2_patch.R` supersedes `v17_paper1B_analysis_FIXED.R`: cycle phase of N3 (GSM6605439) set to
  proliferative as in GEO, the phase-subset analysis removed, the cDC-only HLA-DQA2 share added, and figure labels
  changed from reads to UMIs/counts. Other numbers are unchanged. In release v1.0.2 the label of the four Fonseca2023
  peritoneal samples recorded in GEO as "No endometriosis detected" was changed from "no visible lesion" to
  "no endometriosis detected" (Fig. 1D, Fig. S2); no numbers changed.
- `v33d_supp_figs.R` is `v17d_supp_figs.R` with the Fig. S5A axis title changed to UMIs and the dplyr verbs
  written with their namespace (`dplyr::count` is masked by `matrixStats::count` when that package is attached later).
- `v17e_external.R` is the corrected version of 2026-11-01 13:48 (namespaced dplyr verbs).
- `make_fig6.R` produced the submitted Figure 6 (2026-11-04, Linux). Re-run on 2026-12-18 on macOS from the same
  input tables, which are identical to Tables S11a–c and S11f, it gave the same figure; renderings differ only in
  font and by a few pixels of layout. The PDF copy is now optional because `cairo_pdf` is missing from some R builds.
- Development versions not used for the reported results (v13–v16, `v17_paper1B_analysis.R` and earlier
  validation drafts) are not included.

## Software

R 4.6.1 with Seurat 5.5.1, SeuratObject 5.4.0, harmony 2.0.5, scDblFinder 1.26.7, DESeq2 1.52.0,
clusterProfiler 4.20.0 (org.Hs.eg.db 3.23.1) and pwr 1.3.0; Python 3 with pandas; STAR and featureCounts
(Subread). `sessionInfo.txt` lists the R session of the final run (2026-12-17).

## Citation and license

Shen-Yu Lu and Ya-Ching Chou, Institute of Molecular Medicine, National Tsing Hua University, Hsinchu, Taiwan.
Citation details are in `CITATION.cff` (GitHub shows them under "Cite this repository"); the archived release has a
Zenodo DOI. Code and annotations are released under the MIT License (`LICENSE`).
