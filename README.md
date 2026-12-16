# Intermittent fasting and cortical multi-omics — code and processed data

Code and processed data accompanying the manuscript on intermittent fasting (IF) and the
cerebral cortex of male C57BL/6 mice (*Aging and Disease*, revision, December 2026).

- Raw sequencing data: GEO **GSE290504** (ATAC-seq) and **GSE290224** (RNA-seq)
- Reference assembly: **C57BL_6NJ_v1** (GCA_001632555.1; PRJNA310854)
- Archived version: Zenodo **[DOI]** — https://doi.org/10.5281/zenodo.[DOI]

## Repository layout

```
data/                          processed data (see data/README.md for file-by-file description)
code/
  01_Supporting_Analyses/      QC, DIABLO, LASSO, physiology, motif q-values
  02_Response_Scripts/         Script_01 ... Script_14 (main analysis and figure scripts)
  03_Original_Analysis/        original DIABLO / LASSO fitting scripts
  figures_revision/            scripts used to re-export figures for the revised manuscript
```

`data/README.md` describes every file, its columns, the DAR/DEG thresholds and the five
normalisation specifications (A–E) reported in Supplementary Table 10. `data/MD5SUMS.txt`
lists checksums for the data files.

## Software

R 4.4.1; DiffBind 3.14.0; DESeq2 1.44.0; edgeR 4.2.2; limma 3.60.6; csaw 1.40.0;
mixOmics 6.28.0; glmnet 4.1.10; clusterProfiler 4.12.6; org.Mm.eg.db 3.19.1;
ComplexHeatmap 2.20.0; pheatmap 1.0.13.

## Notes on the scripts

- The scripts are the versions used for the analyses and figures; several contain
  absolute paths from the authors' local machine (e.g. `/Users/.../Desktop/...`) and read
  intermediate files that are not all deposited here. Adjust the path variables at the top
  of each script before re-running.
- `code/figures_revision/` contains the scripts used to re-export Figures 2e, 3, 4f and 5d
  with enlarged internal labels for the revised manuscript.

## Citation

If you use these data or code, please cite the article and the GEO accessions
(GSE290504, GSE290224).
