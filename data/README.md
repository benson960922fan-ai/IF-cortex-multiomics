# Cortex multi-omics processed data — intermittent fasting study (Aging & Disease revision)

Processed data accompanying the manuscript on intermittent fasting (IF) and the cerebral
cortex of male C57BL/6 mice (Aging and Disease, revision, December 2026).
The raw sequencing data are in GEO:

- **ATAC-seq**: GEO Series **GSE290504**
- **RNA-seq**: GEO Series **GSE290224**

Reference assembly: **C57BL_6NJ_v1** (NCBI accession **GCA_001632555.1**, BioProject
PRJNA310854). The genome FASTA and gene GTF are deposited with the GEO series (they are
too large for this repository).

---

## Files

### ATAC-seq

| File | Rows | Description |
|---|---|---|
| `Cortex_ATAC_consensus_peak_counts.tsv.gz` | 136,374 | Raw integer read counts in the consensus peak set, one row per region. Columns: `seqnames`, `start`, `end`, `width`, `strand`, `AL1`–`AL8`, `IF9`–`IF16`. |
| `Cortex_ATAC_consensus_peaks.bed.gz` | 136,374 | The same consensus regions in BED format (0-based start), 3 columns plus name (`chr_start_end`). |
| `Cortex_ATAC_DARs_A_primary_DiffBind_FDR0.05_FC0.26.csv` | 8,268 | Primary DiffBind/DESeq2 analysis (specification A), significant regions (7,776 opening, 492 closing). |
| `Cortex_ATAC_DARs_B_stock_DESeq2_FDR0.05_FC0.26.csv` | 1,815 | Stock DESeq2 on the same count matrix (specification B; 1,510 opening, 305 closing). |
| `Cortex_ATAC_DARs_C_RLE_FDR0.05_FC0.26.csv` | 2,448 | DiffBind/DESeq2 with RLE normalisation (specification C; 1,310 opening, 1,138 closing). |
| `Cortex_ATAC_DARs_D_edgeR_TMM_FDR0.05_FC0.26.csv` | 612 | DiffBind/edgeR with TMM normalisation (specification D; 363 opening, 249 closing). |
| `Cortex_ATAC_DARs_E_background_FDR0.05_FC0.26.csv` | 15,003 | DiffBind/DESeq2 with background (15-kb bin) normalisation (specification E; 14,586 opening, 417 closing). |
| `Cortex_ATAC_DiffBind_DESeq2_default_FULL.tsv.gz` | 136,374 | Full per-region statistics for specification A. |
| `Cortex_ATAC_DiffBind_DESeq2_RLE_FULL.tsv.gz` | 136,374 | Full per-region statistics for specification C. |
| `Cortex_ATAC_DiffBind_edgeR_TMM_FULL.tsv.gz` | 136,374 | Full per-region statistics for specification D. |
| `Cortex_ATAC_DiffBind_DESeq2_background_FULL.tsv.gz` | 136,374 | Full per-region statistics for specification E. |
| `Cortex_ATAC_stock_DESeq2_FULL_results.tsv.gz` | 136,374 | Full per-region DESeq2 statistics for specification B. |

Columns of the DiffBind full/significant tables (A, C, D, E):
`seqnames, start, end, width, strand, Conc, Conc_IF, Conc_AL, Fold, p.value, FDR`.
`Fold` is the log2 fold change (IF relative to AL); `Conc` is the mean normalised
concentration. Columns of the stock DESeq2 tables (B):
`seqnames, start, end, width, strand, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj`.

**DAR definition (all specifications)**: FDR (Benjamini–Hochberg adjusted p-value) < 0.05
and |log2 fold change| ≥ 0.26 (≈ log2 1.2). "Opening" = higher in IF (Fold > 0);
"closing" = lower in IF.

**Consensus peaks**: all 16 libraries were merged with DiffBind 3.14.0
`dba.count()` defaults (`minOverlap = 2`, `summits = 200`), yielding 136,374 regions.

**Normalisation sensitivity (specifications A–E)**

| Spec. | Software | Normalisation |
|---|---|---|
| A (primary) | DiffBind 3.14.0, DESeq2 method | `DBA_NORM_LIB` (total deduplicated reads, `DBA_LIBSIZE_FULL`); local dispersion fit |
| B | DESeq2 1.44.0 directly on the count matrix | median-of-ratios; parametric dispersion fit; `results(alpha = 0.1)` (default independent filtering) |
| C | DiffBind 3.14.0, DESeq2 method | `DBA_NORM_RLE`, `DBA_LIBSIZE_PEAKREADS` |
| D | DiffBind 3.14.0, edgeR method | `DBA_NORM_TMM`, `DBA_LIBSIZE_PEAKREADS` |
| E | DiffBind 3.14.0, DESeq2 method | `DBA_NORM_NATIVE` with `background = TRUE` (15-kb background bins; csaw 1.40.0) |

### RNA-seq

| File | Rows | Description |
|---|---|---|
| `Cortex_RNA_gene_counts.tsv.gz` | 56,748 | Raw integer gene-level read counts for all quantified genes. Columns: `gene_id`, `gene_name`, `AL1`–`AL8`, `IF9`–`IF16`. |
| `Cortex_RNA_DESeq2_normalized_counts.tsv.gz` | 33,676 | DESeq2-normalised counts for the 33,676 genes that entered the differential-expression analysis (same layout as the raw count matrix). |
| `Cortex_RNA_DESeq2_FULL_results.tsv.gz` | 33,676 | Full DESeq2 results: `gene_id, gene_name, gene_chr, gene_start, gene_end, gene_strand, log2FoldChange, pvalue, padj, IFCgroup, ALCgroup` (last two are the group means of normalised counts). |
| `Cortex_RNA_DEGs_FDR0.05_FC1.2.csv` | 752 | Significant DEGs: padj < 0.05 and |log2 fold change| > log2(1.2) = 0.263 (429 up, 323 down). |

### Metadata

| File | Description |
|---|---|
| `Cortex_sample_metadata.csv` | One row per library (n = 16): `sample_id` (as used in this dataset: AL1–AL8, IF9–IF16), `original_sample_id` (ALC1–ALC8, IFC9–IFC16 as originally labelled), `group` (AL / IF), `replicate`, `genome_assembly`, and empty columns for the GEO sample accessions (`GEO_RNA_sample`, `GEO_ATAC_sample`) to be filled from the GEO records. |

Sample naming: **AL1–AL8 = ALC1–ALC8** (ad libitum), **IF9–IF16 = IFC9–IFC16**
(intermittent fasting). The ATAC and RNA libraries are matched by sample.

---

## Software

R 4.4.1; DiffBind 3.14.0; DESeq2 1.44.0; edgeR 4.2.2; limma 3.60.6; csaw 1.40.0;
mixOmics 6.28.0; glmnet 4.1.10; clusterProfiler 4.12.6; org.Mm.eg.db 3.19.1;
ComplexHeatmap 2.20.0; pheatmap 1.0.13.

## Code

Analysis scripts (differential accessibility and normalisation sensitivity; DIABLO
fitting, cross-validation and permutation; LASSO network and stability; figure
generation) are available at **https://github.com/[GitHub URL]** and archived at
**Zenodo [DOI]**.

## Citation

If you use these data, please cite the corresponding article and the GEO accessions
(GSE290504, GSE290224).

## Contact

Yibo Fan / Xiangyuan Peng — corresponding authors.
