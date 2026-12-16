#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Builds 05_Supplementary_Tables/Supplementary_Tables_S1-S9.xlsx and
   03_Checklist/Revision_Checklist.xlsx"""

import csv
import os
import pandas as pd
import openpyxl
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
from openpyxl.utils import get_column_letter

BASE = "/Users/fanyibo/Desktop/A&D revision 2"
OUT = f"{BASE}/04_Supporting_Analyses/outputs"
XLSX = f"{BASE}/05_Supplementary_Tables/Supplementary_Tables_S1-S9.xlsx"

HDR_FILL = PatternFill("solid", fgColor="1F3B57")
HDR_FONT = Font(color="FFFFFF", bold=True, size=10)
TITLE_FONT = Font(bold=True, size=12, color="1F3B57")
WRAP = Alignment(wrap_text=True, vertical="top")


def style_sheet(ws, title, note=None, nrows=1):
    """Write a title row and a note row above the header block."""
    ws.insert_rows(1, 2)
    ws["A1"] = title
    ws["A1"].font = TITLE_FONT
    if note:
        ws["A2"] = note
        ws["A2"].font = Font(italic=True, size=9, color="555555")
    # style header (now row 3)
    for c in ws[3]:
        c.fill = HDR_FILL
        c.font = HDR_FONT
        c.alignment = Alignment(wrap_text=True, vertical="center")
    ws.freeze_panes = "A4"
    for col in ws.columns:
        letter = get_column_letter(col[0].column)
        width = max((len(str(c.value)) for c in col if c.value is not None), default=10)
        ws.column_dimensions[letter].width = min(max(11, width + 2), 60)


wb = openpyxl.Workbook()
wb.remove(wb.active)

# ---------------------------------------------------------------- S1 QC
src = "/Users/fanyibo/Desktop/New Figures/Figure 1/Figure 1/Supplymentary table 1.xlsx"
xl = pd.ExcelFile(src)
mapping = pd.read_excel(xl, "Mapping_Summary")
frip = pd.read_excel(xl, "FRiP")
tss = pd.read_excel(xl, "TSS_Enrichment_Score")
lib = pd.read_excel(xl, "Library_Complexity")
peaks = pd.read_excel(xl, "Peak_Counts_Summary")

peaks["Sample"] = peaks["sample id"].astype(str).str.extract(r"^(ALC\d+|IFC\d+)")
lib["Sample"] = lib["Sample"].astype(str).str.replace(r"\.bam$", "", regex=True)

s1 = mapping.copy()
s1 = s1.merge(frip[["Sample", "FRiP"]], on="Sample", how="left")
s1 = s1.merge(tss[["Sample_ID", "TSS_Enrichment_Score"]], left_on="Sample",
              right_on="Sample_ID", how="left").drop(columns=["Sample_ID"])
s1 = s1.merge(lib[["Sample", "NRF", "PBC1", "PBC2"]], on="Sample", how="left")
s1 = s1.merge(peaks[["Sample", "peak counts"]].rename(columns={"peak counts": "Peak_count"}),
              on="Sample", how="left")
s1["Group"] = s1["Sample"].str.startswith("IF").map({True: "IF", False: "AL"})
s1["Mapped_MT_PT"] = "not determined (no mitochondrial contig in the custom assembly)"
order = ["Sample", "Group", "Clean_reads", "Mapped_MT_PT", "Mapped_non_MT_PT",
         "Unique_mapped", "Unique_mapped_Deduplicated", "FRiP", "TSS_Enrichment_Score",
         "NRF", "PBC1", "PBC2", "Peak_count"]
s1 = s1[order]

ws = wb.create_sheet("S1_ATAC_QC")
ws.append(list(s1.columns))
for r in s1.itertuples(index=False):
    ws.append(list(r))
style_sheet(ws, "Supplementary Table S1. Per-sample ATAC-seq quality metrics (n = 16 cortical libraries)",
            "Mitochondrial fractions are reported as not determined: the custom C57BL/6NJ assembly has no "
            "mitochondrial contig, so mitochondrial reads could not align or be counted. The previously reported "
            "'0 (0.00%)' value is therefore zero by construction, not a measurement.")

# ---------------------------------------------------------------- S2 concordance
s2a = pd.read_csv(f"{OUT}/TableS_QC_Replicate_Concordance.csv")
s2b = pd.read_csv(f"{OUT}/TableS_QC_Variance_Explained.csv")
ws = wb.create_sheet("S2_Replicate_Concordance")
ws.append(list(s2a.columns))
for r in s2a.itertuples(index=False):
    ws.append(list(r))
ws.append([])
ws.append(list(s2b.columns))
for r in s2b.itertuples(index=False):
    ws.append(list(r))
style_sheet(ws, "Supplementary Table S2. Replicate concordance and variance explained",
            "Pearson correlations of variance-stabilised values across all 66 sample pairs per assay; PCA on the top "
            "5,000 most variable features. Second block: variance explained by PC1 and PC2.")

# ---------------------------------------------------------------- S3 physiology
s3 = pd.read_csv(f"{OUT}/TableS_Physiology_EffectSizes.csv")
ws = wb.create_sheet("S3_Physiology_EffectSizes")
ws.append(list(s3.columns))
for r in s3.itertuples(index=False):
    ws.append(list(r))
style_sheet(ws, "Supplementary Table S3. Physiological endpoints: effect sizes, 95% confidence intervals and test-assumption checks (n = 8 per group)",
            "IF minus AL. CI from Welch's t-test; Hedges' g with 95% CI; Shapiro-Wilk per group; Levene test for "
            "equal variance; Wilcoxon rank-sum as a rank-based check.")

# ---------------------------------------------------------------- S4 motif
s4 = pd.read_csv(f"{OUT}/TableS_Motif_HOMER_AdjustedQ.csv")
ws = wb.create_sheet("S4_Motif_AdjustedQ")
ws.append(list(s4.columns))
for r in s4.itertuples(index=False):
    ws.append(list(r))
style_sheet(ws, "Supplementary Table S4. HOMER motif enrichment in opening and closing cortical DARs with Benjamini-Hochberg adjusted q-values",
            "HOMER findMotifsGenome.pl, 200-bp windows centred on each DAR (-size 200), repeats soft-masked (-mask), "
            "default GC-matched genomic background. Opening: 7,775 target vs 70,724 background sequences. Closing: "
            "482 target vs 98,202 background sequences. q-values are HOMER's Benjamini correction across all motifs "
            "tested in each run.")

# ---------------------------------------------------------------- S5 tuning + CV
tune = pd.read_csv(f"{OUT}/TableS_DIABLO_Tuning.csv")
cv = pd.read_csv(f"{OUT}/TableS_DIABLO_CVPerformance.csv")
ws = wb.create_sheet("S5_DIABLO_Tuning_CV")
ws.append(list(tune.columns))
for r in tune.itertuples(index=False):
    ws.append(list(r))
ws.append([])
ws.append(["Cross-validated performance of the tuned model"] + list(cv.columns))
for r in cv.itertuples(index=False):
    ws.append(list(r))
style_sheet(ws, "Supplementary Table S5. DIABLO penalty selection and cross-validated performance",
            "First block: mean balanced error rate (component 1 / component 2) for each candidate keepX combination "
            "(5-fold, 5 repeats). Second block: cross-validated performance of the tuned model (5-fold, 10 repeats, "
            "max.dist). Model: block.splsda, ncomp = 2, design 0.1, 5,000 RNA and 15,000 ATAC variance-selected VST "
            "features.")

# ---------------------------------------------------------------- S6 stability
ws = wb.create_sheet("S6_DIABLO_Stability")
a = pd.read_csv(f"{OUT}/TableS_DIABLO_Stability_keepX30.csv")
a.insert(0, "Model", "keepX 30/30 (published model)")
b = pd.read_csv(f"{OUT}/TableS_DIABLO_Stability.csv")
b.insert(0, "Model", "CV-tuned keepX (5 RNA / 15-10 ATAC)")
stab = pd.concat([a, b], ignore_index=True)
stab = stab[stab["Selection_frequency"] > 0].reset_index(drop=True)
ws.append(list(stab.columns))
for r in stab.itertuples(index=False):
    ws.append(list(r))
style_sheet(ws, "Supplementary Table S6. DIABLO feature-selection stability (100 random 80% subsamples, component 1)",
            "Selection frequency = proportion of resamples in which the feature was selected. Frequencies are shown "
            "for all features ever selected; features not listed were never selected. Values >= 0.80 are interpreted "
            "as stable.")

# ---------------------------------------------------------------- S7 group-adjusted
s7 = pd.read_csv(f"{OUT}/TableS_DIABLO_GroupAdjusted.csv")
s7b = pd.read_csv(f"{OUT}/TableS_DIABLO_GroupAdjusted_keepX30.csv")
ws = wb.create_sheet("S7_GroupAdjusted")
ws.append(list(s7.columns))
for r in s7.itertuples(index=False):
    ws.append(list(r))
ws.append([])
ws.append(list(s7b.columns))
for r in s7b.itertuples(index=False):
    ws.append(list(r))
style_sheet(ws, "Supplementary Table S7. Sensitivity of the DIABLO component correlation to the feeding contrast",
            "Within-group centring: each feature had its group mean subtracted before refitting the identical model. "
            "Permutation null: group labels shuffled 199 times. CV BER = cross-validated balanced error rate "
            "(0.5 = chance).")

# ---------------------------------------------------------------- S8 LASSO
COLS = ["Source", "Target_Transcript", "Predictive_ATAC_feature", "Coefficient",
        "Lambda_min", "Samples", "Selection_frequency"]

e1 = pd.read_csv(f"{OUT}/TableS_LASSO_Rebuild_Edges.csv")
e1 = e1.rename(columns={"Target_Gene": "Target_Transcript",
                        "Predictive_Peak": "Predictive_ATAC_feature"})
e1.insert(0, "Source", "re-implemented (cv.glmnet, LOO lambda)")
if "Samples" not in e1.columns:
    e1["Samples"] = 16

e2 = pd.read_csv("/Users/fanyibo/Desktop/A&D revision/mixomics/Figure5_Systemic_Decoupling/"
                 "Fig5D_LASSO_Peak_to_Gene_Edges.csv")
e2 = e2.rename(columns={"Target_Gene": "Target_Transcript",
                        "Predictive_Peak": "Predictive_ATAC_feature"})
e2.insert(0, "Source", "published table")
e2["Lambda_min"] = None
e2["Samples"] = None
e2["Selection_frequency"] = None

edges = pd.concat([e2[COLS], e1[COLS]], ignore_index=True)

ws = wb.create_sheet("S8_LASSO_Edges")
ws.append(COLS)
for r in edges.itertuples(index=False):
    ws.append(list(r))
style_sheet(ws, "Supplementary Table S8. LASSO-penalized associations: published table and re-implemented model",
            "Per-transcript cv.glmnet (alpha = 1, Gaussian), lambda by leave-one-out cross-validation, predictors "
            "standardised. Selection frequency from 200 random subsamples of 12 animals. 194 of the 255 published "
            "edges are recovered by the re-implementation (76%); 17 edges reach a selection frequency >= 0.8.")

# ---------------------------------------------------------------- S9 predictors
pred = pd.read_csv(f"{OUT}/TableS_LASSO_Rebuild_Summary.csv")
feats = sorted(set(pd.read_csv("/Users/fanyibo/Desktop/A&D revision/mixomics/Figure5_Systemic_Decoupling/"
                               "Fig5D_LASSO_Peak_to_Gene_Edges.csv")["Predictive_Peak"]))
ws = wb.create_sheet("S9_LASSO_Predictors")
ws.append(["Feature", "Type"])
for f in feats:
    ws.append([f, "annotated name" if not f[0].isdigit() else "coordinate ID"])
ws["D1"] = "Model reconstruction summary"
for i, row in enumerate(pred.itertuples(index=False), start=2):
    ws.cell(row=i, column=4, value=row.Quantity)
    ws.cell(row=i, column=5, value=row.Value)
style_sheet(ws, "Supplementary Table S9. The 142 accessibility features used as candidate predictors",
            "18 features carry gene/element names, 124 are coordinate IDs; 141 of the 142 are present in the full "
            "ATAC VST matrix. The summary in columns D-E refers to the re-implemented model.")
ws["D1"].font = TITLE_FONT
ws.column_dimensions["A"].width = 34
ws.column_dimensions["B"].width = 20
ws.column_dimensions["D"].width = 48
ws.column_dimensions["E"].width = 10

wb.save(XLSX)
print("saved:", XLSX, "| sheets:", wb.sheetnames)
