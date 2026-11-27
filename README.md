# A CARS1-Anchored Ferroptosis-Defense and Serine-Apoptosis Dual-Axis in KMT2A-Rearranged AML

**Official Code and De-Identified Source Data Repository**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24581424.svg)](https://doi.org/10.5281/zenodo.24581424)
- **Zenodo Permanent Archive (Code, Tables S1–S8, Uncropped WB Source Data):** https://doi.org/10.5281/zenodo.24581424 (`10.5281/zenodo.24581424`)
- **GitHub Repository:** https://github.com/ABLE-Du/AML-CARS1-DualAxis

## Manuscript Title
**A *CARS1*-Anchored Ferroptosis-Defense and Serine-Apoptosis Dual-Axis Stratifies Venetoclax Resistance, Collateral HDAC/mTOR Vulnerability, and Menin-Inhibitor Escape in *KMT2A*-Rearranged Acute Myeloid Leukemia**

## Authors & Affiliations
- **ChengKan Du¹**, **Qing Liu³**, **YongChen Yang²**, **HanHua Li²**, and **WenHao Weng, PhD²\***
- ¹Department of Molecular Genetics, Shanghai Children's Hospital, Affiliated to Shanghai Jiao Tong University School of Medicine, Shanghai, China
- ²Department of Laboratory Medicine, Shanghai Children's Hospital, Affiliated to Shanghai Jiao Tong University School of Medicine, Shanghai, China
- ³Department of Hematology and Oncology, Shanghai Children's Hospital, Affiliated to Shanghai Jiao Tong University School of Medicine, Shanghai, China
- **Corresponding Author:** WenHao Weng, PhD (`wengwenhao2010@163.com`)

---

## Overview
This repository provides the complete reproducible bioinformatics, lineage-deconfounding, pharmacogenomic, cross-perturbation, linear Western blot densitometry, and clinical validation scripts (`scripts/`), together with all de-identified statistical summary matrices (`tables/` and `supplementary_files/`) supporting our study across:

1. **Five strictly initial-diagnosis bulk AML cohorts (*N* = 2,327):** TARGET-AML (*N* = 1,116 deduplicated baseline), BEAT AML (*N* = 286 baseline; *N* = 219 ex vivo drug overlap), TCGA-LAML (*N* = 151), GSE6891 (*N* = 537), and GSE17855 (*N* = 237).
2. **Paired malignant-vs-normal single-cell RNA-seq (*N* = 25):** GSE235063 across matched HSC, Progenitor, GMP, and Monocyte states.
3. **External AML cell-line multi-omics & pharmacology:** CCLE RNA-seq (*N* = 40) and quantitative TMT mass-spectrometry proteomics (*N* = 16), combined Sanger v2 + Broad 21Q2 Project Score2 CRISPR screens (*N* = 20), and Sanger GDSC1/GDSC2 dose-response profiles.
4. **Public GEO perturbation & Menin-inhibitor resistance transcriptomics:** `GSE305560` (SAHA/CAY10603), `GSE327625` (Pristimerin), `GSE315382` (`shGOT1`), `GSE196035` (*MEN1*-M327I/T349M Revumenib/VTP50469), `GSE216730` (in vivo PDX Revumenib), and `GSE295647` (genetic vs. non-genetic Revumenib resistance).
5. **In vitro functional assays & raw 8-bit linear Western blot densitometry:** *t*(9;11) *KMT2A-MLLT3* `THP-1` and daunorubicin-resistant `THP-1/DR` models (`CON`, `CARS-OE`, `Erastin`, `Erastin + Z-VAD-FMK`, `Erastin + 4-PBA`) and 15 full uncropped original membranes paired with brightfield molecular-weight markers.
6. **De-identified single-center pediatric AML cohort (*N* = 29 within an *N* = 125 institutional registry):** Approved by the Ethics Committee of Shanghai Children's Hospital (approval no. `2022R013-E02`), exported strictly as anonymized codes `P01–P29` with zero patient-identifying metadata.

---

## Pre-Specified Zero-Fitting Dual-Axis Definitions
- **Ferroptosis Defense Switch (`FDS`):**
  `FDS = zscore(mean(z_AIFM2, -z_GPX4, z_CARS1, z_POR))`
- **Serine-Apoptosis Resistance (`SAR`):**
  `SAR = zscore(mean(z_PSAT1, -z_PSPH, z_BCL2A1, -z_BCL2))`
- **Dual-Axis Composite (`DualAxis`):**
  `DualAxis = zscore(0.5 * FDS + 0.5 * SAR)`

---

## Repository Structure
- `scripts/`: Complete Python 3.11 analytical and visualization pipeline (`wp0_audit.py` through `wp11_wb_densitometry_and_clinical_molecular.py`, `build_manuscript_figs_1_to_3.py`, `build_manuscript_figs_4_to_6.py`, `build_submission_package.py`).
- `tables/`: All de-identified TSV statistical summary tables (`WP0`–`WP11` and `Table1_MultiCohort_and_Experimental_Architecture.tsv`).
- `supplementary_files/`:
  - `Additional_File_1_Supplementary_Figures_S1_to_S6.pdf`
  - `Additional_File_2_Uncropped_Original_Western_Blots.pdf` (15 raw uncropped chemiluminescence `.tif` blots + 15 paired `V_*.tif` brightfield marker ladders)
  - `Additional_File_3_Supplementary_Tables_S1_to_S8.xlsx` (23-worksheet master Excel workbook)
- `requirements.txt`: Python package requirements.
- `LICENSE`: MIT License.
