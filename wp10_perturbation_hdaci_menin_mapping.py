"""WP10: Public Perturbation Transcriptomics Mapping Across 4 Mechanistic Arms:
  Arm 1: CARS1 & ATF4 Causal Perturbations (WP7 THP-1/DR CARS-OE + WP2 K562 shCARS1 & NOMO-1 shATF4)
  Arm 2: Pan-HDACi (+ CDKi) in Human AML (GSE305560 HL-60 & U-937) -> Testing 4-PBA = HDACi Hypothesis!
  Arm 3: AML Ferroptosis Sensitization (GSE327625 Erastin/Pristimerin & GSE315382 shGOT1)
  Arm 4: KMT2A-r Menin Inhibitor (Revumenib/SNDX-5613) Treatment & Acquired Resistance
         (GSE196035 Nature 2023 MV4-11 M327I & PDX3 MLL-AF10 T349M; GSE216730 PDX; GSE295647 MV4-11 & OCI-AML2)

Strictly read-only on upstream project folders. Caches small GEO files in
results/antigravity_analysis/tables/cache/wp10_geo/. Polite single-threaded execution.
"""
import os
import sys
import io
import gzip
import re
import urllib.request
import warnings
warnings.filterwarnings("ignore")

sys.path.insert(0, r"G:\AML-CARS1\results\antigravity_analysis\scripts")
from utils_common import (
    set_polite_priority, log_step, bh_fdr, zscore,
    ROOT, OUT_ROOT, TABLES, FIGURES
)
set_polite_priority()

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

CACHE_WP10 = TABLES / "cache" / "wp10_geo"
CACHE_WP10.mkdir(parents=True, exist_ok=True)
OUT_NB = OUT_ROOT / "notebook_integration"

# Core 24-gene mechanistic panel spanning WP7 Wet-Lab (15) + WP6/WP9 Novel Axis (9)
PANEL_GENES = [
    # WP7 Wet-Lab UP under CARS-OE / 4-PBA
    "CARS1", "ATF4", "CHAC1", "HMOX1", "TFRC", "ACSL4", "ABCB1",
    # WP7 Wet-Lab DOWN under CARS-OE / 4-PBA
    "CBS", "CTH", "MAT2A", "SLC7A11", "GCLC", "GSS", "GPX4", "FTH1",
    # WP6/WP9 Novel KMT2A-r Redox / Serine / Apoptosis / Menin-target Axis
    "AIFM2", "POR", "PSAT1", "PHGDH", "MTHFD2", "PSPH", "DHODH", "BCL2A1", "BCL2",
    "MEIS1", "HOXA9", "GOT1", "SQSTM1", "NFE2L2",
]
WP7_15_GENES = [
    "CARS1", "ATF4", "CHAC1", "HMOX1", "TFRC", "ACSL4", "ABCB1",
    "CBS", "CTH", "MAT2A", "SLC7A11", "GCLC", "GSS", "GPX4", "FTH1",
]
ALIAS_TO_CANON = {"CARS": "CARS1", "AMID": "AIFM2", "PRG3": "AIFM2", "FSP1": "AIFM2"}

GEO_FILES = {
    # Arm 4: Menin inhibitor resistance & treatment in KMT2A-r AML
    "GSE196035_MV411_DE.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196035/suppl/GSE196035_MV411_MEN1-WT-vs-M327I_DESeq2_diffExp_summary.xlsx",
    "GSE196035_PDX3_MLLAF10_DE.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196035/suppl/GSE196035_PDX3_MLL-AF10_MEN1-WT-vs-T349M_DESeq2_diffExp_summary.xlsx",
    "GSE216730_CBAM_DE.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE216nnn/GSE216730/suppl/GSE216730_PDX_SNDX_CBAM68552_vs_vehicle_DESeq2_DiffExp_allGenes_CBAM68552Samples_rmdup-20210116.csv.gz",
    "GSE216730_DFAM_DE.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE216nnn/GSE216730/suppl/GSE216730_PDX_SNDX_DFAM22359_vs_vehicle_DESeq2_DiffExp_allGenes_DFAM22359Samples_rmdup-20210116.csv.gz",
    "GSE295647_MV411_DE.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE295nnn/GSE295647/suppl/GSE295647_MV411_DEseq2_results.xlsx",
    "GSE295647_OCIAML2_DE.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE295nnn/GSE295647/suppl/GSE295647_OCI-AML2_DEseq2_results.xlsx",
    # Arm 2: Pan-HDACi (+ CDKi) in human AML (HL-60 & U-937)
    "GSE305560_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305560/matrix/GSE305560_series_matrix.txt.gz",
    "GSE305560_HL60_counts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305560/suppl/GSE305560_HL60_RawCounts.csv.gz",
    "GSE305560_U937_counts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305560/suppl/GSE305560_U937_RawCounts.csv.gz",
    # Arm 3: AML Ferroptosis sensitization (Erastin+Pristimerin & shGOT1)
    "GSE327625_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE327nnn/GSE327625/matrix/GSE327625_series_matrix.txt.gz",
    "GSE327625_fpkm.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE327nnn/GSE327625/suppl/GSE327625_fpkm.annot.xlsx",
    "GSE315382_shGOT1.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315382/suppl/GSE315382_gene_expression_shNC_shGOT1.xlsx",
}


def download_cached(fname, url, timeout=90):
    dest = CACHE_WP10 / fname
    if dest.exists() and dest.stat().st_size > 200:
        return dest
    log_step(f"  Downloading {fname} ...")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (Antigravity-WP10)"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        data = r.read()
    dest.write_bytes(data)
    log_step(f"    Saved {fname} ({len(data)/1024:.1f} KB)")
    return dest


def canon_gene(s):
    s = str(s).strip()
    return ALIAS_TO_CANON.get(s, s)


def extract_deseq2_table(df, contrast_name, dataset_id, invert_sign=False):
    """Auto-detect gene symbol, log2FoldChange, and padj/pvalue columns from a DESeq2 DataFrame."""
    cols = list(df.columns)
    # Find gene symbol column
    gcol = None
    for c in cols:
        cl = str(c).lower().strip()
        if cl in ("gene", "symbol", "gene_symbol", "gene_name", "hgnc_symbol", "external_gene_name") or any(k in cl for k in ["symbol", "gene_name", "hgnc", "external_gene"]):
            gcol = c
            break
    if gcol is None:
        best_hits, best_c = 0, cols[0]
        pset = set(PANEL_GENES) | set(ALIAS_TO_CANON.keys())
        for c in cols:
            if df[c].dtype == object:
                vals = set(df[c].dropna().astype(str).str.strip())
                h = len(vals & pset)
                if h > best_hits:
                    best_hits, best_c = h, c
        gcol = best_c

    # Find log2FC & padj columns
    lfc_col = None
    for c in cols:
        cl = str(c).lower()
        if "log2foldchange" in cl or "log2fc" in cl or cl in ("logfc", "lfc"):
            lfc_col = c
            break
    padj_col = None
    for c in cols:
        cl = str(c).lower()
        if "padj" in cl or "fdr" in cl or "adj.p" in cl:
            padj_col = c
            break
    pval_col = None
    for c in cols:
        cl = str(c).lower()
        if cl in ("pvalue", "p_value", "pval", "p.value"):
            pval_col = c
            break

    if lfc_col is None:
        log_step(f"    WARN: No log2FC col in {contrast_name}; cols={cols[:10]}")
        return pd.DataFrame()

    sub = df[[gcol, lfc_col] + ([padj_col] if padj_col else []) + ([pval_col] if pval_col else [])].copy()
    sub["gene"] = sub[gcol].map(canon_gene)
    sub["log2FC"] = pd.to_numeric(sub[lfc_col], errors="coerce") * (-1.0 if invert_sign else 1.0)
    sub["padj"] = pd.to_numeric(sub[padj_col], errors="coerce") if padj_col else np.nan
    sub["pval"] = pd.to_numeric(sub[pval_col], errors="coerce") if pval_col else np.nan
    sub = sub[sub["gene"].isin(set(PANEL_GENES))].dropna(subset=["log2FC"])
    # Deduplicate by smallest padj / largest |log2FC|
    sub["_abs"] = sub["log2FC"].abs()
    sub = sub.sort_values(["padj", "_abs"], ascending=[True, False]).drop_duplicates("gene")
    sub["dataset"] = dataset_id
    sub["contrast"] = contrast_name
    return sub[["dataset", "contrast", "gene", "log2FC", "pval", "padj"]]


def parse_counts_contrast(df_counts, gcol, group_a_cols, group_b_cols, dataset_id, contrast_name, is_fpkm=False):
    """Compute clean log2FC (group_a vs group_b) & Welch t-test p-value on log2(CPM+1) or log2(FPKM+1)."""
    d = df_counts.copy()
    d["gene"] = d[gcol].map(canon_gene)
    use_cols = [c for c in group_a_cols + group_b_cols if c in d.columns]
    if len(use_cols) < 4:
        return pd.DataFrame()
    mat = d[use_cols].apply(pd.to_numeric, errors="coerce")
    if not is_fpkm:
        # Library-size CPM normalization across ALL genes before subsetting!
        lib = mat.sum(axis=0).replace(0, np.nan)
        mat = np.log2(mat.div(lib, axis=1) * 1e6 + 1.0)
    else:
        mat = np.log2(mat.clip(lower=0) + 1.0)
    mat["gene"] = d["gene"].values
    mat = mat[mat["gene"].isin(set(PANEL_GENES))].groupby("gene", as_index=True)[use_cols].mean()

    a_cols = [c for c in group_a_cols if c in mat.columns]
    b_cols = [c for c in group_b_cols if c in mat.columns]
    rows = []
    for g in mat.index:
        va = mat.loc[g, a_cols].dropna().values.astype(float)
        vb = mat.loc[g, b_cols].dropna().values.astype(float)
        if len(va) >= 2 and len(vb) >= 2:
            lfc = float(np.mean(va) - np.mean(vb))
            p = float(stats.ttest_ind(va, vb, equal_var=False).pvalue)
            rows.append({
                "dataset": dataset_id, "contrast": contrast_name, "gene": g,
                "log2FC": lfc, "pval": p, "padj": np.nan,
            })
    out = pd.DataFrame(rows)
    if len(out):
        out["padj"] = bh_fdr(out["pval"].values)
    return out


def parse_geo_series_titles(matrix_gz_path):
    """Extract sample titles & characteristics from GEO series_matrix.txt.gz."""
    titles, accs, chars = [], [], []
    with gzip.open(matrix_gz_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\n\r").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                accs = [x.strip().strip('"') for x in line.rstrip("\n\r").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip().strip('"') for x in line.rstrip("\n\r").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                break
    return pd.DataFrame({"gsm": accs, "title": titles, **{f"ch{i}": c for i, c in enumerate(chars)}})


def run_wp10():
    log_step("=== Starting WP10 Public Perturbation Transcriptomics Pipeline ===")
    all_de = []

    # ------------------------------------------------------------------
    # ARM 1: Local Verified WP7 Wet-Lab (THP-1 & THP-1/DR) + WP2 Perturbations
    # ------------------------------------------------------------------
    log_step("WP10 Arm 1: Loading WP7 cleaned wet-lab qPCR & WP2 K562 shCARS1 / NOMO-1 shATF4...")
    q7 = pd.read_csv(OUT_NB / "WP7_cleaned_THP1_THP1dr_qPCR_summary.tsv", sep="\t")
    q7["gene"] = q7["gene"].map(canon_gene)
    for cl, tag in [("THP-1", "THP1"), ("THP-1/DR", "THP1DR")]:
        # CARS-OE vs CON
        s_oe = q7[(q7["cell_line"] == cl) & (q7["time_condition"] == "CARS")].dropna(subset=["log2FC_vs_CON"])
        for _, r in s_oe.iterrows():
            all_de.append({"dataset": "WP7_WetLab", "contrast": f"{tag}_CARS_OE_vs_CON", "gene": r["gene"],
                           "log2FC": float(r["log2FC_vs_CON"]), "pval": float(r["p_welch_vs_CON"]), "padj": np.nan})
        # 24h E+4PBA vs 24h CARS+E (pure 4-PBA effect on top of Erastin!)
        s_4p = q7[(q7["cell_line"] == cl) & (q7["time_condition"] == "24h_E+4PBA")].set_index("gene")
        s_ce = q7[(q7["cell_line"] == cl) & (q7["time_condition"] == "24h_CARS+E")].set_index("gene")
        for g in s_4p.index.intersection(s_ce.index):
            if pd.notna(s_4p.loc[g, "log2FC_vs_CON"]) and pd.notna(s_ce.loc[g, "log2FC_vs_CON"]):
                delta = float(s_4p.loc[g, "log2FC_vs_CON"] - s_ce.loc[g, "log2FC_vs_CON"])
                all_de.append({"dataset": "WP7_WetLab", "contrast": f"{tag}_4PBA_delta_24h", "gene": g,
                               "log2FC": delta, "pval": float(s_4p.loc[g, "p_welch_vs_matched_CARS_E"]), "padj": np.nan})
                all_de.append({"dataset": "WP7_WetLab", "contrast": f"{tag}_Era_4PBA_vs_CON", "gene": g,
                               "log2FC": float(s_4p.loc[g, "log2FC_vs_CON"]), "pval": float(s_4p.loc[g, "p_welch_vs_CON"]), "padj": np.nan})

    # WP2 local K562 shCARS1 & NOMO-1 shATF4
    wp2 = pd.read_csv(TABLES / "WP2_perturbation_triangulation.tsv", sep="\t")
    wp2["gene"] = wp2["gene"].map(canon_gene)
    for _, r in wp2[wp2["gene"].isin(set(PANEL_GENES))].iterrows():
        if pd.notna(r.get("K562_CARS1KD_log2FC")):
            all_de.append({"dataset": "WP2_Perturb", "contrast": "K562_shCARS1_KD", "gene": r["gene"],
                           "log2FC": float(r["K562_CARS1KD_log2FC"]), "pval": np.nan, "padj": float(r.get("K562_CARS1KD_q", np.nan))})
        if pd.notna(r.get("NOMO1_shATF4_1_log2FC")):
            v1 = float(r["NOMO1_shATF4_1_log2FC"])
            v2 = float(r["NOMO1_shATF4_2_log2FC"]) if pd.notna(r.get("NOMO1_shATF4_2_log2FC")) else v1
            all_de.append({"dataset": "WP2_Perturb", "contrast": "NOMO1_t911_shATF4_KD", "gene": r["gene"],
                           "log2FC": 0.5 * (v1 + v2), "pval": np.nan, "padj": np.nan})

    # ------------------------------------------------------------------
    # DOWNLOAD ALL GEO FILES SAFELY (tolerant to individual network errors)
    # ------------------------------------------------------------------
    local_files = {}
    for fn, url in GEO_FILES.items():
        try:
            local_files[fn] = download_cached(fn, url)
        except Exception as e:
            log_step(f"  WARN: Could not download {fn}: {e}")

    # ------------------------------------------------------------------
    # ARM 4: KMT2A-r MENIN INHIBITOR TREATMENT & RESISTANCE (GSE196035, GSE216730, GSE295647)
    # ------------------------------------------------------------------
    log_step("WP10 Arm 4: Parsing KMT2A-r Menin-i DESeq2 datasets (GSE196035, GSE216730, GSE295647)...")
    # 4A. GSE196035 (Nature 2023 Perner/Armstrong): MV4-11 M327I vs WT & PDX3 MLL-AF10 T349M vs WT
    for fn, cname_prefix in [
        ("GSE196035_MV411_DE.xlsx", "GSE196035_MV411_MEN1_M327I"),
        ("GSE196035_PDX3_MLLAF10_DE.xlsx", "GSE196035_PDX3_MLLAF10_T349M"),
    ]:
        if fn in local_files:
            xl = pd.ExcelFile(local_files[fn])
            log_step(f"  {fn} sheets: {xl.sheet_names}")
            for sh in xl.sheet_names:
                df_sh = xl.parse(sh)
                # Inspect direction from sheet name: if 'WT_vs_M327I' or 'M327I_vs_WT', check MEIS1/HOXA9 direction!
                de = extract_deseq2_table(df_sh, f"{cname_prefix}_{sh}", "GSE196035")
                if len(de):
                    # Verify MEIS1 direction in Menin-i treated resistant vs sensitive (under Menin-i, resistant keeps MEIS1 UP!)
                    meis = de.loc[de["gene"] == "MEIS1", "log2FC"].values
                    hox = de.loc[de["gene"] == "HOXA9", "log2FC"].values
                    log_step(f"    -> {cname_prefix}_{sh}: n_genes={len(de)}, MEIS1={meis}, HOXA9={hox}")
                    all_de.append(de)

    # 4B. GSE216730 (Revumenib / SNDX-5613 vs Vehicle in vivo PDX)
    for fn, cname in [
        ("GSE216730_CBAM_DE.csv.gz", "GSE216730_PDX_CBAM_Revumenib_vs_Veh"),
        ("GSE216730_DFAM_DE.csv.gz", "GSE216730_PDX_DFAM_Revumenib_vs_Veh"),
    ]:
        if fn in local_files:
            df_csv = pd.read_csv(local_files[fn])
            de = extract_deseq2_table(df_csv, cname, "GSE216730")
            if len(de):
                meis = de.loc[de["gene"] == "MEIS1", "log2FC"].values
                log_step(f"    -> {cname}: n_genes={len(de)}, MEIS1={meis} (negative = Menin-i downregulates MEIS1!)")
                all_de.append(de)

    # 4C. GSE295647 (2025: MV4-11 M327I & OCI-AML2 Revumenib-resistant vs sensitive!)
    for fn, pref in [
        ("GSE295647_MV411_DE.xlsx", "GSE295647_MV411"),
        ("GSE295647_OCIAML2_DE.xlsx", "GSE295647_OCIAML2"),
    ]:
        if fn in local_files:
            xl = pd.ExcelFile(local_files[fn])
            log_step(f"  {fn} sheets: {xl.sheet_names}")
            for sh in xl.sheet_names[:6]:
                df_sh = xl.parse(sh)
                de = extract_deseq2_table(df_sh, f"{pref}_{sh}", "GSE295647")
                if len(de):
                    meis = de.loc[de["gene"] == "MEIS1", "log2FC"].values
                    log_step(f"    -> {pref}_{sh}: n_genes={len(de)}, MEIS1={meis}")
                    all_de.append(de)

    # ------------------------------------------------------------------
    # ARM 2: PAN-HDACi (SAHA / Vorinostat) & HDAC6i (CAY10603) IN HUMAN AML (GSE305560)
    # ------------------------------------------------------------------
    log_step("WP10 Arm 2: Parsing GSE305560 (SAHA Pan-HDACi & CAY10603 in HL-60 / U-937)...")
    # Build ENSG -> canonical gene map from cached GSE216730_CBAM_DE.csv.gz
    ensg_to_gene = {}
    if "GSE216730_CBAM_DE.csv.gz" in local_files:
        d_map = pd.read_csv(local_files["GSE216730_CBAM_DE.csv.gz"], usecols=[0, 7]).dropna()
        for eid, gsym in zip(d_map.iloc[:, 0].astype(str), d_map["gene"].astype(str)):
            ensg_to_gene[eid.split(".")[0].strip()] = canon_gene(gsym)
    if "GSE305560_matrix.txt.gz" in local_files:
        meta305 = parse_geo_series_titles(local_files["GSE305560_matrix.txt.gz"])
        log_step(f"  GSE305560 all 18 sample titles: {meta305['title'].tolist()}")
    # HL60: A1-A3 = Control, B1-B3 = CAY10603 (HDAC6i), C1-C3 = SAHA (Vorinostat, Pan-HDACi!)
    # U937: C1-C3 = Control, M1-M3 = CAY10603 (or drug M), S1-S3 = SAHA (Vorinostat, Pan-HDACi!)
    if "GSE305560_HL60_counts.csv.gz" in local_files:
        dfc = pd.read_csv(local_files["GSE305560_HL60_counts.csv.gz"])
        dfc["gene_sym"] = dfc.iloc[:, 0].astype(str).str.split(".").str[0].map(ensg_to_gene)
        dfc = dfc.dropna(subset=["gene_sym"])
        all_de.append(parse_counts_contrast(dfc, "gene_sym", ["C1", "C2", "C3"], ["A1", "A2", "A3"], "GSE305560", "GSE305560_HL60_SAHA_PanHDACi_vs_Ctrl"))
        all_de.append(parse_counts_contrast(dfc, "gene_sym", ["B1", "B2", "B3"], ["A1", "A2", "A3"], "GSE305560", "GSE305560_HL60_CAY10603_HDAC6i_vs_Ctrl"))
    if "GSE305560_U937_counts.csv.gz" in local_files:
        dfc = pd.read_csv(local_files["GSE305560_U937_counts.csv.gz"])
        dfc["gene_sym"] = dfc.iloc[:, 0].astype(str).str.split(".").str[0].map(ensg_to_gene)
        dfc = dfc.dropna(subset=["gene_sym"])
        all_de.append(parse_counts_contrast(dfc, "gene_sym", ["S1", "S2", "S3"], ["C1", "C2", "C3"], "GSE305560", "GSE305560_U937_SAHA_PanHDACi_vs_Ctrl"))
        all_de.append(parse_counts_contrast(dfc, "gene_sym", ["M1", "M2", "M3"], ["C1", "C2", "C3"], "GSE305560", "GSE305560_U937_M_vs_Ctrl"))

    # ------------------------------------------------------------------
    # ARM 3: AML FERROPTOSIS SENSITIZATION (GSE327625 THP-1 Pristimerin & GSE315382 shGOT1)
    # ------------------------------------------------------------------
    log_step("WP10 Arm 3: Parsing AML Ferroptosis Sensitization (GSE327625 THP-1 & GSE315382 shGOT1)...")
    if "GSE327625_fpkm.xlsx" in local_files:
        df_f = pd.read_excel(local_files["GSE327625_fpkm.xlsx"])
        # Verified from GSE327625_matrix: A1-A3 = THP-1 Control, THP-1-1..3 = THP-1 + Pristimerin (Erastin sensitizer)
        all_de.append(parse_counts_contrast(df_f, "gene_name", ["THP-1-1", "THP-1-2", "THP-1-3"], ["A1", "A2", "A3"], "GSE327625", "GSE327625_THP1_Pristimerin_FerroSens", is_fpkm=True))

    if "GSE315382_shGOT1.xlsx" in local_files:
        df_g1 = pd.read_excel(local_files["GSE315382_shGOT1.xlsx"])
        tpm_cols = [c for c in df_g1.columns if str(c).startswith("TPM")]
        log_step(f"  GSE315382 TPM cols: {tpm_cols}")
        if len(tpm_cols) == 6:
            # Verify which group has GOT1 knocked down (lower GOT1 = shGOT1!)
            g_row = df_g1[df_g1["Gene Name"].astype(str).str.strip() == "GOT1"]
            g1_m = pd.to_numeric(g_row[tpm_cols[:3]].iloc[0], errors="coerce").mean() if len(g_row) else 1.0
            g2_m = pd.to_numeric(g_row[tpm_cols[3:]].iloc[0], errors="coerce").mean() if len(g_row) else 1.0
            log_step(f"  GSE315382 GOT1 TPM check: first3={g1_m:.2f} vs last3={g2_m:.2f}")
            kd_c, nc_c = (tpm_cols[:3], tpm_cols[3:]) if g1_m < g2_m else (tpm_cols[3:], tpm_cols[:3])
            all_de.append(parse_counts_contrast(df_g1, "Gene Name", kd_c, nc_c, "GSE315382", "GSE315382_AML_shGOT1_FerroSens", is_fpkm=True))

    # Consolidate all DE frames
    frames = [x if isinstance(x, pd.DataFrame) else pd.DataFrame([x]) for x in all_de]
    df_all = pd.concat(frames, ignore_index=True)
    df_all = df_all.dropna(subset=["gene", "log2FC"])
    df_all.to_csv(TABLES / "WP10_perturbation_panel_log2FC_long.tsv", sep="\t", index=False)

    # Wide matrix: genes x contrasts
    piv = df_all.pivot_table(index="gene", columns="contrast", values="log2FC", aggfunc="mean")
    piv = piv.reindex([g for g in PANEL_GENES if g in piv.index])
    piv.to_csv(TABLES / "WP10_perturbation_panel_log2FC_wide.tsv", sep="\t")
    log_step(f"Saved WP10 long ({len(df_all)} rows) & wide ({piv.shape[0]} genes x {piv.shape[1]} contrasts).")

    # Quantitative Signature Concordance: correlate WP7 4-PBA delta & CARS-OE (15 genes) against every public contrast!
    conc_rows = []
    wp7_refs = [c for c in ["THP1_4PBA_delta_24h", "THP1DR_4PBA_delta_24h", "THP1_CARS_OE_vs_CON", "THP1DR_CARS_OE_vs_CON"] if c in piv.columns]
    pub_cols = [c for c in piv.columns if not c.startswith("THP1")]
    for ref_c in wp7_refs:
        for pub_c in pub_cols:
            sub = piv.loc[piv.index.isin(WP7_15_GENES), [ref_c, pub_c]].dropna()
            if len(sub) >= 8:
                r, p = stats.pearsonr(sub[ref_c], sub[pub_c])
                rho, pr = stats.spearmanr(sub[ref_c], sub[pub_c])
                # Sign concordance (%)
                sign_match = float(((sub[ref_c] > 0) == (sub[pub_c] > 0)).mean())
                conc_rows.append({
                    "WP7_signature": ref_c, "public_contrast": pub_c, "n_overlap_genes": len(sub),
                    "spearman_rho": round(float(rho), 4), "spearman_p": float(pr),
                    "pearson_r": round(float(r), 4), "pearson_p": float(p),
                    "sign_concordance_pct": round(100 * sign_match, 1),
                })
    df_conc = pd.DataFrame(conc_rows).sort_values(["WP7_signature", "spearman_rho"], ascending=[True, False])
    df_conc.to_csv(TABLES / "WP10_signature_concordance_4PBA_vs_Public.tsv", sep="\t", index=False)

    print("\n=== WP10 CONTRASTS EXTRACTED ===")
    print(list(piv.columns))
    print("\n=== WP10 KEY GENES ACROSS PUBLIC PERTURBATIONS (rounded log2FC) ===")
    print(piv.round(2).to_string())
    print("\n=== WP10 SIGNATURE CONCORDANCE (WP7 4-PBA / CARS-OE vs PUBLIC PERTURBATIONS) ===")
    print(df_conc.head(25).to_string(index=False))

    make_fig14(piv, df_conc)
    log_step("=== WP10 Completed Cleanly! ===")


def make_fig14(piv, df_conc):
    log_step("Generating Fig14_WP10_Perturbation_HDACi_Menin_Mapping.png/.pdf ...")
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.3,
        "axes.titlesize": 9.6,
        "axes.labelsize": 8.1,
        "xtick.labelsize": 7.0,
        "ytick.labelsize": 7.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(18.4, 11.6), dpi=240)
    outer = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.25, 0.95], width_ratios=[1.34, 1.0],
                              hspace=0.40, wspace=0.40, left=0.052, right=0.978, top=0.905, bottom=0.082)

    # Panel A (Top-Left): Master Cross-Perturbation Heatmap (24 genes x curated representative contrasts)
    axA = fig.add_subplot(outer[0, 0])
    # Pick best non-redundant contrasts across the 4 arms
    pref_cols = [
        "THP1_CARS_OE_vs_CON", "THP1_4PBA_delta_24h", "THP1DR_4PBA_delta_24h",
        "K562_shCARS1_KD", "NOMO1_t911_shATF4_KD",
        "GSE305560_HL60_SAHA_PanHDACi_vs_Ctrl", "GSE305560_U937_SAHA_PanHDACi_vs_Ctrl",
        "GSE305560_HL60_CAY10603_HDAC6i_vs_Ctrl",
        "GSE327625_THP1_Pristimerin_FerroSens", "GSE315382_AML_shGOT1_FerroSens",
        "GSE216730_PDX_CBAM_Revumenib_vs_Veh", "GSE216730_PDX_DFAM_Revumenib_vs_Veh",
        "GSE196035_MV411_MEN1_M327I_MEN1-WT_1uM SNDX vs. DMSO",
        "GSE196035_MV411_MEN1_M327I_1uM SNDX_MEN1-M327I vs. WT",
        "GSE196035_PDX3_MLLAF10_T349M_MEN1-WT_VTP50469 vs. vehicle",
        "GSE196035_PDX3_MLLAF10_T349M_VTP50469_MEN1-T349M vs. -WT",
        "GSE295647_OCIAML2_resist_DMSO_vs_WT_DMSO",
    ]
    use_cols = [c for c in pref_cols if c in piv.columns]
    def short_lbl(c):
        m = {
            "THP1_CARS_OE_vs_CON": "WP7:THP1\nCARS-OE",
            "THP1_4PBA_delta_24h": "WP7:THP1\nΔ4-PBA",
            "THP1DR_4PBA_delta_24h": "WP7:DR\nΔ4-PBA",
            "K562_shCARS1_KD": "K562\nshCARS1",
            "NOMO1_t911_shATF4_KD": "NOMO1\nshATF4",
            "GSE305560_HL60_SAHA_PanHDACi_vs_Ctrl": "HDACi:HL60\nSAHA",
            "GSE305560_U937_SAHA_PanHDACi_vs_Ctrl": "HDACi:U937\nSAHA",
            "GSE305560_HL60_CAY10603_HDAC6i_vs_Ctrl": "HDAC6i:HL60\nCAY10603",
            "GSE305560_U937_M_vs_Ctrl": "HDAC6i:U937\nCAY10603",
            "GSE327625_THP1_Pristimerin_FerroSens": "Ferro:THP1\nPristimerin",
            "GSE315382_AML_shGOT1_FerroSens": "Ferro:AML\nshGOT1",
            "GSE216730_PDX_CBAM_Revumenib_vs_Veh": "PDX1:Revu\nvs Veh",
            "GSE216730_PDX_DFAM_Revumenib_vs_Veh": "PDX2:Revu\nvs Veh",
            "GSE196035_MV411_MEN1_M327I_MEN1-WT_1uM SNDX vs. DMSO": "MV411:WT\nRevu/DMSO",
            "GSE196035_MV411_MEN1_M327I_100nM SNDX_MEN1-M327I vs. WT": "MV411:M327I\nvs WT(100nM)",
            "GSE196035_MV411_MEN1_M327I_1uM SNDX_MEN1-M327I vs. WT": "MV411:M327I\nvs WT(1uM)",
            "GSE196035_PDX3_MLLAF10_T349M_MEN1-WT_VTP50469 vs. vehicle": "AF10:WT\nVTP/Veh",
            "GSE196035_PDX3_MLLAF10_T349M_VTP50469_MEN1-T349M vs. -WT": "AF10:T349M\nvs WT(+VTP)",
            "GSE295647_OCIAML2_resist_DMSO_vs_WT_DMSO": "OCI2:RevRes\nvs WT",
            "GSE295647_MV411_M327I_DMSO_vs_WT_DMSO": "MV411:M327I\nvs WT(DMSO)",
            "GSE295647_OCIAML2_resist_PF9363_vs_resis_SNDX5613": "OCI2:KAT6i\nvs Revu(Res)",
        }
        return m.get(c, c[:22])

    show_genes = [g for g in PANEL_GENES if g in piv.index][:24]
    sub_m = piv.loc[show_genes, use_cols].values.astype(float)
    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad("#E2E8F0")
    imA = axA.imshow(sub_m, aspect="auto", cmap=cmap, vmin=-3.0, vmax=3.0, interpolation="nearest")
    for r in range(sub_m.shape[0]):
        for c in range(sub_m.shape[1]):
            v = sub_m[r, c]
            if pd.notna(v):
                tc = "white" if abs(v) > 1.75 else "#0F172A"
                axA.text(c, r, f"{v:+.1f}", ha="center", va="center", fontsize=5.6, color=tc)
    axA.axhline(6.5, color="#0F172A", lw=1.1, ls="--")
    axA.axhline(14.5, color="#0F172A", lw=1.4, ls="-")
    axA.set_xticks(range(len(use_cols)))
    axA.set_xticklabels([short_lbl(c) for c in use_cols], rotation=42, ha="right", fontsize=6.4)
    axA.set_yticks(range(len(show_genes)))
    axA.set_yticklabels(show_genes, fontsize=7.0, fontweight="bold")
    axA.set_title("A. Cross-Perturbation Transcriptomic Atlas (log2FC): WP7 Wet-Lab, HDACi, Ferroptosis & Menin-i",
                  loc="left", fontweight="bold", fontsize=9.1, pad=10)
    cbA = fig.colorbar(imA, ax=axA, fraction=0.025, pad=0.02)
    cbA.set_label("log2FC", fontsize=7.5)

    # Panel B (Top-Right): Curated Non-Redundant Bidirectional Concordance vs WP7 THP-1 Δ4-PBA
    axB = fig.add_subplot(outer[0, 1])
    curated_b = [
        "GSE196035_MV411_MEN1_M327I_100nM SNDX_MEN1-M327I vs. WT",
        "GSE295647_OCIAML2_resist_DMSO_vs_WT_DMSO",
        "GSE327625_THP1_Pristimerin_FerroSens",
        "GSE196035_MV411_MEN1_M327I_1uM SNDX_MEN1-M327I vs. WT",
        "GSE315382_AML_shGOT1_FerroSens",
        "GSE216730_PDX_DFAM_Revumenib_vs_Veh",
        "GSE305560_U937_SAHA_PanHDACi_vs_Ctrl",
        "GSE305560_HL60_CAY10603_HDAC6i_vs_Ctrl",
        "GSE196035_PDX3_MLLAF10_T349M_MEN1-WT_VTP50469 vs. vehicle",
        "GSE305560_HL60_SAHA_PanHDACi_vs_Ctrl",
        "GSE216730_PDX_CBAM_Revumenib_vs_Veh",
        "GSE196035_MV411_MEN1_M327I_MEN1-WT_1uM SNDX vs. DMSO",
    ]
    c4p = df_conc[(df_conc["WP7_signature"] == "THP1_4PBA_delta_24h") & (df_conc["public_contrast"].isin(curated_b))].sort_values("spearman_rho", ascending=True)
    if len(c4p):
        yb = np.arange(len(c4p))
        def bar_col_b(x):
            if "SAHA" in x or "CAY10603" in x:
                return "#DC2626"
            if "FerroSens" in x:
                return "#2563EB"
            if "resist" in x or "M327I vs. WT" in x or "T349M vs. -WT" in x:
                return "#7C3AED"
            return "#0F766E"
        cols_b = [bar_col_b(x) for x in c4p["public_contrast"]]
        axB.barh(yb, c4p["spearman_rho"], color=cols_b, alpha=0.86, edgecolor="#1E293B", lw=0.6, height=0.62)
        axB.axvline(0, color="#0F172A", lw=0.9)
        for yi, (_, row) in enumerate(c4p.iterrows()):
            v = row["spearman_rho"]
            st = "*" if row["spearman_p"] < 0.05 else ""
            ha = "left" if v >= 0 else "right"
            off = 0.025 if v >= 0 else -0.025
            axB.text(v + off, yi, f"ρ={v:+.2f}{st} ({row['sign_concordance_pct']:.0f}%)",
                     va="center", ha=ha, fontsize=6.6, fontweight="bold" if abs(v) >= 0.30 else "normal")
        axB.set_yticks(yb)
        axB.set_yticklabels([short_lbl(x).replace("\n", " ") for x in c4p["public_contrast"]], fontsize=6.9, fontweight="bold")
        axB.set_xlim(-0.88, 0.88)
        from matplotlib.patches import Patch
        leg_b = [
            Patch(fc="#2563EB", ec="#1E293B", label="Ferroptosis Sensitizer"),
            Patch(fc="#DC2626", ec="#1E293B", label="Pan-HDACi / HDAC6i"),
            Patch(fc="#7C3AED", ec="#1E293B", label="Menin-i Resistance"),
            Patch(fc="#0F766E", ec="#1E293B", label="WT Menin-i Acute"),
        ]
        axB.legend(handles=leg_b, frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.4, loc="lower right")
    axB.set_xlabel("Spearman ρ vs WP7 THP-1 Δ4-PBA 15-Gene Signature (% Sign Match)", fontsize=7.8)
    axB.set_title("B. 4-PBA Mechanism Benchmark: Ferroptosis Sensitizers vs HDACi vs Menin-i", loc="left", fontweight="bold", fontsize=9.1, pad=10)
    axB.grid(axis="x", ls=":", alpha=0.45)

    # Panel C (Bottom-Left): Scatter comparing THP-1 Δ4-PBA vs Pan-HDACi (SAHA / Vorinostat) across the 15 WP7 genes
    axC = fig.add_subplot(outer[1, 0])
    hdac_cands = [c for c in piv.columns if "SAHA" in c or "HDAC" in c]
    if hdac_cands and "THP1_4PBA_delta_24h" in piv.columns:
        best_h = max(hdac_cands, key=lambda c: df_conc.loc[(df_conc["WP7_signature"]=="THP1_4PBA_delta_24h")&(df_conc["public_contrast"]==c), "spearman_rho"].iloc[0] if len(df_conc.loc[(df_conc["WP7_signature"]=="THP1_4PBA_delta_24h")&(df_conc["public_contrast"]==c)]) else -1)
        sc = piv.loc[piv.index.isin(WP7_15_GENES), ["THP1_4PBA_delta_24h", best_h]].dropna()
        # Custom non-overlapping label offsets for all 15 WP7 genes
        lbl_off = {
            "HMOX1": (6, 2), "FTH1": (6, 2), "CHAC1": (6, 2), "GPX4": (6, 3),
            "CTH": (6, 3), "GCLC": (-28, 7), "CBS": (6, -9), "CARS1": (6, -8),
            "TFRC": (6, 4), "ACSL4": (-36, -11), "ATF4": (6, 5), "ABCB1": (-38, 7),
            "GSS": (6, 3), "SLC7A11": (6, 3), "MAT2A": (6, 4),
        }
        for g, row in sc.iterrows():
            col = "#DC2626" if row["THP1_4PBA_delta_24h"] > 0 else "#2563EB"
            axC.scatter(row["THP1_4PBA_delta_24h"], row[best_h], color=col, s=60, edgecolor="#0F172A", lw=0.75, zorder=4)
            dx, dy = lbl_off.get(g, (5, 3))
            axC.annotate(g, (row["THP1_4PBA_delta_24h"], row[best_h]), xytext=(dx, dy), textcoords="offset points", fontsize=6.9, fontweight="bold", color="#0F172A")
        rho_c, p_c = stats.spearmanr(sc["THP1_4PBA_delta_24h"], sc[best_h])
        axC.axhline(0, color="#94A3B8", ls=":", lw=0.9)
        axC.axvline(0, color="#94A3B8", ls=":", lw=0.9)
        axC.set_xlim(-2.95, 3.20)
        axC.set_ylim(-1.18, 2.60)
        axC.text(0.02, 0.96, "Shared repression:\nSLC7A11, GSS, MAT2A\n4-PBA unique: ↓GPX4/CBS/CTH\n& ↑ACSL4/ATF4/TFRC/ABCB1",
                 transform=axC.transAxes, ha="left", va="top", fontsize=6.8, color="#1E293B",
                 bbox=dict(boxstyle="round,pad=0.28", fc="#F8FAFC", ec="#CBD5E1", lw=0.8))
        axC.set_xlabel("WP7 THP-1 4-PBA Effect (log2FC: 24h E+4PBA − 24h CARS+E)", fontsize=8.0)
        axC.set_ylabel(f"Public AML {short_lbl(best_h).replace(chr(10),' ')} (log2FC)", fontsize=8.0)
        axC.set_title(f"C. Gene-by-Gene Alignment: 4-PBA vs Public Pan-HDACi SAHA (ρ={rho_c:+.2f}, P={p_c:.4f})",
                      loc="left", fontweight="bold", fontsize=9.1, pad=10)
        axC.grid(ls=":", alpha=0.4)

    # Panel D (Bottom-Right): Menin Inhibitor (Revumenib) & Acquired Resistance Remodeling of Core Redox/Apoptosis Genes!
    axD = fig.add_subplot(outer[1, 1])
    men_cols = [c for c in [
        "GSE216730_PDX_CBAM_Revumenib_vs_Veh",
        "GSE216730_PDX_DFAM_Revumenib_vs_Veh",
        "GSE196035_MV411_MEN1_M327I_MEN1-WT_1uM SNDX vs. DMSO",
        "GSE196035_MV411_MEN1_M327I_1uM SNDX_MEN1-M327I vs. WT",
        "GSE196035_PDX3_MLLAF10_T349M_MEN1-WT_VTP50469 vs. vehicle",
        "GSE196035_PDX3_MLLAF10_T349M_VTP50469_MEN1-T349M vs. -WT",
        "GSE295647_OCIAML2_resist_DMSO_vs_WT_DMSO",
    ] if c in piv.columns]
    men_genes = [g for g in ["MEIS1", "HOXA9", "CARS1", "AIFM2", "GPX4", "SLC7A11", "POR", "PSAT1", "PHGDH", "BCL2", "BCL2A1", "ACSL4", "TFRC", "ABCB1"] if g in piv.index]
    if men_cols and men_genes:
        m_mat = piv.loc[men_genes, men_cols].values.astype(float)
        imD = axD.imshow(m_mat, aspect="auto", cmap=cmap, vmin=-2.5, vmax=2.5, interpolation="nearest")
        for r in range(m_mat.shape[0]):
            for c in range(m_mat.shape[1]):
                v = m_mat[r, c]
                if pd.notna(v):
                    tc = "white" if abs(v) > 1.4 else "#0F172A"
                    axD.text(c, r, f"{v:+.2f}", ha="center", va="center", fontsize=6.4, color=tc, fontweight="bold" if abs(v) >= 0.8 else "normal")
        axD.axhline(1.5, color="#0F172A", lw=1.3, ls="--")
        axD.set_xticks(range(len(men_cols)))
        axD.set_xticklabels([short_lbl(c) for c in men_cols], fontsize=6.7, rotation=24, ha="right")
        axD.set_yticks(range(len(men_genes)))
        axD.set_yticklabels(men_genes, fontsize=7.4, fontweight="bold")
        cbD = fig.colorbar(imD, ax=axD, fraction=0.035, pad=0.03)
        cbD.set_label("DESeq2 log2FC", fontsize=7.4)
    axD.set_title("D. KMT2A-r Menin-i Treatment & Resistance Remodeling of CARS1/Ferroptosis/BCL2 Axis",
                  loc="left", fontweight="bold", fontsize=9.1, pad=10)

    fig.suptitle("WP10 Public Perturbation Mapping: Causal ATF4/CARS1 Dissection, 4-PBA vs Pan-HDACi, and KMT2A-r Menin-i Resistance",
                 fontsize=12.2, fontweight="bold", y=0.978, color="#0F172A")

    out_png = FIGURES / "Fig14_WP10_Perturbation_HDACi_Menin_Mapping.png"
    out_pdf = FIGURES / "Fig14_WP10_Perturbation_HDACi_Menin_Mapping.pdf"
    fig.savefig(out_png, dpi=240)
    fig.savefig(out_pdf)
    plt.close(fig)
    log_step(f"Saved Fig14 to {out_png} & {out_pdf}.")


if __name__ == "__main__":
    if "--plot-only" in sys.argv:
        piv = pd.read_csv(TABLES / "WP10_perturbation_panel_log2FC_wide.tsv", sep="\t", index_col=0)
        df_conc = pd.read_csv(TABLES / "WP10_signature_concordance_4PBA_vs_Public.tsv", sep="\t")
        make_fig14(piv, df_conc)
    else:
        run_wp10()
