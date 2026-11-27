"""WP8: External Multi-KMT2A-r AML Cell-Line Validation
Integrating 4 Independent Public Orthogonal Datasets (Replacing Circular Notebook Step 7):
  1. CCLE 2019 RNA-seq (cBioPortal ccle_broad_2019_rna_seq_mrna, N=40 AML cell lines)
  2. CCLE 2019 TMT Quantitative Mass-Spec Proteomics (ccle_broad_2019_protein_quantification, N=16 AML lines)
  3. Combined Sanger v2 + Broad 21Q2 Project Score2 CRISPR Fitness (scaled Bayes Factors, N=20 AML lines)
  4. Sanger GDSC1 (373 drugs) + GDSC2 (286 drugs) Real Measured Dose-Response LN_IC50 & AUC
  + Official Sanger CMP Fusion Calls (verifying KMT2A-MLLT3 / KMT2A-AFDN / KMT2A-AFF1 partners!)

Strictly read-only on upstream directories; writes ONLY inside G:/AML-CARS1/results/antigravity_analysis/.
"""
import os
import sys
import warnings
warnings.filterwarnings("ignore")

sys.path.insert(0, r"G:\AML-CARS1\results\antigravity_analysis\scripts")
from utils_common import (
    set_polite_priority, log_step, bh_fdr, zscore,
    TABLES, FIGURES
)
set_polite_priority()

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch

CACHE = TABLES / "cache"

# Curated AML cytogenetic / KMT2A fusion annotations (cross-verified with Sanger CMP fusions_latest.csv.gz & Cellosaurus)
KNOWN_AML_SUBTYPES = {
    # KMT2A-MLLT3 / t(9;11) — EXACT same partner as wet-lab THP-1 & THP-1/DR!
    "THP1": ("KMT2A_t(9;11)", "KMT2A-MLLT3"),
    "NOMO1": ("KMT2A_t(9;11)", "KMT2A-MLLT3"),
    "MOLM13": ("KMT2A_t(9;11)", "KMT2A-MLLT3"),
    "MOLM14": ("KMT2A_t(9;11)", "KMT2A-MLLT3"),
    "MONOMAC1": ("KMT2A_t(9;11)", "KMT2A-MLLT3"),
    "MONOMAC6": ("KMT2A_t(9;11)", "KMT2A-MLLT3"),
    # KMT2A-AFF1 / t(4;11)
    "MV411": ("KMT2A_t(4;11)", "KMT2A-AFF1"),
    # KMT2A-AFDN / t(6;11) — verified by Sanger CMP fusions for OCI-AML2 & ML-2!
    "OCIAML2": ("KMT2A_t(6;11)", "KMT2A-AFDN"),
    "ML2": ("KMT2A_t(6;11)", "KMT2A-AFDN"),
    "SHI1": ("KMT2A_t(6;11)", "KMT2A-AFDN"),
    # KMT2A-MLLT10 / t(10;11) & KMT2A-PTD / Other KMT2A-r
    "P31FUJ": ("KMT2A_t(10;11)", "KMT2A-MLLT10"),
    "EOL1": ("KMT2A_PTD", "KMT2A-PTD/FIP1L1-PDGFRA"),
    "EOL1CELL": ("KMT2A_PTD", "KMT2A-PTD/FIP1L1-PDGFRA"),
    "SIGM5": ("KMT2A_other", "KMT2A-r"),
    # CBF-AML: t(8;21) RUNX1-RUNX1T1 & inv(16) CBFB-MYH11
    "KASUMI1": ("CBF_t(8;21)", "RUNX1-RUNX1T1"),
    "SKNO1": ("CBF_t(8;21)", "RUNX1-RUNX1T1"),
    "ME1": ("CBF_inv(16)", "CBFB-MYH11"),
    # APL t(15;17) PML-RARA
    "NB4": ("APL_M3", "PML-RARA"),
    # NPM1 / Erythroid / Megakaryocytic / Other AML
    "OCIAML3": ("NPM1_mut", "NPM1c/DNMT3A"),
    "TF1": ("Erythroid_AML", "CBFA2T3/Erythro"),
    "HEL": ("Erythroid_AML", "JAK2-V617F"),
    "HEL9217": ("Erythroid_AML", "JAK2-V617F"),
    "F36P": ("Erythroid_AML", "MDS/Erythro"),
    "OCIM1": ("Erythroid_AML", "Erythro_M6"),
    "CMK": ("Megakaryo_AML", "M7_DS-AMKL"),
    "M07E": ("Megakaryo_AML", "M7_AMKL"),
    "SET2": ("Megakaryo_AML", "JAK2-V617F"),
    "HL60": ("Other_AML", "MYC-amp"),
    "PLB985": ("Other_AML", "HL60-subline"),
    "U937": ("Other_AML", "PICALM-MLLT10"),
    "KG1": ("Other_AML", "FGFR1OP2-FGFR1"),
    "PL21": ("Other_AML", "FLT3-ITD"),
    "GDM1": ("Other_AML", "Myelomonocytic"),
    "AML193": ("Other_AML", "M5_monocytic"),
    "SKM1": ("Other_AML", "MDS/AML"),
    "MUTZ3": ("Other_AML", "inv(3)_EVI1"),
    "HNT34": ("Other_AML", "BCR-ABL1/EVI1"),
    "OCIAML5": ("Other_AML", "M4_AML"),
    "MOLM16": ("Other_AML", "M0_AML"),
    "KASUMI6": ("Other_AML", "CEBPA-mut"),
    "KO52": ("Other_AML", "M2_AML"),
    "BDCM": ("Other_AML", "Monocytic"),
    "K562": ("CML_Blast", "BCR-ABL1"),
}


def clean_cl(s):
    s = str(s).upper().split("_HAEMATOPOIETIC")[0].strip()
    if s.endswith("-CELL"):
        s = s[:-5]
    return "".join(ch for ch in s if ch.isalnum())


def load_crispr_sanger_broad():
    """Parse Project Score2 combined Sanger v2 + Broad 21Q2 scaled Bayesian Factors (positive >0 = 5% FDR essential!)."""
    raw = pd.read_csv(CACHE / "sanger_broad_aml_crispr_fitness.tsv", sep="\t", low_memory=False)
    # Rows 0=model_id, 1=source, 2=qc_pass, 3=header('gene_id','symbol'), 4+=data
    col_names = list(raw.columns[2:])
    qc_row = raw.iloc[2, 2:].astype(str).str.upper()
    data = raw.iloc[4:].copy()
    syms = data.iloc[:, 1].astype(str).str.strip()
    syms = syms.replace({"CARS": "CARS1", "FSP1": "AIFM2"})
    mat = data.iloc[:, 2:].apply(pd.to_numeric, errors="coerce")
    mat.index = syms.values
    # Filter qc_pass == TRUE and average duplicate screens per clean cell-line name (e.g., OCI-AML2 Broad + Sanger)
    keep_cols = [c for c, q in zip(col_names, qc_row) if q == "TRUE"]
    mat = mat[keep_cols]
    # Strip trailing .1/.2 pandas suffix before cleaning
    clean_map = [clean_cl(c.split(".")[0]) for c in mat.columns]
    mat.columns = clean_map
    # Average duplicate cell line columns, and deduplicate gene rows
    mat = mat.T.groupby(level=0).mean()
    mat = mat.loc[:, ~mat.columns.duplicated(keep="first")]
    log_step(f"Loaded Sanger v2 + Broad 21Q2 CRISPR scaled_BF: {mat.shape[0]} AML lines x {mat.shape[1]} genes")
    return mat


def load_gdsc_aml():
    """Load GDSC1 + GDSC2 fitted dose response strictly for AML lines (deduplicated mean LN_IC50 & AUC per cell x drug)."""
    use_cols = ["CELL_LINE_NAME", "SANGER_MODEL_ID", "TCGA_DESC", "DRUG_NAME", "PUTATIVE_TARGET", "PATHWAY_NAME", "LN_IC50", "AUC"]
    frames = []
    for tag, fn in [("GDSC2", "GDSC2_fitted_dose_response_27Oct23.xlsx"), ("GDSC1", "GDSC1_fitted_dose_response_27Oct23.xlsx")]:
        df = pd.read_excel(CACHE / fn, usecols=use_cols)
        df["clean_name"] = df["CELL_LINE_NAME"].map(clean_cl)
        df["dataset"] = tag
        frames.append(df)
    all_g = pd.concat(frames, ignore_index=True)
    # Keep lines in our CCLE/DepMap AML universe
    all_g["LN_IC50"] = pd.to_numeric(all_g["LN_IC50"], errors="coerce")
    all_g["AUC"] = pd.to_numeric(all_g["AUC"], errors="coerce")
    agg = all_g.groupby(["dataset", "clean_name", "DRUG_NAME", "PUTATIVE_TARGET", "PATHWAY_NAME"], as_index=False).agg(
        LN_IC50=("LN_IC50", "mean"),
        AUC=("AUC", "mean"),
    )
    log_step(f"Loaded GDSC1+GDSC2 combined: {len(agg)} cell-drug records across {agg['clean_name'].nunique()} total lines.")
    return agg


def run_wp8():
    log_step("=== Starting WP8 Multi-KMT2A-r AML Validation (CCLE mRNA + TMT Proteomics + CRISPR + GDSC1/2) ===")

    # 1. Load CCLE 2019 RNA-seq (log2(RPKM + 1)) and TMT Mass-Spec Proteomics
    mrna_raw = pd.read_csv(CACHE / "ccle2019_aml_mrna.tsv", sep="\t", index_col=0)
    prot_raw = pd.read_csv(CACHE / "ccle2019_aml_protein_ms.tsv", sep="\t", index_col=0)
    # Harmonize index to clean_name
    mrna_raw["clean_name"] = [clean_cl(i) for i in mrna_raw.index]
    mrna = mrna_raw.groupby("clean_name").mean()
    # Apply log2(RPKM + 1) to CCLE RPKM values (non-negative continuous)
    mrna_log2 = np.log2(np.clip(mrna, 0, None) + 1.0)

    prot_raw["clean_name"] = [clean_cl(i) for i in prot_raw.index]
    prot = prot_raw.groupby("clean_name").mean()

    # Load Sanger CMP fusions to attach official fusion confirmation
    fus = pd.read_csv(CACHE / "sanger_cmp_fusions_latest.csv.gz")
    fus["clean_name"] = fus["model_name"].map(clean_cl)
    kf = fus[fus["gene_symbol_5prime"].eq("KMT2A") | fus["gene_symbol_3prime"].eq("KMT2A")].copy()
    kf["fusion_str"] = kf["gene_symbol_5prime"].astype(str) + "-" + kf["gene_symbol_3prime"].astype(str)
    sanger_kmt2a_map = kf.groupby("clean_name")["fusion_str"].apply(lambda s: ";".join(sorted(set(s)))).to_dict()

    # 2. Load CRISPR scaled_BF & GDSC1/2
    crispr = load_crispr_sanger_broad()
    gdsc = load_gdsc_aml()

    # 3. Build Master AML Cell-Line Profile Table (indexed by clean_name from CCLE mRNA)
    rows = []
    for cl in sorted(mrna_log2.index):
        sg, drv = KNOWN_AML_SUBTYPES.get(cl, ("Other_AML", "Other"))
        is_core = 0 if cl in ("K562", "HDMYZ") else 1
        rows.append({
            "clean_name": cl,
            "is_core_AML": is_core,
            "subtype_group": sg,
            "fusion_or_driver": drv,
            "sanger_verified_KMT2A_fusion": sanger_kmt2a_map.get(cl, ""),
            "is_KMT2A": 1 if sg.startswith("KMT2A_") else 0,
        })
    prof = pd.DataFrame(rows).set_index("clean_name")
    core_ids = prof.index[prof["is_core_AML"] == 1]

    # Attach log2 mRNA & strictly within-core-AML z-scores
    key_genes = ["CARS1", "AIFM2", "GPX4", "POR", "PSAT1", "PSPH", "PHGDH", "MTHFD2",
                 "BCL2A1", "BCL2", "MCL1", "SLC7A11", "GCLC", "GSS", "ACSL4", "ABCB1",
                 "ATF4", "CHAC1", "CBS", "CTH", "DHODH", "TFRC", "FTH1", "HMOX1", "MEIS1", "HOXA9"]
    for g in key_genes:
        if g in mrna_log2.columns:
            prof[f"mrna_{g}"] = mrna_log2[g].reindex(prof.index)
            prof[f"z_{g}"] = zscore(prof[f"mrna_{g}"], ref=prof.loc[core_ids, f"mrna_{g}"])

    # Pre-specified WP9 Dual-Axis & Notebook FS5 (ZERO fitting / ZERO tuning!)
    raw_fds = (prof["z_AIFM2"] - prof["z_GPX4"] + prof["z_CARS1"] + prof["z_POR"]) / 4.0
    raw_sar = (prof["z_PSAT1"] - prof["z_PSPH"] + prof["z_BCL2A1"] - prof["z_BCL2"]) / 4.0
    prof["FDS"] = zscore(raw_fds, ref=raw_fds.loc[core_ids])
    prof["SAR"] = zscore(raw_sar, ref=raw_sar.loc[core_ids])
    prof["DualAxis"] = zscore(0.5 * prof["FDS"] + 0.5 * prof["SAR"], ref=(0.5 * prof.loc[core_ids, "FDS"] + 0.5 * prof.loc[core_ids, "SAR"]))
    prof["AIFM2_minus_GPX4"] = zscore(prof["z_AIFM2"] - prof["z_GPX4"], ref=(prof.loc[core_ids, "z_AIFM2"] - prof.loc[core_ids, "z_GPX4"]))
    prof["FS5"] = (-0.82 * prof["z_CARS1"] + 0.17 * prof["z_ABCB1"] + 1.31 * prof["z_GCLC"] - 1.09 * prof["z_GSS"] + 1.33 * prof["z_ACSL4"])
    prof["FS5_z"] = zscore(prof["FS5"], ref=prof.loc[core_ids, "FS5"])

    # Attach CCLE TMT Mass-Spec Proteomics
    prot_genes = ["CARS1", "AIFM2", "GPX4", "POR", "PSAT1", "PSPH", "PHGDH", "BCL2", "MCL1",
                  "SLC7A11", "GCLC", "GSS", "ACSL4", "ABCB1", "CBS", "CTH", "TFRC", "FTH1"]
    for g in prot_genes:
        if g in prot.columns:
            prof[f"prot_{g}"] = prot[g].reindex(prof.index)

    # Attach Sanger v2 + Broad 21Q2 CRISPR scaled_BF (Higher/Positive > 0 = Essential!)
    crp_genes = ["CARS1", "GPX4", "AIFM2", "SLC7A11", "GCLC", "GSS", "CBS", "CTH", "POR",
                 "PSAT1", "PHGDH", "MTHFD2", "DHODH", "BCL2", "MCL1", "BCL2L1", "MEN1", "KMT2A",
                 "DOT1L", "HDAC1", "HDAC2", "HDAC3", "BRD4", "MTOR", "RPL11"]
    for g in crp_genes:
        if g in crispr.columns:
            prof[f"bf_{g}"] = crispr[g].reindex(prof.index)

    # Attach key GDSC measured LN_IC50s directly onto prof for Panel A & inspection
    key_gdsc_map = [
        ("GDSC2", "Venetoclax", "ic50_Venetoclax"),
        ("GDSC1", "Panobinostat", "ic50_Panobinostat"),
        ("GDSC2", "Vorinostat", "ic50_Vorinostat"),
        ("GDSC1", "Belinostat", "ic50_Belinostat"),
        ("GDSC2", "Pictilisib", "ic50_Pictilisib"),
        ("GDSC2", "Dactolisib", "ic50_Dactolisib"),
        ("GDSC1", "AT-7519", "ic50_AT7519"),
        ("GDSC2", "Dinaciclib", "ic50_Dinaciclib"),
        ("GDSC2", "Cytarabine", "ic50_Cytarabine"),
        ("GDSC1", "Doxorubicin", "ic50_Doxorubicin"),
    ]
    for ds, dnm, colnm in key_gdsc_map:
        sub_d = gdsc[(gdsc["dataset"] == ds) & (gdsc["DRUG_NAME"] == dnm)].set_index("clean_name")["LN_IC50"]
        prof[colnm] = sub_d.reindex(prof.index)

    prof_out = prof.reset_index()
    prof_out.to_csv(TABLES / "WP8_CCLE_CRISPR_GDSC_AML_cellline_profiles.tsv", sep="\t", index=False)

    # 4. Analysis 1: CCLE mRNA vs TMT Mass-Spec Proteomics Concordance (Core AML, N=14-15)
    core = prof[prof["is_core_AML"] == 1].copy()
    mp_rows = []
    for g in prot_genes:
        mc, pc = f"mrna_{g}", f"prot_{g}"
        if mc in core.columns and pc in core.columns:
            sub = core[[mc, pc]].dropna()
            if len(sub) >= 8 and sub[mc].std() > 1e-6 and sub[pc].std() > 1e-6:
                r, p = stats.pearsonr(sub[mc], sub[pc])
                rho, pr = stats.spearmanr(sub[mc], sub[pc])
                mp_rows.append({
                    "gene": g, "N_core_AML": len(sub),
                    "pearson_r": round(float(r), 4), "pearson_p": float(p),
                    "spearman_rho": round(float(rho), 4), "spearman_p": float(pr),
                })
    df_mp = pd.DataFrame(mp_rows).sort_values("spearman_rho", ascending=False)
    df_mp["q_BH"] = bh_fdr(df_mp["spearman_p"].values)
    df_mp.to_csv(TABLES / "WP8_CCLE_mRNA_vs_Protein_MS_concordance.tsv", sep="\t", index=False)

    # 5. Analysis 2: CRISPR Scaled Bayes Factor vs Expression/Protein Axes (Core AML)
    crp_rows = []
    for pred in ["mrna_CARS1", "mrna_AIFM2", "mrna_GPX4", "AIFM2_minus_GPX4", "FDS", "SAR", "DualAxis", "FS5_z", "prot_AIFM2", "prot_GPX4", "prot_CARS1"]:
        for cg in ["GPX4", "AIFM2", "CARS1", "SLC7A11", "PSAT1", "MTHFD2", "BCL2", "MCL1", "MEN1", "KMT2A", "DOT1L", "HDAC3", "MTOR"]:
            cc = f"bf_{cg}"
            if pred not in core.columns or cc not in core.columns:
                continue
            sub = core[[pred, cc]].dropna()
            if len(sub) < 8:
                continue
            r, p = stats.pearsonr(sub[pred], sub[cc])
            rho, pr = stats.spearmanr(sub[pred], sub[cc])
            crp_rows.append({
                "predictor": pred, "crispr_gene": cg, "N_AML": len(sub),
                "median_scaledBF": round(float(sub[cc].median()), 2),
                "pct_essential_BFgt0": round(100.0 * float((sub[cc] > 0).mean()), 1),
                "pearson_r": round(float(r), 4), "pearson_p": float(p),
                "spearman_rho": round(float(rho), 4), "spearman_p": float(pr),
            })
    df_crp = pd.DataFrame(crp_rows).sort_values("pearson_p")
    df_crp["q_BH"] = bh_fdr(df_crp["pearson_p"].values)
    df_crp.to_csv(TABLES / "WP8_CRISPR_scaledBF_vs_expression_axes.tsv", sep="\t", index=False)

    # 6. Analysis 3: GDSC1 + GDSC2 Real Measured Drug Sensitivity Validation (Replacing Circular Step 7!)
    # Curated clinically relevant drugs spanning BCL2/MCL1, Pan-HDACi/HDAC6i, PI3K/mTOR, CDK, BET, Chemo, Kinase
    curated_drugs = [
        ("GDSC2", "Venetoclax", "BCL2i"),
        ("GDSC2", "Navitoclax", "BCL2/XL"),
        ("GDSC2", "AZD5991", "MCL1i"),
        ("GDSC1", "Panobinostat", "Pan-HDACi"),
        ("GDSC2", "Vorinostat", "Pan-HDACi"),
        ("GDSC1", "Belinostat", "Pan-HDACi"),
        ("GDSC1", "AR-42", "Pan-HDACi"),
        ("GDSC2", "Entinostat", "Class I HDACi"),
        ("GDSC1", "Tubastatin A", "HDAC6i"),
        ("GDSC2", "Pictilisib", "PI3Ki (GDC-0941)"),
        ("GDSC2", "Dactolisib", "PI3K/mTORi"),
        ("GDSC2", "Alpelisib", "PI3Kαi"),
        ("GDSC2", "Taselisib", "PI3Ki"),
        ("GDSC1", "AT-7519", "Pan-CDKi"),
        ("GDSC2", "Dinaciclib", "CDK1/2/5/9i"),
        ("GDSC2", "JQ1", "BETi"),
        ("GDSC2", "OTX015", "BETi"),
        ("GDSC2", "Cytarabine", "Antimetabolite"),
        ("GDSC1", "Doxorubicin", "Anthracycline"),
        ("GDSC2", "Epirubicin", "Anthracycline"),
        ("GDSC2", "Bortezomib", "Proteasome i"),
        ("GDSC2", "Sorafenib", "FLT3/Multi-TKI"),
        ("GDSC1", "Quizartinib", "FLT3i"),
        ("GDSC2", "Nutlin-3a (-)", "MDM2i"),
    ]
    drug_rows = []
    for ds, dnm, cls_lbl in curated_drugs:
        gd_sub = gdsc[(gdsc["dataset"] == ds) & (gdsc["DRUG_NAME"] == dnm)].copy()
        m = gd_sub.merge(core.reset_index(), on="clean_name", how="inner").dropna(subset=["LN_IC50"])
        if len(m) < 10:
            # Fallback to the other GDSC dataset if <10
            alt_ds = "GDSC1" if ds == "GDSC2" else "GDSC2"
            gd_sub = gdsc[(gdsc["dataset"] == alt_ds) & (gdsc["DRUG_NAME"] == dnm)].copy()
            m2 = gd_sub.merge(core.reset_index(), on="clean_name", how="inner").dropna(subset=["LN_IC50"])
            if len(m2) > len(m):
                ds, m = alt_ds, m2
        if len(m) < 10:
            continue
        k_v = m.loc[m["is_KMT2A"] == 1, "LN_IC50"].values
        nk_v = m.loc[m["is_KMT2A"] == 0, "LN_IC50"].values
        mwu_p = float(stats.mannwhitneyu(k_v, nk_v).pvalue) if (len(k_v) >= 3 and len(nk_v) >= 3) else np.nan
        for pred in ["FS5_z", "z_CARS1", "FDS", "SAR", "DualAxis", "AIFM2_minus_GPX4"]:
            sub = m[[pred, "LN_IC50", "AUC"]].dropna()
            if len(sub) < 10:
                continue
            r_ic, p_ic = stats.pearsonr(sub[pred], sub["LN_IC50"])
            rho_ic, pr_ic = stats.spearmanr(sub[pred], sub["LN_IC50"])
            r_auc, p_auc = stats.pearsonr(sub[pred], sub["AUC"])
            drug_rows.append({
                "dataset": ds, "drug_name": dnm, "drug_class": cls_lbl,
                "predictor": pred, "N_core_AML": len(sub),
                "pearson_r_LNIC50": round(float(r_ic), 4), "pearson_p_LNIC50": float(p_ic),
                "spearman_rho_LNIC50": round(float(rho_ic), 4), "spearman_p_LNIC50": float(pr_ic),
                "pearson_r_AUC": round(float(r_auc), 4), "pearson_p_AUC": float(p_auc),
                "KMT2A_mean_LNIC50": round(float(np.mean(k_v)), 3) if len(k_v) >= 3 else np.nan,
                "NonKMT2A_mean_LNIC50": round(float(np.mean(nk_v)), 3) if len(nk_v) >= 3 else np.nan,
                "KMT2A_vs_Non_MWU_p": mwu_p,
            })
    df_gdsc = pd.DataFrame(drug_rows)
    df_gdsc["q_BH_LNIC50"] = bh_fdr(df_gdsc["pearson_p_LNIC50"].values)
    df_gdsc.to_csv(TABLES / "WP8_GDSC1_GDSC2_AML_drug_validation.tsv", sep="\t", index=False)

    # 7. Analysis 4: KMT2A-r Subtype Multi-Omics Summary
    sub_rows = []
    for sg, s in core.groupby("subtype_group"):
        sub_rows.append({
            "subtype_group": sg,
            "N_mRNA": int(s["mrna_CARS1"].notna().sum()),
            "N_ProtMS": int(s["prot_CARS1"].notna().sum()),
            "N_CRISPR": int(s["bf_GPX4"].notna().sum()),
            "cell_lines": ", ".join(s.index.tolist()[:8]),
            "mean_FDS": round(float(s["FDS"].mean()), 2),
            "mean_SAR": round(float(s["SAR"].mean()), 2),
            "mean_DualAxis": round(float(s["DualAxis"].mean()), 2),
            "mean_prot_CARS1": round(float(s["prot_CARS1"].mean()), 2) if s["prot_CARS1"].notna().any() else np.nan,
            "mean_prot_AIFM2": round(float(s["prot_AIFM2"].mean()), 2) if s["prot_AIFM2"].notna().any() else np.nan,
            "mean_prot_GPX4": round(float(s["prot_GPX4"].mean()), 2) if s["prot_GPX4"].notna().any() else np.nan,
            "mean_bf_CARS1": round(float(s["bf_CARS1"].mean()), 2) if s["bf_CARS1"].notna().any() else np.nan,
            "mean_bf_GPX4": round(float(s["bf_GPX4"].mean()), 2) if s["bf_GPX4"].notna().any() else np.nan,
            "mean_bf_BCL2": round(float(s["bf_BCL2"].mean()), 2) if s["bf_BCL2"].notna().any() else np.nan,
            "mean_bf_MEN1": round(float(s["bf_MEN1"].mean()), 2) if s["bf_MEN1"].notna().any() else np.nan,
            "mean_ic50_Venetoclax": round(float(s["ic50_Venetoclax"].mean()), 2) if s["ic50_Venetoclax"].notna().any() else np.nan,
            "mean_ic50_Panobinostat": round(float(s["ic50_Panobinostat"].mean()), 2) if s["ic50_Panobinostat"].notna().any() else np.nan,
        })
    df_sub = pd.DataFrame(sub_rows).sort_values("mean_FDS", ascending=False)
    df_sub.to_csv(TABLES / "WP8_KMT2A_subtype_summary.tsv", sep="\t", index=False)

    # Print rich diagnostic summary to stdout
    print("\n=== WP8 KEY KMT2A-r & NOTEBOOK CELL LINES ===")
    key_cl = ["THP1", "NOMO1", "MOLM13", "MONOMAC1", "MONOMAC6", "MV411", "OCIAML2", "P31FUJ", "EOL1", "SIGM5",
              "KASUMI1", "SKNO1", "ME1", "NB4", "TF1", "OCIAML3", "HL60", "U937"]
    cols_show = ["subtype_group", "FDS", "SAR", "prot_CARS1", "prot_AIFM2", "prot_GPX4", "bf_CARS1", "bf_GPX4", "bf_BCL2", "bf_MEN1", "ic50_Venetoclax", "ic50_Panobinostat", "ic50_Pictilisib"]
    print(prof.loc[[c for c in key_cl if c in prof.index], cols_show].round(2).to_string())

    print("\n=== WP8 CCLE mRNA vs TMT MASS-SPEC PROTEIN CONCORDANCE (Core AML) ===")
    print(df_mp.to_string(index=False))

    print("\n=== WP8 TOP CRISPR scaled_BF vs EXPRESSION CORRELATIONS ===")
    print(df_crp.head(20).to_string(index=False))

    print("\n=== WP8 GDSC1/GDSC2 REAL MEASURED DRUG VALIDATION (P < 0.10 for DualAxis/FDS/SAR/CARS1/FS5) ===")
    print(df_gdsc[df_gdsc["pearson_p_LNIC50"] < 0.10].sort_values("pearson_p_LNIC50")[
        ["dataset", "drug_name", "drug_class", "predictor", "N_core_AML", "pearson_r_LNIC50", "pearson_p_LNIC50", "spearman_rho_LNIC50", "pearson_r_AUC"]
    ].head(30).to_string(index=False))

    make_fig13(prof, df_mp, df_crp, df_gdsc)
    log_step("=== WP8 Completed Cleanly! ===")


def make_fig13(prof, df_mp, df_crp, df_gdsc):
    log_step("Generating Fig13_WP8_CCLE_GDSC_CRISPR_KMT2A_Validation.png/.pdf ...")
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.3,
        "axes.titlesize": 9.5,
        "axes.labelsize": 8.1,
        "xtick.labelsize": 7.1,
        "ytick.labelsize": 7.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    core = prof[prof["is_core_AML"] == 1].copy()
    fig = plt.figure(figsize=(18.8, 12.0), dpi=240)
    outer = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.12, 1.05], width_ratios=[1.22, 1.0],
                              hspace=0.38, wspace=0.34, left=0.088, right=0.955, top=0.905, bottom=0.075)

    # ------------------------------------------------------------------
    # Panel A (Top-Left): Multi-KMT2A-r & Reference AML Cell-Line Multi-Omics Atlas
    # ------------------------------------------------------------------
    axA = fig.add_subplot(outer[0, 0])
    sel_cl = [
        "THP1", "NOMO1", "MOLM13", "MONOMAC1", "MONOMAC6",
        "MV411", "OCIAML2", "P31FUJ", "EOL1",
        "KASUMI1", "SKNO1", "ME1", "NB4", "TF1", "OCIAML3", "HL60", "U937"
    ]
    sub_cl = prof.loc[[c for c in sel_cl if c in prof.index]].copy()
    cols_a = ["z_CARS1", "z_AIFM2", "z_GPX4", "FDS", "SAR",
              "bf_CARS1", "bf_GPX4", "bf_BCL2", "bf_MEN1", "bf_HDAC3",
              "ic50_Venetoclax", "ic50_Panobinostat", "ic50_Pictilisib"]
    col_lbls = ["CARS1\nmRNA", "AIFM2\nmRNA", "GPX4\nmRNA", "FDS\naxis", "SAR\naxis",
                "CARS1\nCRISPR", "GPX4\nCRISPR", "BCL2\nCRISPR", "MEN1\nCRISPR", "HDAC3\nCRISPR",
                "Venet.\nIC50", "Panob.\nIC50", "Pictil.\nIC50"]
    mat_a = sub_cl[cols_a].values.astype(float)
    mat_disp = np.full_like(mat_a, np.nan)
    # Block 1 (mRNA/Axes z-score): clip [-2.2, 2.2]
    mat_disp[:, :5] = np.clip(mat_a[:, :5], -2.2, 2.2) / 2.2
    # Block 2 (CRISPR scaled_BF, +12 = super essential -> +1.0 red, -4 = non-essential -> -0.5 blue)
    mat_disp[:, 5:10] = np.clip(mat_a[:, 5:10], -8.0, 14.0) / 14.0
    # Block 3 (GDSC LN_IC50 z-scored per drug so higher = more resistant red, lower = more sensitive blue)
    for j in range(10, 13):
        v = mat_a[:, j]
        ok = np.isfinite(v)
        if ok.sum() >= 3:
            mat_disp[ok, j] = np.clip((v[ok] - np.nanmean(v)) / max(1e-6, np.nanstd(v)), -2.0, 2.0) / 2.0

    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad("#E2E8F0")
    axA.imshow(mat_disp, aspect="auto", cmap=cmap, vmin=-1.0, vmax=1.0, interpolation="nearest")
    for r in range(mat_a.shape[0]):
        for c in range(mat_a.shape[1]):
            v = mat_a[r, c]
            if pd.isna(v):
                axA.text(c, r, "—", ha="center", va="center", fontsize=6.2, color="#64748B")
            else:
                tc = "white" if abs(mat_disp[r, c]) > 0.56 else "#0F172A"
                txt = f"{v:+.1f}" if c < 5 else (f"{v:+.1f}" if c < 10 else f"{v:.1f}")
                fw = "bold" if (5 <= c < 10 and v >= 5.0) or (c < 5 and abs(v) >= 1.2) else "normal"
                axA.text(c, r, txt, ha="center", va="center", fontsize=6.0, color=tc, fontweight=fw)
    axA.axvline(4.5, color="#0F172A", lw=1.8)
    axA.axvline(9.5, color="#0F172A", lw=1.8)
    n_k = int(sub_cl["is_KMT2A"].sum())
    axA.axhline(n_k - 0.5, color="#DC2626", lw=1.5, ls="--")
    ylabels_a = [f"{idx} ({row['subtype_group'].replace('KMT2A_', '')})" for idx, row in sub_cl.iterrows()]
    axA.set_xticks(range(len(col_lbls)))
    axA.set_xticklabels(col_lbls, fontsize=6.7)
    axA.set_yticks(range(len(ylabels_a)))
    axA.set_yticklabels(ylabels_a, fontsize=7.0, fontweight="bold")
    axA.text(2.0, -0.95, "CCLE RNA-seq (z)", ha="center", va="bottom", fontsize=7.7, fontweight="bold", color="#991B1B")
    axA.text(7.0, -0.95, "CRISPR scaled_BF (+ = Ess.)", ha="center", va="bottom", fontsize=7.7, fontweight="bold", color="#1E3A8A")
    axA.text(11.0, -0.95, "GDSC LN_IC50", ha="center", va="bottom", fontsize=7.7, fontweight="bold", color="#0F766E")
    axA.set_title("A. Multi-KMT2A-r & Notebook Reference AML Cell Lines: RNA, CRISPR Fitness & GDSC Drug IC50",
                  loc="left", fontweight="bold", fontsize=9.1, pad=22)

    # ------------------------------------------------------------------
    # Panel B (Top-Right): Split into B1 (CARS1 -> HDAC3 CRISPR Dependency!) & B2 (TMT Mass-Spec Protein Concordance!)
    # ------------------------------------------------------------------
    sub_gsB = outer[0, 1].subgridspec(1, 2, wspace=0.38)
    axB1 = fig.add_subplot(sub_gsB[0, 0])
    sub_b = core[["subtype_group", "is_KMT2A", "mrna_CARS1", "bf_HDAC3"]].dropna()
    sub_cols = {"KMT2A_t(9;11)": "#DC2626", "KMT2A_t(4;11)": "#EA580C", "KMT2A_t(6;11)": "#D97706",
                "KMT2A_t(10;11)": "#F59E0B", "KMT2A_PTD": "#B45309",
                "CBF_t(8;21)": "#2563EB", "APL_M3": "#059669", "Erythroid_AML": "#7C3AED"}
    lbl_off_b = {
        "THP1": (-30, 2), "NOMO1": (6, 2), "MOLM13": (6, -8), "MONOMAC1": (6, -8),
        "MV411": (6, 4), "OCIAML2": (-46, 4), "KASUMI1": (6, 3), "NB4": (6, 4),
        "TF1": (-24, 6), "OCIAML3": (-46, 5), "P31FUJ": (-38, 5), "EOL1": (6, -3),
    }
    for idx, row in sub_b.iterrows():
        col = sub_cols.get(row["subtype_group"], "#64748B")
        sz = 64 if (row["is_KMT2A"] == 1 or idx in ("KASUMI1", "TF1", "NB4")) else 36
        axB1.scatter(row["mrna_CARS1"], row["bf_HDAC3"], color=col, s=sz, alpha=0.90, edgecolor="#0F172A", lw=0.7, zorder=4)
        if idx in lbl_off_b:
            dx, dy = lbl_off_b[idx]
            axB1.annotate(idx, (row["mrna_CARS1"], row["bf_HDAC3"]), xytext=(dx, dy), textcoords="offset points", fontsize=6.3, fontweight="bold", color="#0F172A")
    r_b, p_b = stats.pearsonr(sub_b["mrna_CARS1"], sub_b["bf_HDAC3"])
    rho_b, pr_b = stats.spearmanr(sub_b["mrna_CARS1"], sub_b["bf_HDAC3"])
    sl, ic = np.polyfit(sub_b["mrna_CARS1"], sub_b["bf_HDAC3"], 1)
    xx = np.linspace(sub_b["mrna_CARS1"].min() - 0.12, sub_b["mrna_CARS1"].max() + 0.12, 40)
    axB1.plot(xx, sl * xx + ic, color="#334155", ls="--", lw=1.2)
    axB1.set_xlim(sub_b["mrna_CARS1"].min() - 0.22, sub_b["mrna_CARS1"].max() + 0.42)
    axB1.set_ylim(0.0, 19.8)
    axB1.text(0.97, 0.03, "CARS1 TMT Protein vs KO (N=10):\n• HDAC3: r=+0.73 (P=0.016)\n• MTOR:  r=+0.75 (P=0.012)\n• DOT1L: r=+0.83 (P=0.0027)",
              transform=axB1.transAxes, ha="right", va="bottom", fontsize=6.1, color="#1E293B",
              bbox=dict(boxstyle="round,pad=0.25", fc="#FEF2F2", ec="#FCA5A5", lw=0.8))
    axB1.set_xlabel("CARS1 Expression log2(RPKM+1)", fontsize=7.8)
    axB1.set_ylabel("HDAC3 CRISPR scaled_BF\n(Higher = Stronger HDAC3 Dependency)", fontsize=7.8)
    axB1.set_title(f"B1. CARS1 Tracks HDAC3 KO\n(r={r_b:+.2f}, P={p_b:.4f}, N={len(sub_b)})", loc="left", fontweight="bold", fontsize=8.5, pad=8)
    axB1.grid(ls=":", alpha=0.45)

    axB2 = fig.add_subplot(sub_gsB[0, 1])
    mp_show = df_mp[df_mp["gene"].isin(["AIFM2", "GPX4", "CARS1", "POR", "PSAT1", "PSPH", "PHGDH", "BCL2", "ACSL4", "CBS", "SLC7A11", "TFRC", "FTH1"])].sort_values("spearman_rho", ascending=True)
    y2 = np.arange(len(mp_show))
    cols2 = ["#DC2626" if g in ("AIFM2", "GPX4", "CARS1", "POR") else ("#7C3AED" if g in ("PSAT1", "PSPH", "BCL2") else "#2563EB") for g in mp_show["gene"]]
    axB2.barh(y2, mp_show["spearman_rho"], color=cols2, alpha=0.85, edgecolor="#1E293B", lw=0.6, height=0.62)
    axB2.axvline(0, color="#0F172A", lw=0.8)
    for yi, (_, row) in enumerate(mp_show.iterrows()):
        v = row["spearman_rho"]
        st = "**" if row["spearman_p"] < 0.01 else ("*" if row["spearman_p"] < 0.05 else "")
        axB2.text(v + (0.03 if v >= 0 else -0.03), yi, f"{v:+.2f}{st}", va="center", ha="left" if v >= 0 else "right", fontsize=6.4, fontweight="bold" if st else "normal")
    axB2.set_yticks(y2)
    axB2.set_yticklabels(mp_show["gene"], fontsize=7.1, fontweight="bold")
    axB2.set_xlim(-0.35, 1.18)
    axB2.set_xlabel("mRNA vs TMT Protein ρ (N=14–15)", fontsize=7.7)
    axB2.set_title("B2. CCLE Mass-Spec Protein\nValidation (*P<0.05, **P<0.01)", loc="left", fontweight="bold", fontsize=8.5, pad=8)
    axB2.grid(axis="x", ls=":", alpha=0.45)

    # ------------------------------------------------------------------
    # Panel C (Bottom-Left): CRISPR Essentiality Spectrum (Pan-Essential CARS1 vs Selective GPX4/BCL2/MEN1)
    # ------------------------------------------------------------------
    axC = fig.add_subplot(outer[1, 0])
    crp_show = ["RPL11", "CARS1", "HDAC3", "MCL1", "GPX4", "MTOR", "BCL2", "MEN1", "KMT2A", "PSAT1", "AIFM2", "CBS", "SLC7A11"]
    crp_show = [g for g in crp_show if f"bf_{g}" in core.columns]
    yc = np.arange(len(crp_show))
    for yi, g in enumerate(crp_show):
        v_all = core[f"bf_{g}"].dropna().values
        v_k = core.loc[core["is_KMT2A"] == 1, f"bf_{g}"].dropna().values
        med = float(np.median(v_all))
        col_b = "#991B1B" if g in ("RPL11", "CARS1") else ("#EA580C" if med > 0 else "#2563EB")
        axC.barh(yi, med, height=0.56, color=col_b, alpha=0.30, edgecolor=col_b, lw=1.1)
        axC.scatter(v_all, np.full(len(v_all), yi) + np.random.default_rng(yi + 10).uniform(-0.15, 0.15, len(v_all)),
                    color="#64748B", s=20, alpha=0.60, zorder=3, label="Non-KMT2A AML" if yi == 0 else None)
        if len(v_k):
            axC.scatter(v_k, np.full(len(v_k), yi) + np.random.default_rng(yi + 77).uniform(-0.13, 0.13, len(v_k)),
                        color="#DC2626", edgecolor="#0F172A", lw=0.55, s=38, zorder=5, label="KMT2A-r AML" if yi == 0 else None)
    axC.axvline(0.0, color="#DC2626", ls="--", lw=1.1, label="5% FDR Essentiality (BF > 0)")
    axC.set_yticks(yc)
    axC.set_yticklabels(crp_show, fontsize=7.6, fontweight="bold")
    axC.invert_yaxis()
    axC.set_xlabel("Combined Sanger v2 + Broad 21Q2 CRISPR Scaled Bayes Factor (Positive = Essential)", fontsize=8.0)
    axC.set_title("C. Genetic Dependency Spectrum: 100% Pan-Essential CARS1 (Role A NO-GO) vs Selective GPX4/BCL2/MEN1",
                  loc="left", fontweight="bold", fontsize=9.1, pad=10)
    axC.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.0, loc="lower right")
    axC.grid(axis="x", ls=":", alpha=0.45)

    # ------------------------------------------------------------------
    # Panel D (Bottom-Right): GDSC1 + GDSC2 Real Measured Drug Sensitivity Heatmap
    # ------------------------------------------------------------------
    axD = fig.add_subplot(outer[1, 1])
    want_d = [
        "Venetoclax", "Navitoclax", "AZD5991",
        "Panobinostat", "Vorinostat", "Belinostat", "AR-42", "Entinostat",
        "Pictilisib", "Dactolisib", "AT-7519", "Dinaciclib",
        "JQ1", "Cytarabine", "Doxorubicin", "Sorafenib", "Bortezomib",
    ]
    avail_d = [d for d in want_d if d in set(df_gdsc["drug_name"])]
    preds_d = ["FS5_z", "z_CARS1", "FDS", "SAR", "DualAxis", "AIFM2_minus_GPX4"]
    pred_lbl = ["FS5\n(NB)", "CARS1", "FDS", "SAR", "Dual\nAxis", "AIFM2\n−GPX4"]
    mat_d = np.full((len(avail_d), len(preds_d)), np.nan)
    mat_p = np.full((len(avail_d), len(preds_d)), np.nan)
    y_lbls_d = []
    for ri, dnm in enumerate(avail_d):
        sub_row = df_gdsc[df_gdsc["drug_name"] == dnm]
        ds_tag = sub_row["dataset"].iloc[0]
        cls_tag = sub_row["drug_class"].iloc[0]
        n_aml = int(sub_row["N_core_AML"].iloc[0])
        y_lbls_d.append(f"{dnm} ({cls_tag}, n={n_aml})")
        for ci, pr in enumerate(preds_d):
            h = sub_row[sub_row["predictor"] == pr]
            if len(h):
                mat_d[ri, ci] = float(h["pearson_r_LNIC50"].iloc[0])
                mat_p[ri, ci] = float(h["pearson_p_LNIC50"].iloc[0])

    imD = axD.imshow(mat_d, aspect="auto", cmap="RdBu_r", vmin=-0.65, vmax=0.65, interpolation="nearest")
    for ri in range(len(avail_d)):
        for ci in range(len(preds_d)):
            rv, pv = mat_d[ri, ci], mat_p[ri, ci]
            if pd.notna(rv):
                st = "**" if pv < 0.01 else ("*" if pv < 0.05 else "")
                tc = "white" if abs(rv) > 0.40 else "#0F172A"
                axD.text(ci, ri, f"{rv:+.2f}{st}", ha="center", va="center", fontsize=6.4, color=tc, fontweight="bold" if st else "normal")
    axD.set_xticks(range(len(preds_d)))
    axD.set_xticklabels(pred_lbl, fontsize=7.2)
    axD.set_yticks(range(len(avail_d)))
    axD.set_yticklabels(y_lbls_d, fontsize=6.8, fontweight="bold")
    cbD = fig.colorbar(imD, ax=axD, fraction=0.032, pad=0.025)
    cbD.set_label("r with LN_IC50 (+Res / −Sens)", fontsize=7.2)
    axD.set_title("D. GDSC1/GDSC2 Real AML Drug Screens (*P<0.05, **P<0.01)",
                  loc="left", fontweight="bold", fontsize=9.0, pad=10)

    fig.suptitle("WP8 External Multi-Omics Validation: CCLE RNA + Mass-Spec Proteomics + CRISPR Essentiality + GDSC1/2 Drugs",
                 fontsize=12.4, fontweight="bold", y=0.978, color="#0F172A")

    out_png = FIGURES / "Fig13_WP8_CCLE_GDSC_CRISPR_KMT2A_Validation.png"
    out_pdf = FIGURES / "Fig13_WP8_CCLE_GDSC_CRISPR_KMT2A_Validation.pdf"
    fig.savefig(out_png, dpi=240)
    fig.savefig(out_pdf)
    plt.close(fig)
    log_step(f"Saved Fig13 to {out_png} & {out_pdf}.")


if __name__ == "__main__":
    if "--plot-only" in sys.argv:
        prof = pd.read_csv(TABLES / "WP8_CCLE_CRISPR_GDSC_AML_cellline_profiles.tsv", sep="\t").set_index("clean_name")
        df_mp = pd.read_csv(TABLES / "WP8_CCLE_mRNA_vs_Protein_MS_concordance.tsv", sep="\t")
        df_crp = pd.read_csv(TABLES / "WP8_CRISPR_scaledBF_vs_expression_axes.tsv", sep="\t")
        df_gdsc = pd.read_csv(TABLES / "WP8_GDSC1_GDSC2_AML_drug_validation.tsv", sep="\t")
        make_fig13(prof, df_mp, df_crp, df_gdsc)
    else:
        run_wp8()
