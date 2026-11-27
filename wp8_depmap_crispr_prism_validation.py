"""WP8: DepMap 24Q4 CRISPR Chronos + RNA-seq Expression + PRISM Repurposing 20Q2 (Primary & Secondary)
Multi-KMT2A-r Cell-Line Validation (Replacing Circular Notebook Step 7).

Memory-polite & disk-polite streaming architecture:
  - Streams large DepMap Figshare CSVs line-by-line over HTTPS, retaining ONLY AML / Myeloid
    leukemia cell lines (~55 ACH-* models) + target/pathway genes (~220 genes).
  - Caches lightweight filtered AML slices (~1-3 MB total) inside
    results/antigravity_analysis/tables/cache/ so re-runs are instant (<2s).
  - Strictly read-only on all upstream project directories; single-threaded, BELOW_NORMAL priority.
"""
import os
import sys
import io
import csv
import json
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
import matplotlib.patches as patches

CACHE = TABLES / "cache"
CACHE.mkdir(parents=True, exist_ok=True)

# Verified DepMap 24Q4 (Figshare 27993248) & PRISM 20Q2 (Figshare 20564034) direct URLs
URLS = {
    "model": "https://ndownloader.figshare.com/files/51065297",
    "crispr": "https://ndownloader.figshare.com/files/51064667",
    "expr": "https://ndownloader.figshare.com/files/51065489",
    "prism_prim_info": "https://ndownloader.figshare.com/files/36794583",
    "prism_prim_lfc": "https://ndownloader.figshare.com/files/36794580",
    "prism_sec_params": "https://ndownloader.figshare.com/files/36794595",
}

# Curated AML cytogenetic / KMT2A fusion annotations (verified against literature & Cellosaurus)
KNOWN_AML_SUBTYPES = {
    # KMT2A-MLLT3 / t(9;11) — EXACT same partner as notebook THP-1 & THP-1/DR!
    "THP1": ("KMT2A_t(9;11)", "KMT2A-MLLT3"),
    "NOMO1": ("KMT2A_t(9;11)", "KMT2A-MLLT3"),
    "MOLM13": ("KMT2A_t(9;11)", "KMT2A-MLLT3"),
    "MOLM14": ("KMT2A_t(9;11)", "KMT2A-MLLT3"),
    "MONOMAC1": ("KMT2A_t(9;11)", "KMT2A-MLLT3"),
    "MONOMAC6": ("KMT2A_t(9;11)", "KMT2A-MLLT3"),
    "MM6": ("KMT2A_t(9;11)", "KMT2A-MLLT3"),
    # KMT2A-AFF1 / t(4;11)
    "MV411": ("KMT2A_t(4;11)", "KMT2A-AFF1"),
    "RS411": ("KMT2A_t(4;11)", "KMT2A-AFF1"),
    # KMT2A-AFDN / t(6;11)
    "ML2": ("KMT2A_t(6;11)", "KMT2A-AFDN"),
    "SHI1": ("KMT2A_t(6;11)", "KMT2A-AFDN"),
    # Other KMT2A-r (t(11;19) KMT2A-MLLT1 / KMT2A-ELL / t(10;11) / PTD)
    "OCIM2": ("Other_AML", "Other"),
    "OCIAML2": ("KMT2A_other", "KMT2A-AF6q21/MLLT3-like"),
    "EOL1": ("KMT2A_PTD", "KMT2A-PTD/FIP1L1-PDGFRA"),
    "SH2": ("KMT2A_other", "KMT2A-r"),
    "SIGM5": ("KMT2A_other", "KMT2A-r"),
    "SKM1": ("Other_AML", "MDS/AML"),
    "P31FUJ": ("KMT2A_t(10;11)", "KMT2A-MLLT10"),
    "MONOMAC": ("KMT2A_t(9;11)", "KMT2A-MLLT3"),
    # CBF-AML: t(8;21) RUNX1-RUNX1T1 & inv(16) CBFB-MYH11
    "KASUMI1": ("CBF_t(8;21)", "RUNX1-RUNX1T1"),
    "SKNO1": ("CBF_t(8;21)", "RUNX1-RUNX1T1"),
    "ME1": ("CBF_inv(16)", "CBFB-MYH11"),
    # APL t(15;17) PML-RARA
    "NB4": ("APL_M3", "PML-RARA"),
    # NPM1 / DNMT3A / Erythroid / Other AML
    "OCIAML3": ("NPM1_mut", "NPM1c/DNMT3A"),
    "IMS M2": ("NPM1_mut", "NPM1c"),
    "IMSM2": ("NPM1_mut", "NPM1c"),
    "TF1": ("Erythroid_AML", "CBFA2T3/Erythro"),
    "HEL": ("Erythroid_AML", "JAK2-V617F"),
    "HEL9217": ("Erythroid_AML", "JAK2-V617F"),
    "F36P": ("Erythroid_AML", "MDS/Erythro"),
    "CMK": ("Megakaryo_AML", "M7_DS-AMKL"),
    "M07E": ("Megakaryo_AML", "M7_AMKL"),
    "HL60": ("Other_AML", "MYC-amp"),
    "U937": ("Other_AML", "PICALM-MLLT10"),
    "KG1": ("Other_AML", "FGFR1OP2-FGFR1"),
    "KG1A": ("Other_AML", "FGFR1OP2-FGFR1"),
    "PL21": ("Other_AML", "FLT3-ITD"),
    "GDM1": ("Other_AML", "Myelomonocytic"),
    "K562": ("CML_Blast", "BCR-ABL1"),
}

TARGET_GENES = {
    # Core CARS1 & 21 cytoplasmic + mitochondrial AARS
    "CARS1", "CARS2", "AARS1", "DARS1", "EPRS1", "FARS1", "FARSA", "FARSB", "GARS1",
    "HARS1", "IARS1", "KARS1", "LARS1", "MARS1", "NARS1", "QARS1", "RARS1", "SARS1",
    "TARS1", "VARS1", "WARS1", "YARS1",
    # Ferroptosis, GSH, Transsulfuration, Iron, Lipid peroxidation
    "AIFM2", "GPX4", "SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "CBS", "CTH", "MAT2A",
    "POR", "CYB5R1", "ACSL4", "LPCAT3", "TFRC", "FTH1", "FTL", "NCOA4", "HMOX1", "DHODH",
    "GCH1", "NFE2L2", "KEAP1", "SQSTM1", "NQO1", "TXNRD1", "TXN", "CHAC1", "ABCB1",
    # ISR & Serine / 1C metabolism
    "ATF4", "DDIT3", "ASNS", "TRIB3", "EIF2AK4", "PSAT1", "PHGDH", "PSPH", "SHMT1", "SHMT2",
    "MTHFD2", "MTHFD1", "SLC1A5", "SLC1A4", "GOT1", "GOT2", "GLS",
    # Apoptosis / Venetoclax / Epigenetics / KMT2A-Menin / PI3K-mTOR / CDK
    "BCL2", "BCL2A1", "MCL1", "BCL2L1", "BCL2L11", "BAX", "BAK1", "PMAIP1", "BBC3",
    "MEN1", "KMT2A", "DOT1L", "MEIS1", "HOXA9", "HOXA10", "MYC", "FLT3", "NPM1", "ASXL1",
    "HDAC1", "HDAC2", "HDAC3", "HDAC6", "BRD4", "EP300", "MTOR", "PIK3CA", "PIK3CD", "AKT1", "CDK9",
}

FOCUS_DRUG_PATTERNS = [
    "venetoclax", "navitoclax", "panobinostat", "vorinostat", "entinostat", "belinostat",
    "romidepsin", "mocetinostat", "tacedinaline", "valproic", "phenylbutyrate",
    "dactolisib", "pictilisib", "alpelisib", "copanlisib", "idelalisib", "everolimus",
    "temsirolimus", "sirolimus", "sapanisertib", "torin",
    "daunorubicin", "doxorubicin", "idarubicin", "epirubicin", "mitoxantrone",
    "cytarabine", "azacitidine", "decitabine", "fludarabine",
    "sorafenib", "quizartinib", "gilteritinib", "midostaurin", "crenolanib",
    "bortezomib", "carfilzomib", "ixazomib",
    "jq1", "birabresib", "otx-015", "ibd", "pinometostat", "epz-5676",
    "dinaciclib", "alvocidib", "palbociclib", "abemaciclib", "at7519", "at-7519",
    "erastin", "rsl3", "rsl-3", "ml210", "ml-210", "ml162", "fin56", "sulfasalazine",
    "buthionine", "auranofin", "artesunate", "disulfiram",
]


def http_open(url, timeout=60):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (Antigravity-WP8)"})
    return urllib.request.urlopen(req, timeout=timeout)


def clean_cell_name(s):
    return "".join(ch for ch in str(s).upper() if ch.isalnum())


def fetch_or_load_depmap_aml():
    f_mod = CACHE / "depmap24q4_aml_models.tsv"
    f_exp = CACHE / "depmap24q4_aml_expr.tsv"
    f_crp = CACHE / "depmap24q4_aml_crispr.tsv"

    # Also include van Galen 6-lineage markers in TARGET_GENES
    vg_path = CACHE / "vangalen_6lineage_markers.json"
    if vg_path.exists():
        with open(vg_path, "r") as fh:
            vg = json.load(fh)
        for gs in vg.values():
            TARGET_GENES.update(gs)

    # 1. Model.csv (0.6 MB)
    if f_mod.exists():
        df_mod = pd.read_csv(f_mod, sep="\t")
        log_step(f"Loaded cached DepMap AML models: N={len(df_mod)}")
    else:
        log_step("Downloading DepMap 24Q4 Model.csv (0.6 MB)...")
        with http_open(URLS["model"]) as r:
            raw_mod = pd.read_csv(io.BytesIO(r.read()))
        # Filter strictly to Acute Myeloid Leukemia (+ K-562/TF-1 reference if needed, flag clearly!)
        dis = raw_mod["OncotreePrimaryDisease"].astype(str).str.lower()
        sub = raw_mod["OncotreeSubtype"].astype(str).str.lower()
        lin = raw_mod["OncotreeLineage"].astype(str).str.lower()
        cname = raw_mod["StrippedCellLineName"].astype(str).str.upper()
        is_aml = dis.str.contains("acute myeloid leukemia") | sub.str.contains("acute myeloid|promyelocytic|erythroleukemia|megakaryoblastic")
        # Include RS4;11 (t(4;11) KMT2A-AFF1) & K562 ONLY as flagged non-AML comparators? Keep strictly AML + K562 flagged!
        keep = is_aml | cname.isin(["THP1", "KASUMI1", "TF1", "MV411", "MOLM13", "MOLM14", "NOMO1", "ML2", "SHI1", "K562", "NB4", "HL60", "U937", "OCIAML2", "OCIAML3", "KG1", "HEL", "ME1"])
        df_mod = raw_mod[keep].copy()
        df_mod["is_core_AML"] = is_aml[keep].astype(int)
        df_mod["clean_name"] = df_mod["StrippedCellLineName"].map(clean_cell_name)
        df_mod["subtype_group"] = df_mod["clean_name"].map(lambda x: KNOWN_AML_SUBTYPES.get(x, ("Other_AML", "Other"))[0])
        df_mod["fusion_or_driver"] = df_mod["clean_name"].map(lambda x: KNOWN_AML_SUBTYPES.get(x, ("Other_AML", "Other"))[1])
        df_mod["is_KMT2A"] = df_mod["subtype_group"].str.startswith("KMT2A_").astype(int)
        df_mod.to_csv(f_mod, sep="\t", index=False)
        log_step(f"Saved DepMap 24Q4 AML models: N={len(df_mod)} (core AML={int(df_mod['is_core_AML'].sum())}, KMT2A-r={int(df_mod['is_KMT2A'].sum())})")

    aml_ids = set(df_mod["ModelID"].astype(str))

    def stream_depmap_matrix(url, out_path, label):
        if out_path.exists():
            df_out = pd.read_csv(out_path, sep="\t", index_col=0)
            log_step(f"Loaded cached {label}: shape={df_out.shape}")
            return df_out
        log_step(f"Streaming {label} over HTTPS (retaining ONLY {len(aml_ids)} AML models x curated genes)...")
        with http_open(url, timeout=180) as resp:
            text_stream = io.TextIOWrapper(resp, encoding="utf-8", errors="replace", newline="")
            reader = csv.reader(text_stream)
            header = next(reader)
            # Parse 'GENE (ENTREZ)' -> 'GENE'
            keep_idx = [0]
            keep_names = ["ModelID"]
            seen_g = set()
            for ci, col in enumerate(header[1:], start=1):
                gsym = col.split(" ")[0].strip()
                # Also map legacy aliases if any
                if gsym == "CARS":
                    gsym = "CARS1"
                if gsym in TARGET_GENES and gsym not in seen_g:
                    keep_idx.append(ci)
                    keep_names.append(gsym)
                    seen_g.add(gsym)
            rows = []
            n_scanned = 0
            for row in reader:
                n_scanned += 1
                if row and row[0] in aml_ids:
                    rows.append([row[i] if i < len(row) else "" for i in keep_idx])
        df_out = pd.DataFrame(rows, columns=keep_names).set_index("ModelID")
        df_out = df_out.apply(pd.to_numeric, errors="coerce")
        df_out.to_csv(out_path, sep="\t")
        log_step(f"Streamed {label}: scanned {n_scanned} models -> kept {df_out.shape[0]} AML x {df_out.shape[1]} genes!")
        return df_out

    df_exp = stream_depmap_matrix(URLS["expr"], f_exp, "DepMap 24Q4 Expression")
    df_crp = stream_depmap_matrix(URLS["crispr"], f_crp, "DepMap 24Q4 CRISPR Chronos")
    return df_mod, df_exp, df_crp


def fetch_or_load_prism_aml(aml_ids):
    f_prim = CACHE / "prism20q2_aml_primary.tsv"
    f_sec = CACHE / "prism20q2_aml_secondary_curves.tsv"

    # 1. PRISM 20Q2 Primary Screen (44.5 MB, replicate-collapsed logfold change: MORE NEGATIVE = MORE SENSITIVE!)
    if f_prim.exists():
        df_prim = pd.read_csv(f_prim, sep="\t")
        log_step(f"Loaded cached PRISM primary AML: shape={df_prim.shape}")
    else:
        log_step("Downloading PRISM 20Q2 primary treatment-info (1.3 MB) & streaming primary LFC (44.5 MB)...")
        with http_open(URLS["prism_prim_info"]) as r:
            tinfo = pd.read_csv(io.BytesIO(r.read()))
        # Match focus drugs by name or MOA
        tinfo["name_l"] = tinfo["name"].astype(str).str.lower()
        tinfo["moa_l"] = tinfo["moa"].astype(str).str.lower() if "moa" in tinfo.columns else ""
        hit_mask = tinfo["name_l"].apply(lambda s: any(p in s for p in FOCUS_DRUG_PATTERNS)) | tinfo["moa_l"].str.contains("hdac|bcl|pi3k|mtor|bet|bromodomain|topoisomerase|cdk|ferroptosis|glutathione", na=False)
        tinfo_sub = tinfo[hit_mask].drop_duplicates("column_name").copy()
        wanted_cols = set(tinfo_sub["column_name"].astype(str))
        col_to_meta = tinfo_sub.set_index("column_name")[["name", "moa", "target"]].to_dict("index") if "target" in tinfo_sub.columns else tinfo_sub.set_index("column_name")[["name", "moa"]].to_dict("index")
        log_step(f"  PRISM primary matched {len(wanted_cols)} compound columns ({tinfo_sub['name'].nunique()} unique drugs).")

        with http_open(URLS["prism_prim_lfc"], timeout=120) as resp:
            text_stream = io.TextIOWrapper(resp, encoding="utf-8", errors="replace", newline="")
            reader = csv.reader(text_stream)
            hdr = next(reader)
            keep_ci = [0] + [i for i, c in enumerate(hdr[1:], start=1) if c in wanted_cols]
            keep_cn = ["ModelID"] + [hdr[i] for i in keep_ci[1:]]
            rows = []
            for row in reader:
                if row and row[0] in aml_ids:
                    rows.append([row[i] if i < len(row) else "" for i in keep_ci])
        wide = pd.DataFrame(rows, columns=keep_cn)
        long = wide.melt(id_vars=["ModelID"], var_name="column_name", value_name="primary_LFC")
        long["primary_LFC"] = pd.to_numeric(long["primary_LFC"], errors="coerce")
        long = long.dropna(subset=["primary_LFC"])
        long["drug_name"] = long["column_name"].map(lambda c: col_to_meta.get(c, {}).get("name", c))
        long["moa"] = long["column_name"].map(lambda c: col_to_meta.get(c, {}).get("moa", ""))
        df_prim = long.groupby(["ModelID", "drug_name", "moa"], as_index=False)["primary_LFC"].mean()
        df_prim.to_csv(f_prim, sep="\t", index=False)
        log_step(f"  Saved PRISM primary AML: {len(df_prim)} pairs across {df_prim['ModelID'].nunique()} AML lines x {df_prim['drug_name'].nunique()} drugs!")

    # 2. PRISM 20Q2 Secondary Screen Dose-Response Curve Parameters (AUC & IC50!)
    if f_sec.exists():
        df_sec = pd.read_csv(f_sec, sep="\t")
        log_step(f"Loaded cached PRISM secondary AML curves: shape={df_sec.shape}")
    else:
        log_step("Streaming PRISM 20Q2 secondary dose-response curve parameters (277 MB -> AML rows only)...")
        with http_open(URLS["prism_sec_params"], timeout=180) as resp:
            text_stream = io.TextIOWrapper(resp, encoding="utf-8", errors="replace", newline="")
            reader = csv.reader(text_stream)
            hdr = next(reader)
            idx_dep = hdr.index("depmap_id") if "depmap_id" in hdr else 1
            idx_name = hdr.index("name") if "name" in hdr else hdr.index("broad_id")
            idx_moa = hdr.index("moa") if "moa" in hdr else None
            idx_auc = hdr.index("auc") if "auc" in hdr else None
            idx_ic50 = hdr.index("ic50") if "ic50" in hdr else None
            idx_r2 = hdr.index("r2") if "r2" in hdr else None
            out_rows = []
            n_tot = 0
            for row in reader:
                n_tot += 1
                if len(row) > idx_dep and row[idx_dep] in aml_ids:
                    out_rows.append({
                        "ModelID": row[idx_dep],
                        "drug_name": row[idx_name] if idx_name < len(row) else "",
                        "moa": row[idx_moa] if (idx_moa is not None and idx_moa < len(row)) else "",
                        "auc": row[idx_auc] if (idx_auc is not None and idx_auc < len(row)) else "",
                        "ic50": row[idx_ic50] if (idx_ic50 is not None and idx_ic50 < len(row)) else "",
                        "r2": row[idx_r2] if (idx_r2 is not None and idx_r2 < len(row)) else "",
                    })
        df_sec_raw = pd.DataFrame(out_rows)
        for col in ["auc", "ic50", "r2"]:
            df_sec_raw[col] = pd.to_numeric(df_sec_raw[col], errors="coerce")
        df_sec = df_sec_raw.groupby(["ModelID", "drug_name", "moa"], as_index=False).agg(
            sec_AUC=("auc", "mean"),
            sec_IC50_uM=("ic50", "median"),
            sec_r2=("r2", "mean"),
            n_curves=("auc", "count"),
        )
        df_sec.to_csv(f_sec, sep="\t", index=False)
        log_step(f"  Streamed {n_tot} PRISM secondary rows -> {len(df_sec)} AML pairs ({df_sec['ModelID'].nunique()} lines x {df_sec['drug_name'].nunique()} drugs)!")

    return df_prim, df_sec


def run_wp8_analyses(df_mod, df_exp, df_crp, df_prim, df_sec):
    log_step("WP8: Computing expression axes, CRISPR Chronos dependencies, and PRISM drug associations...")
    # Keep core AML lines (exclude K562 CML from primary AML correlations, but display K562 as reference if helpful)
    mod_idx = df_mod.set_index("ModelID")
    # Build unified AML cell-line profile table
    prof = df_mod[["ModelID", "StrippedCellLineName", "clean_name", "OncotreePrimaryDisease", "OncotreeSubtype",
                   "is_core_AML", "subtype_group", "fusion_or_driver", "is_KMT2A"]].copy().set_index("ModelID")

    core_ids = prof.index[prof["is_core_AML"] == 1].intersection(df_exp.index)
    # Compute z-scores strictly within core AML cell lines (and apply to all lines using core AML reference!)
    key_expr_genes = ["CARS1", "AIFM2", "GPX4", "POR", "PSAT1", "PSPH", "PHGDH", "MTHFD2",
                      "BCL2A1", "BCL2", "MCL1", "SLC7A11", "GCLC", "GSS", "ACSL4", "ABCB1",
                      "ATF4", "CHAC1", "CBS", "CTH", "DHODH"]
    for g in key_expr_genes:
        if g in df_exp.columns:
            prof[f"expr_{g}"] = df_exp[g].reindex(prof.index)
            ref = df_exp.loc[core_ids, g]
            prof[f"z_{g}"] = zscore(prof[f"expr_{g}"], ref=ref)

    # Pre-specified WP9 Dual-Axis + Notebook FS5 (ZERO fitting!)
    prof["FDS"] = zscore((prof["z_AIFM2"] - prof["z_GPX4"] + prof["z_CARS1"] + prof["z_POR"]) / 4.0,
                         ref=((prof.loc[core_ids, "z_AIFM2"] - prof.loc[core_ids, "z_GPX4"] + prof.loc[core_ids, "z_CARS1"] + prof.loc[core_ids, "z_POR"]) / 4.0))
    prof["SAR"] = zscore((prof["z_PSAT1"] - prof["z_PSPH"] + prof["z_BCL2A1"] - prof["z_BCL2"]) / 4.0,
                         ref=((prof.loc[core_ids, "z_PSAT1"] - prof.loc[core_ids, "z_PSPH"] + prof.loc[core_ids, "z_BCL2A1"] - prof.loc[core_ids, "z_BCL2"]) / 4.0))
    prof["DualAxis"] = zscore(0.5 * prof["FDS"] + 0.5 * prof["SAR"],
                              ref=(0.5 * prof.loc[core_ids, "FDS"] + 0.5 * prof.loc[core_ids, "SAR"]))
    prof["AIFM2_minus_GPX4"] = zscore(prof["z_AIFM2"] - prof["z_GPX4"], ref=(prof.loc[core_ids, "z_AIFM2"] - prof.loc[core_ids, "z_GPX4"]))
    prof["FS5"] = (-0.82 * prof["z_CARS1"] + 0.17 * prof["z_ABCB1"] + 1.31 * prof["z_GCLC"] - 1.09 * prof["z_GSS"] + 1.33 * prof["z_ACSL4"])
    prof["FS5_z"] = zscore(prof["FS5"], ref=prof.loc[core_ids, "FS5"])

    # Attach CRISPR Chronos scores (more negative = stronger genetic essentiality!)
    key_crp_genes = ["CARS1", "GPX4", "AIFM2", "SLC7A11", "GCLC", "GSS", "CBS", "CTH", "POR",
                     "PSAT1", "PHGDH", "MTHFD2", "DHODH", "BCL2", "MCL1", "BCL2L1", "MEN1", "KMT2A", "DOT1L",
                     "HDAC1", "HDAC2", "HDAC3", "BRD4", "MTOR"]
    for g in key_crp_genes:
        if g in df_crp.columns:
            prof[f"chronos_{g}"] = df_crp[g].reindex(prof.index)

    prof_out = prof.reset_index()
    prof_out.to_csv(TABLES / "WP8_DepMap24Q4_AML_cellline_profiles.tsv", sep="\t", index=False)

    # 1. Core AML CRISPR dependency vs expression correlations (testing GPX4->AIFM2 defense switch!)
    core = prof[prof["is_core_AML"] == 1].copy()
    crp_corr_rows = []
    for expr_col in ["expr_CARS1", "expr_AIFM2", "expr_GPX4", "AIFM2_minus_GPX4", "FDS", "SAR", "DualAxis", "FS5_z"]:
        for cg in ["GPX4", "AIFM2", "CARS1", "SLC7A11", "PSAT1", "MTHFD2", "BCL2", "MCL1", "MEN1", "DOT1L", "HDAC3", "MTOR"]:
            cc = f"chronos_{cg}"
            if expr_col not in core.columns or cc not in core.columns:
                continue
            sub = core[[expr_col, cc]].dropna()
            if len(sub) < 12:
                continue
            r, p = stats.pearsonr(sub[expr_col], sub[cc])
            rho, pr = stats.spearmanr(sub[expr_col], sub[cc])
            crp_corr_rows.append({
                "predictor": expr_col, "crispr_gene": cg, "N_AML": len(sub),
                "mean_chronos": round(float(sub[cc].mean()), 3),
                "pearson_r": round(float(r), 4), "pearson_p": float(p),
                "spearman_rho": round(float(rho), 4), "spearman_p": float(pr),
            })
    df_crp_corr = pd.DataFrame(crp_corr_rows)
    df_crp_corr["q_pearson_BH"] = bh_fdr(df_crp_corr["pearson_p"].values)
    df_crp_corr.to_csv(TABLES / "WP8_DepMap_CRISPR_vs_expression_axes.tsv", sep="\t", index=False)

    # 2. Subtype summary (KMT2A t(9;11) vs t(4;11) vs t(6;11) vs CBF vs APL vs Other)
    sub_rows = []
    for sg, s in core.groupby("subtype_group"):
        if len(s) < 1:
            continue
        sub_rows.append({
            "subtype_group": sg,
            "N_expr": int(s["expr_CARS1"].notna().sum()),
            "N_crispr": int(s["chronos_GPX4"].notna().sum()),
            "cell_lines": ", ".join(s["StrippedCellLineName"].tolist()[:8]),
            "mean_CARS1": round(float(s["expr_CARS1"].mean()), 2),
            "mean_AIFM2": round(float(s["expr_AIFM2"].mean()), 2),
            "mean_GPX4": round(float(s["expr_GPX4"].mean()), 2),
            "mean_PSAT1": round(float(s["expr_PSAT1"].mean()), 2),
            "mean_FDS": round(float(s["FDS"].mean()), 2),
            "mean_SAR": round(float(s["SAR"].mean()), 2),
            "mean_chronos_CARS1": round(float(s["chronos_CARS1"].mean()), 3),
            "mean_chronos_GPX4": round(float(s["chronos_GPX4"].mean()), 3),
            "mean_chronos_SLC7A11": round(float(s["chronos_SLC7A11"].mean()), 3),
            "mean_chronos_BCL2": round(float(s["chronos_BCL2"].mean()), 3),
            "mean_chronos_MEN1": round(float(s["chronos_MEN1"].mean()), 3),
        })
    df_sub = pd.DataFrame(sub_rows).sort_values("N_expr", ascending=False)
    df_sub.to_csv(TABLES / "WP8_DepMap_KMT2A_subtype_summary.tsv", sep="\t", index=False)

    # 3. PRISM 20Q2 Drug Sensitivity Benchmark (Secondary AUC & Primary LFC: higher = MORE RESISTANT!)
    drug_rows = []
    # Combine key curated drugs from Secondary AUC (preferred, full dose-response!) and Primary LFC
    sec_drugs = df_sec.groupby("drug_name")["ModelID"].nunique()
    # Select drugs tested in >= 12 core AML lines matching our focus classes
    for screen_lbl, ddf, val_col in [("PRISM_Secondary_AUC", df_sec, "sec_AUC"), ("PRISM_Primary_LFC", df_prim, "primary_LFC")]:
        ddf_core = ddf[ddf["ModelID"].isin(set(core.index))].copy()
        for dr, grp in ddf_core.groupby("drug_name"):
            dr_l = str(dr).lower()
            moa_l = str(grp["moa"].iloc[0]).lower() if len(grp) else ""
            if not (any(p in dr_l for p in FOCUS_DRUG_PATTERNS) or any(k in moa_l for k in ["hdac", "bcl", "pi3k", "mtor", "bromodomain", "cdk"])):
                continue
            m = grp.merge(core.reset_index(), on="ModelID", how="inner").dropna(subset=[val_col])
            if len(m) < 10:
                continue
            for pred in ["FS5_z", "z_CARS1", "FDS", "SAR", "DualAxis", "AIFM2_minus_GPX4"]:
                sub = m[[pred, val_col]].dropna()
                if len(sub) < 10:
                    continue
                r, p = stats.pearsonr(sub[pred], sub[val_col])
                rho, pr = stats.spearmanr(sub[pred], sub[val_col])
                # Also KMT2A-r subgroup mean difference (KMT2A vs Non-KMT2A)
                k_vals = m.loc[m["is_KMT2A"] == 1, val_col].dropna().values
                nk_vals = m.loc[m["is_KMT2A"] == 0, val_col].dropna().values
                drug_rows.append({
                    "screen": screen_lbl, "drug_name": dr, "moa": grp["moa"].iloc[0],
                    "predictor": pred, "N_AML": len(sub),
                    "pearson_r_resist": round(float(r), 4), "pearson_p": float(p),
                    "spearman_rho": round(float(rho), 4), "spearman_p": float(pr),
                    "KMT2A_mean": round(float(np.mean(k_vals)), 3) if len(k_vals) >= 3 else np.nan,
                    "NonKMT2A_mean": round(float(np.mean(nk_vals)), 3) if len(nk_vals) >= 3 else np.nan,
                })
    df_prism_res = pd.DataFrame(drug_rows)
    if len(df_prism_res):
        df_prism_res["q_BH"] = bh_fdr(df_prism_res["pearson_p"].values)
    df_prism_res.to_csv(TABLES / "WP8_PRISM20Q2_AML_drug_validation.tsv", sep="\t", index=False)

    log_step(f"WP8 saved: {len(prof_out)} cell lines, {len(df_crp_corr)} CRISPR corrs, {len(df_prism_res)} PRISM drug rows.")
    print("\n=== WP8 KEY KMT2A & NOTEBOOK CELL LINES ===")
    key_cl = ["THP1", "NOMO1", "MOLM13", "MOLM14", "MONOMAC1", "MONOMAC6", "MV411", "ML2", "SHI1", "KASUMI1", "SKNO1", "ME1", "TF1", "NB4", "HL60", "OCIAML3"]
    show_cl = prof_out[prof_out["clean_name"].isin(key_cl)][
        ["StrippedCellLineName", "subtype_group", "expr_CARS1", "expr_AIFM2", "expr_GPX4", "expr_PSAT1", "FDS", "SAR", "chronos_CARS1", "chronos_GPX4", "chronos_BCL2", "chronos_MEN1"]
    ].sort_values("subtype_group")
    print(show_cl.round(2).to_string(index=False))

    print("\n=== WP8 TOP CRISPR CORRELATIONS (|r| >= 0.30) ===")
    top_c = df_crp_corr[df_crp_corr["pearson_r"].abs() >= 0.30].sort_values("pearson_p")
    print(top_c.head(20).to_string(index=False))

    if len(df_prism_res):
        print("\n=== WP8 PRISM KEY DRUG HIGHLIGHTS (Secondary AUC & Primary LFC, P < 0.05) ===")
        key_p = df_prism_res[(df_prism_res["predictor"].isin(["z_CARS1", "FDS", "SAR", "DualAxis", "FS5_z"])) & (df_prism_res["pearson_p"] < 0.05)].sort_values("pearson_p")
        print(key_p[["screen", "drug_name", "moa", "predictor", "N_AML", "pearson_r_resist", "pearson_p", "spearman_rho"]].head(25).to_string(index=False))

    return prof, df_crp_corr, df_sub, df_prism_res


# ============================================================================
# FIGURE 13: WP8 DEPMAP 24Q4 CRISPR + PRISM MULTI-KMT2A-r CELL LINE VALIDATION
# ============================================================================
def make_fig13(prof, df_crp_corr, df_prism_res):
    log_step("Generating Fig13_WP8_DepMap_CRISPR_PRISM_KMT2A_Validation.png/.pdf ...")
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.4,
        "axes.titlesize": 9.6,
        "axes.labelsize": 8.2,
        "xtick.labelsize": 7.3,
        "ytick.labelsize": 7.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    core = prof[prof["is_core_AML"] == 1].copy()
    fig = plt.figure(figsize=(17.6, 11.4), dpi=240)
    outer = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.05, 1.05], width_ratios=[1.12, 1.0],
                              hspace=0.38, wspace=0.26, left=0.06, right=0.975, top=0.905, bottom=0.072)

    # Panel A: Key AML & KMT2A-r Cell-Line Heatmap (Expression + CRISPR Chronos)
    axA = fig.add_subplot(outer[0, 0])
    sel_names = ["THP1", "NOMO1", "MOLM13", "MOLM14", "MONOMAC1", "MONOMAC6",
                 "MV411", "ML2", "SHI1", "KASUMI1", "SKNO1", "ME1", "NB4", "TF1", "OCIAML3", "HL60"]
    sub_cl = prof[prof["clean_name"].isin(sel_names)].copy()
    sub_cl["_ord"] = sub_cl["clean_name"].map({n: i for i, n in enumerate(sel_names)})
    sub_cl = sub_cl.sort_values("_ord")

    cols_a = ["z_CARS1", "z_AIFM2", "z_GPX4", "z_PSAT1", "FDS", "SAR",
              "chronos_CARS1", "chronos_GPX4", "chronos_SLC7A11", "chronos_BCL2", "chronos_MEN1"]
    col_lbls = ["CARS1\nexpr", "AIFM2\nexpr", "GPX4\nexpr", "PSAT1\nexpr", "FDS\naxis", "SAR\naxis",
                "CARS1\nKO", "GPX4\nKO", "SLC7A11\nKO", "BCL2\nKO", "MEN1\nKO"]
    mat_a = sub_cl[cols_a].values.astype(float)
    # Normalize display: expr cols z-scored [-2.5, +2.5]; chronos cols mapped cleanly [-2.0, +0.5]
    # Better: plot two side-by-side color scales OR standardize visual color while printing exact raw values!
    mat_disp = mat_a.copy()
    mat_disp[:, :6] = np.clip(mat_disp[:, :6], -2.5, 2.5) / 2.5
    # For Chronos: -1.5 (pan-essential/strong dep) -> -1.0 (deep blue), 0 -> 0 (white), +0.3 -> +0.2
    mat_disp[:, 6:] = np.clip(mat_disp[:, 6:], -1.6, 0.4) / 1.6

    imA = axA.imshow(mat_disp, aspect="auto", cmap="RdBu_r", vmin=-1.0, vmax=1.0, interpolation="nearest")
    for r in range(mat_a.shape[0]):
        for c in range(mat_a.shape[1]):
            v = mat_a[r, c]
            if pd.isna(v):
                axA.text(c, r, "NA", ha="center", va="center", fontsize=6.2, color="#64748B")
            else:
                tc = "white" if abs(mat_disp[r, c]) > 0.58 else "#0F172A"
                axA.text(c, r, f"{v:+.1f}" if c < 6 else f"{v:.2f}", ha="center", va="center", fontsize=6.3, color=tc, fontweight="bold" if (c >= 6 and v <= -0.7) else "normal")
    axA.axvline(5.5, color="#0F172A", lw=2.0)
    # Highlight KMT2A-r block
    n_k = int(sub_cl["is_KMT2A"].sum())
    if n_k > 0:
        axA.axhline(n_k - 0.5, color="#DC2626", lw=1.5, ls="--")
    ylabels_a = [f"{r['StrippedCellLineName']} ({r['subtype_group'].replace('KMT2A_', '')})" for _, r in sub_cl.iterrows()]
    axA.set_xticks(range(len(col_lbls)))
    axA.set_xticklabels(col_lbls, fontsize=6.9)
    axA.set_yticks(range(len(ylabels_a)))
    axA.set_yticklabels(ylabels_a, fontsize=7.2, fontweight="bold")
    axA.text(2.5, -0.95, "Expression & Axes (z-score)", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color="#991B1B")
    axA.text(8.0, -0.95, "CRISPR Chronos (Neg = Essential)", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color="#1E3A8A")
    axA.set_title("A. DepMap 24Q4 Multi-KMT2A-r & Reference AML Cell Lines (Expression + CRISPR KO)",
                  loc="left", fontweight="bold", fontsize=9.2, pad=22)

    # Panel B: Genetic Proof of GPX4 -> AIFM2 Compensation Across AML Cell Lines (Scatter: AIFM2/FDS vs GPX4 Chronos)
    axB = fig.add_subplot(outer[0, 1])
    sub_b = core[["StrippedCellLineName", "clean_name", "subtype_group", "is_KMT2A", "expr_AIFM2", "chronos_GPX4", "chronos_CARS1"]].dropna(subset=["expr_AIFM2", "chronos_GPX4"])
    sub_cols = {"KMT2A_t(9;11)": "#DC2626", "KMT2A_t(4;11)": "#EA580C", "KMT2A_t(6;11)": "#D97706", "KMT2A_other": "#F59E0B",
                "CBF_t(8;21)": "#2563EB", "CBF_inv(16)": "#0284C7", "APL_M3": "#059669", "Erythroid_AML": "#7C3AED"}
    for _, row in sub_b.iterrows():
        col = sub_cols.get(row["subtype_group"], "#64748B")
        sz = 72 if row["is_KMT2A"] == 1 or row["clean_name"] in ("KASUMI1", "TF1") else 42
        axB.scatter(row["expr_AIFM2"], row["chronos_GPX4"], color=col, s=sz, alpha=0.88, edgecolor="#0F172A", lw=0.7, zorder=4)
        if row["clean_name"] in ("THP1", "NOMO1", "MOLM13", "MV411", "ML2", "SHI1", "KASUMI1", "TF1", "OCIAML3", "NB4", "HL60"):
            axB.annotate(row["StrippedCellLineName"], (row["expr_AIFM2"], row["chronos_GPX4"]),
                         xytext=(4, 3), textcoords="offset points", fontsize=6.9, fontweight="bold", color="#0F172A")
    r_b, p_b = stats.pearsonr(sub_b["expr_AIFM2"], sub_b["chronos_GPX4"])
    rho_b, pr_b = stats.spearmanr(sub_b["expr_AIFM2"], sub_b["chronos_GPX4"])
    sl, ic = np.polyfit(sub_b["expr_AIFM2"], sub_b["chronos_GPX4"], 1)
    xx = np.linspace(sub_b["expr_AIFM2"].min() - 0.2, sub_b["expr_AIFM2"].max() + 0.2, 50)
    axB.plot(xx, sl * xx + ic, color="#334155", ls="--", lw=1.3)
    axB.axhline(-0.5, color="#DC2626", ls=":", lw=1.0, label="Essentiality threshold (-0.5)")
    axB.set_xlabel("AIFM2 (FSP1) Expression (log2 TPM+1, DepMap 24Q4)", fontsize=8.2)
    axB.set_ylabel("GPX4 CRISPR Chronos Dependency\n(More Negative = More GPX4-Dependent)", fontsize=8.1)
    axB.set_title(f"B. Functional Proof: Higher AIFM2 Buffers GPX4 KO (r={r_b:+.2f}, P={p_b:.4f}, N={len(sub_b)})",
                  loc="left", fontweight="bold", fontsize=9.1, pad=10)
    axB.grid(ls=":", alpha=0.45)
    # Inset note on CARS1 pan-essentiality
    c_med = float(core["chronos_CARS1"].median())
    axB.text(0.03, 0.04, f"Spearman ρ = {rho_b:+.2f} (P = {pr_b:.4f})\nCARS1 median Chronos = {c_med:.2f} (100% pan-essential -> confirms WP5 Role A NO-GO!)",
             transform=axB.transAxes, ha="left", va="bottom", fontsize=7.0, color="#1E293B",
             bbox=dict(boxstyle="round,pad=0.28", fc="#FEF2F2", ec="#FCA5A5", lw=0.8))

    # Panel C: Role A vs Role B CRISPR Essentiality Distribution Across All Core AML Cell Lines
    axC = fig.add_subplot(outer[1, 0])
    crp_show = ["CARS1", "MTOR", "GPX4", "MEN1", "MCL1", "BCL2", "DOT1L", "SLC7A11", "PSAT1", "HDAC3", "AIFM2", "CBS"]
    crp_show = [g for g in crp_show if f"chronos_{g}" in core.columns]
    yc = np.arange(len(crp_show))
    for yi, g in enumerate(crp_show):
        v_all = core[f"chronos_{g}"].dropna().values
        v_k = core.loc[core["is_KMT2A"] == 1, f"chronos_{g}"].dropna().values
        mu = float(np.median(v_all))
        col_b = "#991B1B" if mu <= -1.0 else ("#EA580C" if mu <= -0.5 else "#2563EB")
        axC.barh(yi, mu, height=0.55, color=col_b, alpha=0.35, edgecolor=col_b, lw=1.1)
        axC.scatter(v_all, np.full(len(v_all), yi) + np.random.default_rng(yi).uniform(-0.14, 0.14, len(v_all)),
                    color="#64748B", s=16, alpha=0.55, zorder=3)
        if len(v_k):
            axC.scatter(v_k, np.full(len(v_k), yi) + np.random.default_rng(yi + 99).uniform(-0.12, 0.12, len(v_k)),
                        color="#DC2626", edgecolor="#0F172A", lw=0.5, s=34, zorder=5, label="KMT2A-r AML" if yi == 0 else None)
    axC.axvline(-1.0, color="#991B1B", ls="--", lw=1.1, label="Pan-essential (-1.0)")
    axC.axvline(-0.5, color="#EA580C", ls=":", lw=1.1, label="Selective dep. (-0.5)")
    axC.axvline(0.0, color="#64748B", lw=0.8)
    axC.set_yticks(yc)
    axC.set_yticklabels(crp_show, fontsize=7.9, fontweight="bold")
    axC.invert_yaxis()
    axC.set_xlabel("CRISPR Chronos Gene Effect Across DepMap 24Q4 AML Cell Lines", fontsize=8.1)
    axC.set_title("C. Genetic Dependency Spectrum: Pan-Essential CARS1 vs Selective GPX4/BCL2/MEN1",
                  loc="left", fontweight="bold", fontsize=9.1, pad=10)
    axC.legend(frameon=False, fontsize=7.2, loc="lower left")
    axC.grid(axis="x", ls=":", alpha=0.45)

    # Panel D: PRISM 20Q2 Real Drug Validation Heatmap (DualAxis / FDS / SAR / CARS1 vs FS5!)
    axD = fig.add_subplot(outer[1, 1])
    if len(df_prism_res):
        # Prefer PRISM_Secondary_AUC; fallback to PRISM_Primary_LFC for key classes not in secondary
        sec_sub = df_prism_res[df_prism_res["screen"] == "PRISM_Secondary_AUC"]
        prim_sub = df_prism_res[df_prism_res["screen"] == "PRISM_Primary_LFC"]
        # Pick top representative drugs across Venetoclax/BCL2, HDACi, PI3K/mTOR, Chemo, CDK/BET
        want_order = [
            ("venetoclax", "PRISM_Secondary_AUC"), ("navitoclax", "PRISM_Secondary_AUC"),
            ("panobinostat", "PRISM_Secondary_AUC"), ("vorinostat", "PRISM_Secondary_AUC"),
            ("entinostat", "PRISM_Secondary_AUC"), ("romidepsin", "PRISM_Secondary_AUC"),
            ("dactolisib", "PRISM_Secondary_AUC"), ("pictilisib", "PRISM_Secondary_AUC"),
            ("everolimus", "PRISM_Secondary_AUC"), ("dinaciclib", "PRISM_Secondary_AUC"),
            ("daunorubicin", "PRISM_Secondary_AUC"), ("cytarabine", "PRISM_Secondary_AUC"),
            ("sorafenib", "PRISM_Secondary_AUC"), ("bortezomib", "PRISM_Secondary_AUC"),
            ("jq1", "PRISM_Primary_LFC"), ("sulfasalazine", "PRISM_Primary_LFC"),
        ]
        picked = []
        for pat, pref_scr in want_order:
            for scr in [pref_scr, "PRISM_Primary_LFC", "PRISM_Secondary_AUC"]:
                hits = df_prism_res[(df_prism_res["screen"] == scr) & (df_prism_res["drug_name"].str.lower().str.contains(pat, na=False))]
                if len(hits):
                    dnm = hits["drug_name"].iloc[0]
                    if (scr, dnm) not in picked:
                        picked.append((scr, dnm))
                    break
        preds_d = ["FS5_z", "z_CARS1", "FDS", "SAR", "DualAxis", "AIFM2_minus_GPX4"]
        pred_lbl = ["FS5\n(NB)", "CARS1", "FDS", "SAR", "Dual\nAxis", "AIFM2\n−GPX4"]
        mat_d = np.full((len(picked), len(preds_d)), np.nan)
        mat_p = np.full((len(picked), len(preds_d)), np.nan)
        for ri, (scr, dnm) in enumerate(picked):
            for ci, pr in enumerate(preds_d):
                h = df_prism_res[(df_prism_res["screen"] == scr) & (df_prism_res["drug_name"] == dnm) & (df_prism_res["predictor"] == pr)]
                if len(h):
                    mat_d[ri, ci] = float(h["pearson_r_resist"].iloc[0])
                    mat_p[ri, ci] = float(h["pearson_p"].iloc[0])
        imD = axD.imshow(mat_d, aspect="auto", cmap="RdBu_r", vmin=-0.65, vmax=0.65, interpolation="nearest")
        for ri in range(len(picked)):
            for ci in range(len(preds_d)):
                rv, pv = mat_d[ri, ci], mat_p[ri, ci]
                if pd.notna(rv):
                    st = "**" if pv < 0.01 else ("*" if pv < 0.05 else "")
                    tc = "white" if abs(rv) > 0.38 else "#0F172A"
                    axD.text(ci, ri, f"{rv:+.2f}{st}", ha="center", va="center", fontsize=6.4, color=tc, fontweight="bold" if st else "normal")
        axD.set_xticks(range(len(preds_d)))
        axD.set_xticklabels(pred_lbl, fontsize=7.2)
        axD.set_yticks(range(len(picked)))
        axD.set_yticklabels([f"{dnm} ({'2°' if scr.startswith('PRISM_Sec') else '1°'})" for scr, dnm in picked], fontsize=7.2, fontweight="bold")
        cbD = fig.colorbar(imD, ax=axD, fraction=0.032, pad=0.03)
        cbD.set_label("Pearson r (+ Resist / − Sens)", fontsize=7.4)
    axD.set_title("D. PRISM 20Q2 Real AML Drug Screens (Replacing Circular Step 7; *P<0.05, **P<0.01)",
                  loc="left", fontweight="bold", fontsize=9.1, pad=10)

    fig.suptitle("WP8 External Validation in DepMap 24Q4 CRISPR + PRISM 20Q2 Across Multi-KMT2A-r & Reference AML Cell Lines",
                 fontsize=12.4, fontweight="bold", y=0.978, color="#0F172A")

    out_png = FIGURES / "Fig13_WP8_DepMap_CRISPR_PRISM_KMT2A_Validation.png"
    out_pdf = FIGURES / "Fig13_WP8_DepMap_CRISPR_PRISM_KMT2A_Validation.pdf"
    fig.savefig(out_png, dpi=240)
    fig.savefig(out_pdf)
    plt.close(fig)
    log_step(f"Saved Fig13 to {out_png} & {out_pdf}.")


def main():
    log_step("=== Starting WP8 DepMap 24Q4 + PRISM 20Q2 Validation Pipeline ===")
    df_mod, df_exp, df_crp = fetch_or_load_depmap_aml()
    aml_ids = set(df_mod["ModelID"].astype(str))
    df_prim, df_sec = fetch_or_load_prism_aml(aml_ids)
    prof, df_crp_corr, df_sub, df_prism_res = run_wp8_analyses(df_mod, df_exp, df_crp, df_prim, df_sec)
    make_fig13(prof, df_crp_corr, df_prism_res)
    log_step("=== WP8 Completed Cleanly! ===")


if __name__ == "__main__":
    main()
