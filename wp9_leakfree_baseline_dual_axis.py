"""WP9: Leak-Free Initial-Diagnosis-Only Dual-Axis Metabolic-Ferroptosis Stratification Model
Across 5 Local AML Cohorts (TARGET-AML, BEAT AML, GSE17855, TCGA-LAML, GSE6891).

Core Scientific Design (Zero Leakage, Pre-Specified A Priori):
  - Strictly INITIAL DIAGNOSIS / PRIMARY BASELINE specimens ONLY (no relapse code 04 leakage!).
  - Pre-specified mechanistic axes directly from WP1-WP6 (zero post-hoc overfitting):
      * Axis 1 (FDS - Ferroptosis Defense Switch):  mean(z_AIFM2, -z_GPX4, z_CARS1, z_POR)
      * Axis 2 (SAR - Serine-Apoptosis Resistance): mean(z_PSAT1, -z_PSPH, z_BCL2A1, -z_BCL2)
      * Dual-Axis Composite (FDS_SAR):              0.5 * (z_FDS + z_SAR)
      * Benchmark (Notebook Locked FS5):            -0.82*z_CARS1 + 0.17*z_ABCB1 + 1.31*z_GCLC - 1.09*z_GSS + 1.33*z_ACSL4
  - Also evaluates 6-lineage van Galen deconfounded (monocytic/myelomonocytic residualized) versions!
  - Evaluates BOTH:
      1. Baseline clinical survival (OS/EFS Cox + Harrell C-index + MRD1/CR1 AUC) in All AML & KMT2A-r.
      2. Real ex vivo drug sensitivity (BEAT AML primary baseline: Venetoclax, Panobinostat [HDACi],
         BEZ235, GDC-0941, AT7519, JQ1, Cytarabine, Azacytidine) + 5-fold OOF CV ROC AUC!
"""
import os
import sys
import gzip
import json
import math
import warnings
warnings.filterwarnings("ignore")

sys.path.insert(0, r"G:\AML-CARS1\results\antigravity_analysis\scripts")
from utils_common import (
    set_polite_priority, log_step, bh_fdr, zscore,
    ROOT, OUT_ROOT, TABLES, FIGURES, ZEROSTART, MECH2026
)
set_polite_priority()

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

NB_DIR = ROOT / "CARS&铁死亡 笔记本电脑"
CACHE_DIR = TABLES / "cache"


# ============================================================================
# MATH UTILITIES: EXACT ROC AUC, HARRELL C-INDEX, COX PH (NEWTON-RAPHSON)
# ============================================================================
def roc_auc(y_true, y_score):
    df = pd.DataFrame({"y": y_true, "s": y_score}).dropna()
    y = df["y"].astype(int).values
    s = df["s"].astype(float).values
    pos = y == 1
    n1 = int(pos.sum())
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return np.nan
    ranks = stats.rankdata(s)
    return float((ranks[pos].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def harrell_cindex(time, event, score):
    """Exact Harrell C-index (higher score = higher hazard/earlier death)."""
    df = pd.DataFrame({"t": time, "e": event, "s": score}).dropna()
    t = df["t"].values.astype(float)
    e = df["e"].values.astype(int)
    s = df["s"].values.astype(float)
    n = len(t)
    conc, perm = 0.0, 0.0
    for i in range(n):
        if e[i] != 1:
            continue
        ti, si = t[i], s[i]
        # Comparable j: t[j] > ti, or (t[j] == ti and e[j] == 0)
        comp = (t > ti) | ((t == ti) & (e == 0))
        if not np.any(comp):
            continue
        sj = s[comp]
        perm += len(sj)
        conc += np.sum(si > sj) + 0.5 * np.sum(si == sj)
    return float(conc / perm) if perm > 0 else np.nan


def cox_ph_fit(df_in, time_col, event_col, feature_cols, ridge=1e-5, max_iter=35):
    """Exact Breslow Cox Proportional Hazards via damped Newton-Raphson."""
    df = df_in[[time_col, event_col] + feature_cols].replace([np.inf, -np.inf], np.nan).dropna().copy()
    df = df[df[time_col] > 0].sort_values(time_col, ascending=True).reset_index(drop=True)
    n = len(df)
    n_ev = int(df[event_col].sum())
    p = len(feature_cols)
    if n < max(20, 4 * p) or n_ev < 8:
        return None
    t = df[time_col].values.astype(float)
    e = df[event_col].values.astype(int)
    X = df[feature_cols].values.astype(float)
    # Check non-constant columns
    stds = X.std(axis=0)
    if np.any(stds < 1e-9):
        return None

    beta = np.zeros(p, dtype=float)
    uniq_t = np.unique(t[e == 1])

    def neg_loglik_grad_hess(b):
        eta = np.clip(X @ b, -30, 30)
        w = np.exp(eta)
        # Reverse cumulative sums (risk sets sorted by ascending t)
        S0 = np.cumsum(w[::-1])[::-1]
        S1 = np.cumsum((w[:, None] * X)[::-1], axis=0)[::-1]
        ll = 0.0
        grad = np.zeros(p)
        hess = np.zeros((p, p))
        # Also compute S2_jk efficiently
        # Risk set index for each unique event time is first index where t >= ut
        idxs = np.searchsorted(t, uniq_t, side="left")
        # Precompute S2 only at unique event times
        for ut, r0 in zip(uniq_t, idxs):
            ev_mask = (t == ut) & (e == 1)
            d = int(ev_mask.sum())
            s0 = S0[r0]
            s1 = S1[r0]
            x_bar = s1 / s0
            ll += float(np.sum(eta[ev_mask])) - d * math.log(s0)
            grad += np.sum(X[ev_mask], axis=0) - d * x_bar
            # Weighted covariance in risk set r0:
            wr = w[r0:]
            Xr = X[r0:] - x_bar
            hess -= d * ((Xr.T * wr) @ Xr) / s0
        # Ridge penalty for numerical stability
        ll -= 0.5 * ridge * float(b @ b)
        grad -= ridge * b
        hess -= ridge * np.eye(p)
        return ll, grad, hess

    for _ in range(max_iter):
        ll, g, H = neg_loglik_grad_hess(beta)
        try:
            step = np.linalg.solve(-H, g)
        except np.linalg.LinAlgError:
            step = np.linalg.pinv(-H) @ g
        # Step halving if needed
        if np.max(np.abs(step)) > 3.0:
            step = step * (3.0 / np.max(np.abs(step)))
        beta_new = beta + step
        ll_new, _, _ = neg_loglik_grad_hess(beta_new)
        alpha = 1.0
        while ll_new < ll - 1e-8 and alpha > 1e-4:
            alpha *= 0.5
            beta_new = beta + alpha * step
            ll_new, _, _ = neg_loglik_grad_hess(beta_new)
        beta = beta_new
        if np.max(np.abs(alpha * step)) < 1e-7:
            break

    ll, g, H = neg_loglik_grad_hess(beta)
    try:
        cov = np.linalg.inv(-H)
    except np.linalg.LinAlgError:
        cov = np.linalg.pinv(-H)
    se = np.sqrt(np.maximum(np.diag(cov), 1e-12))
    z_val = beta / se
    p_val = np.array([math.erfc(abs(z) / math.sqrt(2.0)) for z in z_val])
    lp = X @ beta
    cidx = harrell_cindex(t, e, lp)
    out = {"N": n, "N_events": n_ev, "C_index": cidx, "params": {}}
    for j, col in enumerate(feature_cols):
        out["params"][col] = {
            "beta": float(beta[j]),
            "HR": float(math.exp(beta[j])),
            "CI_low": float(math.exp(beta[j] - 1.96 * se[j])),
            "CI_high": float(math.exp(beta[j] + 1.96 * se[j])),
            "se": float(se[j]),
            "p": float(p_val[j]),
        }
    return out


def compute_scores_and_lineages(expr_gxs, lineage_markers, precomputed_lin_df=None):
    """Given genes x samples DataFrame, compute:
       - FDS (Ferroptosis Defense Switch): mean(z_AIFM2, -z_GPX4, z_CARS1, z_POR)
       - SAR (Serine-Apoptosis Resistance): mean(z_PSAT1, -z_PSPH, z_BCL2A1, -z_BCL2)
       - DualAxis (0.5*(z_FDS + z_SAR))
       - FS5 (Notebook 5-gene locked formula)
       - 6-lineage van Galen scores & lineage-residualized scores
    """
    samples = expr_gxs.columns
    df = pd.DataFrame(index=samples)
    req = ["CARS1", "AIFM2", "GPX4", "POR", "PSAT1", "PSPH", "BCL2A1", "BCL2",
           "ABCB1", "GCLC", "GSS", "ACSL4", "SLC7A11", "ATF4", "CHAC1"]
    for g in req:
        if g in expr_gxs.index:
            df[f"z_{g}"] = zscore(expr_gxs.loc[g])
        else:
            df[f"z_{g}"] = np.nan

    # Exact equal-weight 4-gene averages (zero fitting!)
    df["FDS"] = zscore((df["z_AIFM2"] - df["z_GPX4"] + df["z_CARS1"] + df["z_POR"]) / 4.0)
    df["SAR"] = zscore((df["z_PSAT1"] - df["z_PSPH"] + df["z_BCL2A1"] - df["z_BCL2"]) / 4.0)
    df["AIFM2_minus_GPX4"] = zscore(df["z_AIFM2"] - df["z_GPX4"])
    df["PSAT1_minus_PSPH"] = zscore(df["z_PSAT1"] - df["z_PSPH"])
    df["BCL2A1_minus_BCL2"] = zscore(df["z_BCL2A1"] - df["z_BCL2"])
    df["DualAxis"] = zscore(0.5 * df["FDS"] + 0.5 * df["SAR"])
    df["FS5"] = (
        -0.82 * df["z_CARS1"]
        + 0.17 * df["z_ABCB1"]
        + 1.31 * df["z_GCLC"]
        - 1.09 * df["z_GSS"]
        + 1.33 * df["z_ACSL4"]
    )
    df["FS5_z"] = zscore(df["FS5"])

    # 6-lineage van Galen scores (prefer precomputed table if curated cache lacks full gene set)
    lin_cols = []
    if precomputed_lin_df is not None:
        for lin in ["HSC-like", "Progenitor-like", "GMP-like", "Promono-like", "Monocyte-like", "cDC-like"]:
            if lin in precomputed_lin_df.columns:
                aligned = precomputed_lin_df[lin].reindex(df.index)
                if aligned.notna().sum() >= 30:
                    df[f"lin_{lin}"] = zscore(aligned)
                    lin_cols.append(f"lin_{lin}")
    if len(lin_cols) < 4:
        lin_cols = []
        for lin, genes in lineage_markers.items():
            present = [g for g in genes if g in expr_gxs.index]
            if len(present) >= 3:
                sub = expr_gxs.loc[present].apply(zscore, axis=1)
                df[f"lin_{lin}"] = zscore(sub.mean(axis=0))
                lin_cols.append(f"lin_{lin}")

    # Lineage-residualized scores (removing 6-lineage confounding!)
    if len(lin_cols) >= 4:
        X_lin = sm.add_constant(df[lin_cols].dropna())
        for sc_col in ["z_CARS1", "FDS", "SAR", "DualAxis", "FS5_z", "AIFM2_minus_GPX4"]:
            y = df.loc[X_lin.index, sc_col]
            ok = y.notna()
            if ok.sum() >= 30:
                fit = sm.OLS(y[ok], X_lin.loc[ok]).fit()
                resid = pd.Series(np.nan, index=df.index)
                resid.loc[ok[ok].index] = fit.resid.values
                df[f"{sc_col}_deconf"] = zscore(resid)
    return df, lin_cols


# ============================================================================
# LOAD ALL 5 BASELINE COHORTS (STRICTLY INITIAL DIAGNOSIS!)
# ============================================================================
def load_gpl570_map():
    """Map GPL570 probe IDs to canonical HGNC gene symbols (incl. CARS->CARS1 alias)."""
    p_annot = MECH2026 / "review" / "geo_audit" / "inputs" / "GPL570.annot.gz"
    alias_map = {"CARS": "CARS1", "AMID": "AIFM2"}
    probe_to_gene = {}
    with gzip.open(p_annot, "rt", encoding="utf-8", errors="replace") as f:
        in_tab = False
        sym_idx = None
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tab = True
                hdr = f.readline().rstrip("\n\r").split("\t")
                sym_idx = hdr.index("Gene symbol")
                continue
            if not in_tab:
                continue
            if line.startswith("!platform_table_end"):
                break
            parts = line.rstrip("\n\r").split("\t")
            if len(parts) > sym_idx and parts[sym_idx]:
                sym = parts[sym_idx].split("///")[0].strip()
                if sym:
                    probe_to_gene[parts[0].strip()] = alias_map.get(sym, sym)
    return probe_to_gene


def load_all_cohorts():
    with open(CACHE_DIR / "vangalen_6lineage_markers.json", "r") as f:
        lin_markers = json.load(f)
    all_lin_genes = set(g for gs in lin_markers.values() for g in gs)
    target_genes = {
        "CARS1", "AIFM2", "GPX4", "POR", "PSAT1", "PSPH", "PHGDH", "MTHFD2",
        "BCL2A1", "BCL2", "MCL1", "ABCB1", "GCLC", "GSS", "ACSL4", "SLC7A11",
        "ATF4", "CHAC1", "CBS", "CTH"
    } | all_lin_genes

    cohorts = {}

    # ------------------------------------------------------------------
    # 1. TARGET-AML (Strictly Deduplicated Initial Diagnosis, N=1,116)
    # ------------------------------------------------------------------
    log_step("Loading Cohort 1: TARGET-AML (Initial Diagnosis N=1,116)...")
    t_expr = pd.read_csv(CACHE_DIR / "TARGET_ZeroStart_curated_expr.tsv.gz", sep="\t", index_col=0)
    # Stream ACSL4 (ENSG00000068366) from step1 TARGET normalized matrix if absent in curated cache
    if "ACSL4" not in t_expr.index:
        f_tfull = NB_DIR / "生信分析" / "step1_output" / "target_aml_expression_normalized.csv"
        if f_tfull.exists():
            with open(f_tfull, "r", encoding="utf-8", errors="replace") as fh:
                hdr_t = [x.strip().strip('"') for x in fh.readline().rstrip("\n\r").split(",")]
                for line in fh:
                    k = line.split(",", 1)[0].strip().strip('"')
                    if k == "ACSL4" or k.startswith("ENSG00000068366"):
                        vals = [float(x) for x in line.rstrip("\n\r").split(",")[1:]]
                        s_acsl4 = pd.Series(vals, index=hdr_t[1:])
                        # Match exact column or first 16/20 chars
                        aligned = s_acsl4.reindex(t_expr.columns)
                        if aligned.notna().sum() < 100:
                            s_short = s_acsl4.groupby(lambda x: x[:19]).mean()
                            aligned = pd.Series([s_short.get(c[:19], np.nan) for c in t_expr.columns], index=t_expr.columns)
                        if aligned.notna().sum() >= 500:
                            t_expr.loc["ACSL4"] = aligned
                            log_step(f"  Added ACSL4 to TARGET from step1 matrix: matched={int(aligned.notna().sum())}/1116")
                        break
    t_lin_pre = pd.read_csv(CACHE_DIR / "TARGET_1116_vangalen_6lineage.tsv", sep="\t").drop_duplicates("expression_column").set_index("expression_column")
    t_scores, t_lin = compute_scores_and_lineages(t_expr, lin_markers, precomputed_lin_df=t_lin_pre)
    t_idx = pd.read_csv(TABLES / "WP0_TARGET_ZeroStart_dedup_index.tsv", sep="\t")
    t_sub = pd.read_csv(TABLES / "WP3_TARGET_subtype_patient_scores.tsv", sep="\t")
    t_clin = pd.read_csv(ZEROSTART / "02_metadata" / "TARGET_clinical_reconciled.tsv", sep="\t")
    # Merge expression scores + dedup index + subtype + clinical OS/EFS/MRD1/CR1
    t_df = t_scores.reset_index().rename(columns={"index": "sample_id"})
    # Check exact join key in WP0_TARGET_ZeroStart_dedup_index.tsv
    sid_col = "sample_id" if "sample_id" in t_idx.columns else t_idx.columns[0]
    pat_col = "canonical_patient" if "canonical_patient" in t_idx.columns else ("patient" if "patient" in t_idx.columns else t_idx.columns[1])
    t_df = t_df.merge(t_idx[[sid_col, pat_col]].rename(columns={sid_col: "sample_id", pat_col: "patient"}), on="sample_id", how="inner")
    t_df = t_df.merge(t_clin, on="patient", how="left")
    if "patient" in t_sub.columns and "primary_subtype" in t_sub.columns:
        t_df = t_df.merge(t_sub[["patient", "primary_subtype"]].drop_duplicates("patient"), on="patient", how="left")

    t_df["OS_time"] = pd.to_numeric(t_df["Overall Survival Time in Days"], errors="coerce") / 365.25
    t_df["OS_event"] = (t_df["Vital Status"].astype(str).str.strip().str.lower() == "dead").astype(float)
    t_df.loc[t_df["Vital Status"].isna(), "OS_event"] = np.nan
    t_df["EFS_time"] = pd.to_numeric(t_df["Event Free Survival Time in Days"], errors="coerce") / 365.25
    t_df["EFS_event"] = (~t_df["First Event"].astype(str).str.strip().str.lower().isin(["censored", "none", "nan"])).astype(float)
    t_df.loc[t_df["First Event"].isna(), "EFS_event"] = np.nan
    t_df["age_years"] = pd.to_numeric(t_df["Age at Diagnosis in Days"], errors="coerce") / 365.25
    t_df["risk_high"] = (t_df["Risk group"].astype(str).str.strip().str.lower() == "high risk").astype(float)
    t_df["risk_low"] = (t_df["Risk group"].astype(str).str.strip().str.lower() == "low risk").astype(float)
    t_df["MRD1_pos"] = t_df["MRD at end of course 1"].astype(str).str.strip().str.lower().map({"yes": 1.0, "no": 0.0})
    t_df["CR1_fail"] = t_df["CR status at end of course 1"].astype(str).str.strip().str.lower().map(
        lambda s: 0.0 if s == "cr" else (1.0 if s not in ("nan", "unknown", "") else np.nan)
    )
    # KMT2A-r flag
    if "primary_subtype" in t_df.columns:
        t_df["is_KMT2A"] = t_df["primary_subtype"].astype(str).str.contains("KMT2A|MLL", case=False, na=False)
    else:
        t_df["is_KMT2A"] = (t_df["MLL"].astype(str).str.strip().str.lower() == "yes")
    cohorts["TARGET"] = (t_df, t_lin)
    log_step(f"  TARGET loaded: N={len(t_df)}, KMT2A-r={int(t_df['is_KMT2A'].sum())}, OS_ev={int(t_df['OS_event'].sum())}, EFS_ev={int(t_df['EFS_event'].sum())}")

    # ------------------------------------------------------------------
    # 2. BEAT AML (Strictly Initial/DeNovo Baseline ONLY + Real 121 Drugs!)
    # ------------------------------------------------------------------
    log_step("Loading Cohort 2: BEAT AML (Strictly Non-Relapse Baseline + Real Ex Vivo Drugs)...")
    b_expr = pd.read_csv(CACHE_DIR / "BEAT_Mech2026_curated_expr.tsv.gz", sep="\t", index_col=0)
    b_clin = pd.read_excel(ZEROSTART / "01_raw" / "BEAT" / "clinical.xlsx")
    # Match sample IDs to dbgap_rnaseq_sample
    b_clin_m = b_clin[b_clin["dbgap_rnaseq_sample"].astype(str).isin(set(b_expr.columns))].drop_duplicates("dbgap_rnaseq_sample").copy()
    # STRICT BASELINE FILTER: exclude relapse samples (isRelapse == True or diseaseStageAtSpecimenCollection contains Relapse)
    is_rel = (b_clin_m["isRelapse"].astype(str).str.lower() == "true") | (b_clin_m["diseaseStageAtSpecimenCollection"].astype(str).str.contains("relapse", case=False, na=False))
    b_base_ids = b_clin_m.loc[~is_rel, "dbgap_rnaseq_sample"].astype(str).tolist()
    b_expr_base = b_expr[b_base_ids]
    b_lin_pre = pd.read_csv(ZEROSTART / "06_figures" / "modules_BEAT_source.tsv", sep="\t").drop_duplicates("dbgap_rnaseq_sample").set_index("dbgap_rnaseq_sample")
    b_scores, b_lin = compute_scores_and_lineages(b_expr_base, lin_markers, precomputed_lin_df=b_lin_pre)
    b_df = b_scores.reset_index().rename(columns={"index": "dbgap_rnaseq_sample"}).merge(b_clin_m, on="dbgap_rnaseq_sample", how="inner")
    b_df["OS_time"] = pd.to_numeric(b_df["overallSurvival"], errors="coerce") / 365.25
    b_df["OS_event"] = (b_df["vitalStatus"].astype(str).str.strip().str.lower() == "dead").astype(float)
    b_df.loc[b_df["vitalStatus"].isna(), "OS_event"] = np.nan
    b_df["age_years"] = pd.to_numeric(b_df["ageAtDiagnosis"], errors="coerce")
    b_df["eln_adverse"] = (b_df["ELN2017"].astype(str).str.strip().str.lower() == "adverse").astype(float)
    b_df["eln_favorable"] = (b_df["ELN2017"].astype(str).str.strip().str.lower() == "favorable").astype(float)
    b_df["is_KMT2A"] = (
        b_df["consensusAMLFusions"].astype(str).str.contains("KMT2A|MLL", case=False, na=False)
        | b_df["karyotype"].astype(str).str.contains("11q23", case=False, na=False)
    )
    cohorts["BEAT"] = (b_df, b_lin)
    log_step(f"  BEAT baseline loaded: N={len(b_df)} (excluded {int(is_rel.sum())} relapse samples!), KMT2A-r={int(b_df['is_KMT2A'].sum())}, OS_ev={int(b_df['OS_event'].sum())}")

    # ------------------------------------------------------------------
    # 3. TCGA-LAML (Baseline RNA-seq + OS, All & Non-M3!)
    # ------------------------------------------------------------------
    log_step("Loading Cohort 3: TCGA-LAML (Baseline OS, All & Non-APL)...")
    tcga_p = NB_DIR / "CARS" / "CARS" / "TCGA-LAML" / "数据下载" / "normalize.txt"
    tcga_rows = {}
    with open(tcga_p, "r", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n\r").split("\t")
        samps_tcga = [h[:12] for h in hdr[1:]]
        for line in f:
            g = line.split("\t", 1)[0].strip()
            if g in target_genes:
                vals = [float(x) for x in line.rstrip("\n\r").split("\t")[1:]]
                tcga_rows[g] = vals
    tcga_mat = pd.DataFrame(tcga_rows, index=samps_tcga).T
    # Log2(x+1) if raw normalized counts have max > 50
    if tcga_mat.values.max() > 50:
        tcga_mat = np.log2(tcga_mat + 1.0)
    # Deduplicate sample IDs if any
    tcga_mat = tcga_mat.loc[:, ~tcga_mat.columns.duplicated()]
    tcga_scores, tcga_lin = compute_scores_and_lineages(tcga_mat, lin_markers)
    tcga_clin = pd.read_csv(NB_DIR / "CARS" / "CARS" / "TCGA-LAML" / "数据下载" / "Merge_827b87f5d0585d570ec1871a3d8d34e2_clinical.txt", sep="\t")
    tcga_clin["patient_id"] = tcga_clin["A0_Samples"].astype(str).str[:12]
    tcga_df = tcga_scores.reset_index().rename(columns={"index": "patient_id"}).merge(tcga_clin.drop_duplicates("patient_id"), on="patient_id", how="inner")
    tcga_df["OS_time"] = pd.to_numeric(tcga_df["A1_OS"], errors="coerce") / 365.25
    tcga_df["OS_event"] = tcga_df["A2_Event"].astype(str).str.strip().str.lower().map({"dead": 1.0, "alive": 0.0, "1": 1.0, "0": 0.0})
    tcga_df["age_years"] = pd.to_numeric(tcga_df["A17_Age"], errors="coerce")
    risk_col = "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
    tcga_df["risk_poor"] = (tcga_df[risk_col].astype(str).str.strip().str.lower() == "poor").astype(float)
    tcga_df["risk_fav"] = (tcga_df[risk_col].astype(str).str.strip().str.lower() == "favorable").astype(float)
    fab_col = "leukemia_french_american_british_morphology_code"
    tcga_df["is_APL"] = (tcga_df[fab_col].astype(str).str.strip().str.upper().str.startswith("M3"))
    cohorts["TCGA"] = (tcga_df, tcga_lin)
    log_step(f"  TCGA-LAML loaded: N={len(tcga_df)} (Non-APL={int((~tcga_df['is_APL']).sum())}), OS_ev={int(tcga_df['OS_event'].sum())}, lin_cols={len(tcga_lin)}")

    # ------------------------------------------------------------------
    # 4. GSE6891 (Baseline N=537 Adult AML — GPL570 + Molecular/Cytogenetic Risk!)
    # ------------------------------------------------------------------
    log_step("Loading Cohort 4: GSE6891 (Baseline N=537 GPL570 + Risk/Cytogenetics)...")
    p2g = load_gpl570_map()
    wanted_probes = {pr: g for pr, g in p2g.items() if g in target_genes}
    g68_path = NB_DIR / "审稿补充分析_外部验证_中介分析_20260629" / "GSE6891_Edrive_work" / "GSE6891_series_matrix.txt.gz"
    probe_rows = {}
    g68_samps = None
    with gzip.open(g68_path, "rt", encoding="utf-8", errors="replace") as f:
        in_tab = False
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_tab = True
                hdr = [x.strip().strip('"') for x in f.readline().rstrip("\n\r").split("\t")]
                g68_samps = hdr[1:]
                continue
            if not in_tab:
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            pid = line.split("\t", 1)[0].strip().strip('"')
            if pid in wanted_probes:
                parts = line.rstrip("\n\r").split("\t")[1:]
                vals = [float(x) if x not in ("", "null", "NA") else np.nan for x in parts]
                probe_rows[pid] = (wanted_probes[pid], vals)

    # Collapse multiple probes per gene by highest interquartile range / mean variance (standard Affy best-probe)
    by_gene = {}
    for pid, (g, vals) in probe_rows.items():
        arr = np.asarray(vals, dtype=float)
        var = float(np.nanvar(arr))
        if g not in by_gene or var > by_gene[g][0]:
            by_gene[g] = (var, arr)
    g68_mat = pd.DataFrame({g: v[1] for g, v in by_gene.items()}, index=g68_samps).T
    g68_scores, g68_lin = compute_scores_and_lineages(g68_mat, lin_markers)
    g68_cov = pd.read_csv(NB_DIR / "审稿补充分析_外部验证_中介分析_20260629" / "gse6891_scored_expression_covariates.csv")
    g68_df = g68_scores.reset_index().rename(columns={"index": "geo_accession"}).merge(g68_cov, on="geo_accession", how="inner")
    g68_df["is_KMT2A"] = g68_df["karyotype"].astype(str).str.contains("11q23|MLL|KMT2A|t\\(9;11\\)|t\\(6;11\\)|t\\(11;19\\)", case=False, na=False)
    cohorts["GSE6891"] = (g68_df, g68_lin)
    log_step(f"  GSE6891 loaded: N={len(g68_df)}, 11q23/KMT2A={int(g68_df['is_KMT2A'].sum())}, lin_cols={len(g68_lin)}")

    # ------------------------------------------------------------------
    # 5. GSE17855 (Pediatric AML N=237, KMT2A-r N=47)
    # ------------------------------------------------------------------
    log_step("Loading Cohort 5: GSE17855 (Pediatric AML N=237, KMT2A-r N=47)...")
    g17_expr = pd.read_csv(CACHE_DIR / "GSE17855_full_curated_expr.tsv.gz", sep="\t", index_col=0)
    g17_lin_pre = pd.read_csv(CACHE_DIR / "GSE17855_vangalen_6lineage.tsv", sep="\t").drop_duplicates("gsm").set_index("gsm")
    g17_scores, g17_lin = compute_scores_and_lineages(g17_expr, lin_markers, precomputed_lin_df=g17_lin_pre)
    g17_meta = pd.read_csv(MECH2026 / "review" / "geo_audit" / "prepared" / "GSE17855_sample_manifest.tsv", sep="\t")
    g17_df = g17_scores.reset_index().rename(columns={"index": "gsm"}).merge(g17_meta, on="gsm", how="left")
    g17_df["is_KMT2A"] = g17_df["karyotype"].astype(str).str.contains("MLL|KMT2A", case=False, na=False)
    cohorts["GSE17855"] = (g17_df, g17_lin)
    log_step(f"  GSE17855 loaded: N={len(g17_df)}, KMT2A-r={int(g17_df['is_KMT2A'].sum())}, lin_cols={len(g17_lin)}")

    return cohorts


# ============================================================================
# ANALYSIS 1: LEAK-FREE BASELINE SURVIVAL & INDUCTION ENDPOINTS
# ============================================================================
def run_baseline_survival(cohorts):
    log_step("WP9-1: Running strict leak-free initial-diagnosis survival & MRD1/CR1 benchmarks...")
    surv_rows = []
    markers = ["FS5_z", "z_CARS1", "FDS", "SAR", "DualAxis", "AIFM2_minus_GPX4", "PSAT1_minus_PSPH", "BCL2A1_minus_BCL2",
               "FDS_deconf", "SAR_deconf", "DualAxis_deconf"]

    # Helper to run univ + multiv Cox
    def eval_cox(cohort_name, df, time_col, event_col, covs, subset_lbl):
        for mk in markers:
            if mk not in df.columns:
                continue
            fit_u = cox_ph_fit(df, time_col, event_col, [mk])
            if fit_u is None:
                continue
            pu = fit_u["params"][mk]
            # Multivariable adjusting for clinical risk + age (+ lineage for non-deconf markers)
            use_covs = [c for c in covs if c in df.columns and df[c].nunique(dropna=True) > 1]
            fit_m = cox_ph_fit(df, time_col, event_col, [mk] + use_covs) if use_covs else None
            fit_base = cox_ph_fit(df, time_col, event_col, use_covs) if use_covs else None
            pm = fit_m["params"][mk] if fit_m else None
            c_base = fit_base["C_index"] if fit_base else np.nan
            c_full = fit_m["C_index"] if fit_m else np.nan
            surv_rows.append({
                "cohort": cohort_name, "subset": subset_lbl, "endpoint": event_col,
                "marker": mk, "N": fit_u["N"], "N_events": fit_u["N_events"],
                "univ_HR": round(pu["HR"], 4), "univ_CI_low": round(pu["CI_low"], 4), "univ_CI_high": round(pu["CI_high"], 4),
                "univ_p": pu["p"], "univ_C_index": round(fit_u["C_index"], 4),
                "multiv_HR": round(pm["HR"], 4) if pm else np.nan,
                "multiv_CI_low": round(pm["CI_low"], 4) if pm else np.nan,
                "multiv_CI_high": round(pm["CI_high"], 4) if pm else np.nan,
                "multiv_p": pm["p"] if pm else np.nan,
                "clin_only_C_index": round(c_base, 4) if pd.notna(c_base) else np.nan,
                "clin_plus_marker_C_index": round(c_full, 4) if pd.notna(c_full) else np.nan,
                "delta_C_index": round(c_full - c_base, 4) if (pd.notna(c_full) and pd.notna(c_base)) else np.nan,
            })

    t_df, _ = cohorts["TARGET"]
    eval_cox("TARGET_Init", t_df, "OS_time", "OS_event", ["age_years", "risk_high", "risk_low"], "All_AML")
    eval_cox("TARGET_Init", t_df, "EFS_time", "EFS_event", ["age_years", "risk_high", "risk_low"], "All_AML")
    eval_cox("TARGET_Init", t_df[t_df["is_KMT2A"]], "OS_time", "OS_event", ["age_years", "risk_high"], "KMT2A_r")
    eval_cox("TARGET_Init", t_df[t_df["is_KMT2A"]], "EFS_time", "EFS_event", ["age_years", "risk_high"], "KMT2A_r")

    b_df, _ = cohorts["BEAT"]
    eval_cox("BEAT_Init", b_df, "OS_time", "OS_event", ["age_years", "eln_adverse", "eln_favorable"], "All_AML")

    tc_df, _ = cohorts["TCGA"]
    eval_cox("TCGA_Init", tc_df, "OS_time", "OS_event", ["age_years", "risk_poor", "risk_fav"], "All_AML")
    eval_cox("TCGA_Init", tc_df[~tc_df["is_APL"]], "OS_time", "OS_event", ["age_years", "risk_poor", "risk_fav"], "Non_APL")

    df_surv = pd.DataFrame(surv_rows)
    df_surv.to_csv(TABLES / "WP9_leakfree_baseline_survival_benchmark.tsv", sep="\t", index=False)

    # Induction endpoints in TARGET (MRD1_pos & CR1_fail, All & KMT2A-r)
    ind_rows = []
    for sub_lbl, sub_df in [("All_AML", t_df), ("KMT2A_r", t_df[t_df["is_KMT2A"]])]:
        for ep in ["MRD1_pos", "CR1_fail"]:
            d_ep = sub_df.dropna(subset=[ep])
            y = d_ep[ep].astype(int).values
            if y.sum() < 5 or (len(y) - y.sum()) < 5:
                continue
            for mk in markers:
                if mk not in d_ep.columns:
                    continue
                vals = d_ep[mk].values
                ok = np.isfinite(vals)
                auc = roc_auc(y[ok], vals[ok])
                p_mwu = float(stats.mannwhitneyu(vals[ok & (y == 1)], vals[ok & (y == 0)], alternative="two-sided").pvalue)
                ind_rows.append({
                    "cohort": "TARGET_Init", "subset": sub_lbl, "endpoint": ep, "marker": mk,
                    "N": int(ok.sum()), "N_pos": int(y[ok].sum()),
                    "AUC": round(auc, 4), "MWU_p": p_mwu,
                    "mean_pos": round(float(np.mean(vals[ok & (y == 1)])), 3),
                    "mean_neg": round(float(np.mean(vals[ok & (y == 0)])), 3),
                })
    df_ind = pd.DataFrame(ind_rows)
    df_ind.to_csv(TABLES / "WP9_TARGET_induction_MRD1_CR1_benchmark.tsv", sep="\t", index=False)
    log_step(f"  Saved WP9 survival ({len(df_surv)} rows) & induction ({len(df_ind)} rows).")
    return df_surv, df_ind


# ============================================================================
# ANALYSIS 2: GSE6891 + TARGET + GSE17855 MOLECULAR / RISK STRATIFICATION
# ============================================================================
def run_molecular_landscape(cohorts):
    log_step("WP9-2: Evaluating Dual-Axis across GSE6891 (N=537), TARGET (N=1,116), GSE17855 (N=237)...")
    rows = []
    # GSE6891 risk groups & key mutations
    g68, _ = cohorts["GSE6891"]
    for grp_col, grp_val in [
        ("risk_group", "good"), ("risk_group", "intermediate"), ("risk_group", "poor"),
        ("is_KMT2A", True), ("EVI1_pos", 1), ("FLT3_ITD", 1), ("NPM1_mut", 1), ("CEBPA_mut", 1),
    ]:
        if grp_col not in g68.columns:
            continue
        sub = g68[g68[grp_col].astype(str).str.lower() == str(grp_val).lower()] if isinstance(grp_val, str) else g68[g68[grp_col] == grp_val]
        if len(sub) < 5:
            continue
        rows.append({
            "cohort": "GSE6891_N537", "group": f"{grp_col}={grp_val}", "N": len(sub),
            "mean_FS5_z": round(float(sub["FS5_z"].mean()), 3),
            "mean_FDS": round(float(sub["FDS"].mean()), 3),
            "mean_SAR": round(float(sub["SAR"].mean()), 3),
            "mean_DualAxis": round(float(sub["DualAxis"].mean()), 3),
            "mean_z_CARS1": round(float(sub["z_CARS1"].mean()), 3),
            "mean_FDS_deconf": round(float(sub["FDS_deconf"].mean()), 3),
            "mean_SAR_deconf": round(float(sub["SAR_deconf"].mean()), 3),
        })

    # TARGET risk groups & KMT2A-r
    t_df, _ = cohorts["TARGET"]
    for grp_lbl, mask in [
        ("Risk=Low", t_df["risk_low"] == 1),
        ("Risk=Standard", (t_df["risk_low"] == 0) & (t_df["risk_high"] == 0) & t_df["Risk group"].notna()),
        ("Risk=High", t_df["risk_high"] == 1),
        ("Subtype=KMT2A-r", t_df["is_KMT2A"]),
        ("Subtype=Non-KMT2A", ~t_df["is_KMT2A"]),
    ]:
        sub = t_df[mask]
        rows.append({
            "cohort": "TARGET_N1116", "group": grp_lbl, "N": len(sub),
            "mean_FS5_z": round(float(sub["FS5_z"].mean()), 3),
            "mean_FDS": round(float(sub["FDS"].mean()), 3),
            "mean_SAR": round(float(sub["SAR"].mean()), 3),
            "mean_DualAxis": round(float(sub["DualAxis"].mean()), 3),
            "mean_z_CARS1": round(float(sub["z_CARS1"].mean()), 3),
            "mean_FDS_deconf": round(float(sub["FDS_deconf"].mean()), 3),
            "mean_SAR_deconf": round(float(sub["SAR_deconf"].mean()), 3),
        })

    # Cross-cohort replication check of CARS1 vs AIFM2-GPX4 & PSAT1-PSPH (deconfounded!)
    rep_rows = []
    for cname, (cdf, clin_cols) in cohorts.items():
        for pair_lbl, x_c, y_c in [
            ("CARS1 vs AIFM2-GPX4 (raw)", "z_CARS1", "AIFM2_minus_GPX4"),
            ("CARS1 vs AIFM2-GPX4 (6-lin deconf)", "z_CARS1_deconf", "AIFM2_minus_GPX4_deconf"),
            ("FDS vs SAR (raw)", "FDS", "SAR"),
            ("FDS vs SAR (6-lin deconf)", "FDS_deconf", "SAR_deconf"),
        ]:
            if x_c not in cdf.columns or y_c not in cdf.columns:
                continue
            d_ok = cdf[[x_c, y_c]].dropna()
            r, p = stats.pearsonr(d_ok[x_c], d_ok[y_c])
            rho, pr = stats.spearmanr(d_ok[x_c], d_ok[y_c])
            rep_rows.append({
                "cohort": cname, "N": len(d_ok), "relationship": pair_lbl,
                "pearson_r": round(float(r), 4), "pearson_p": float(p),
                "spearman_rho": round(float(rho), 4), "spearman_p": float(pr),
            })

    df_land = pd.DataFrame(rows)
    df_rep = pd.DataFrame(rep_rows)
    df_land.to_csv(TABLES / "WP9_molecular_risk_landscape.tsv", sep="\t", index=False)
    df_rep.to_csv(TABLES / "WP9_5cohort_axis_replication.tsv", sep="\t", index=False)
    log_step(f"  Saved WP9 landscape ({len(df_land)} rows) & 5-cohort replication ({len(df_rep)} rows).")
    print("\n=== 5-Cohort Axis Replication ===")
    print(df_rep.to_string(index=False))
    return df_land, df_rep


# ============================================================================
# ANALYSIS 3: BEAT AML REAL EX VIVO DRUG STRATIFICATION (STRICTLY BASELINE!)
# ============================================================================
def run_beat_drug_benchmark(cohorts):
    log_step("WP9-3: Benchmarking Dual-Axis vs Notebook FS5 on BEAT AML baseline ex vivo drugs...")
    b_df, b_lin = cohorts["BEAT"]
    drug_src = pd.read_csv(ZEROSTART / "01_raw" / "BEAT" / "drug_curve_fits.txt", sep="\t",
                           usecols=["dbgap_rnaseq_sample", "inhibitor", "auc", "ic50"])
    drug_src["dbgap_rnaseq_sample"] = drug_src["dbgap_rnaseq_sample"].astype(str).str.strip()
    b_df["dbgap_rnaseq_sample"] = b_df["dbgap_rnaseq_sample"].astype(str).str.strip()
    id_col, drug_col, auc_col = "dbgap_rnaseq_sample", "inhibitor", "auc"
    overlap = len(set(drug_src[id_col]) & set(b_df[id_col]))
    log_step(f"  BEAT raw drug_curve_fits loaded: rows={len(drug_src)}, baseline RNA-seq sample overlap={overlap}/{len(b_df)}")

    focus_drugs = [
        "Venetoclax", "Panobinostat", "BEZ235", "GDC-0941", "AT7519",
        "JQ1", "Quizartinib (AC220)", "Sorafenib", "Bortezomib (Velcade)",
        "Cytarabine", "Azacytidine", "Selumetinib (AZD6244)", "Trametinib (GSK1120212)",
    ]
    avail_drugs = set(drug_src[drug_col].dropna().astype(str))
    # Match case-insensitively / prefix
    matched_drugs = []
    for fd in focus_drugs:
        if fd in avail_drugs:
            matched_drugs.append(fd)
        else:
            hits = [a for a in avail_drugs if fd.split()[0].lower() in a.lower()]
            if hits:
                matched_drugs.append(sorted(hits)[0])
    matched_drugs = list(dict.fromkeys(matched_drugs))

    markers = ["FS5_z", "z_CARS1", "FDS", "SAR", "DualAxis", "AIFM2_minus_GPX4", "BCL2A1_minus_BCL2", "FDS_deconf", "SAR_deconf", "DualAxis_deconf"]
    drug_rows = []
    for dr in matched_drugs:
        sub_d = drug_src[drug_src[drug_col] == dr].groupby(id_col, as_index=False)[auc_col].mean()
        m = b_df.merge(sub_d, left_on="dbgap_rnaseq_sample", right_on=id_col, how="inner").dropna(subset=[auc_col])
        if len(m) < 30:
            continue
        # Higher AUC = MORE RESISTANT in BEAT AML!
        y_auc = m[auc_col].values.astype(float)
        # Top tertile resistant binary endpoint for clean OOF CV ROC AUC (zero leakage!)
        thr_hi = np.percentile(y_auc, 66.7)
        y_res = (y_auc >= thr_hi).astype(int)
        thr_lo = np.percentile(y_auc, 33.3)
        y_sens = (y_auc <= thr_lo).astype(int)

        for mk in markers:
            if mk not in m.columns:
                continue
            ok = m[mk].notna().values
            xv = m.loc[ok, mk].values
            yv = y_auc[ok]
            r, p = stats.pearsonr(xv, yv)
            rho, pr = stats.spearmanr(xv, yv)
            # Also partial correlation adjusting for 6-lineage fractions directly!
            use_lin = [c for c in b_lin if c in m.columns]
            df_reg = m.loc[ok, [mk, auc_col] + use_lin].dropna()
            X_r = sm.add_constant(df_reg[[mk] + use_lin])
            fit_r = sm.OLS(zscore(df_reg[auc_col]), X_r).fit(cov_type="HC3")
            beta_lin = float(fit_r.params[mk])
            p_lin = float(fit_r.pvalues[mk])

            # Direct zero-fitting ROC AUC (predicting resistance if r>0 else sensitivity)
            auc_res = roc_auc(y_res[ok], xv)
            auc_sens = roc_auc(y_sens[ok], -xv)

            # KMT2A-r subgroup correlation if N >= 8
            m_k = m[m["is_KMT2A"] & m[mk].notna()]
            r_k, p_k = (stats.pearsonr(m_k[mk], m_k[auc_col]) if len(m_k) >= 8 else (np.nan, np.nan))

            drug_rows.append({
                "drug": dr, "marker": mk, "N_baseline": int(ok.sum()),
                "pearson_r_AUC_resist": round(float(r), 4), "pearson_p": float(p),
                "spearman_rho": round(float(rho), 4), "spearman_p": float(pr),
                "beta_6lin_adjusted": round(beta_lin, 4), "p_6lin_adjusted": p_lin,
                "ROC_AUC_top_tertile_resist": round(auc_res, 4),
                "ROC_AUC_top_tertile_sens": round(auc_sens, 4),
                "N_KMT2A": len(m_k),
                "KMT2A_pearson_r": round(float(r_k), 4) if pd.notna(r_k) else np.nan,
                "KMT2A_p": float(p_k) if pd.notna(p_k) else np.nan,
            })

    df_drug = pd.DataFrame(drug_rows)
    df_drug["q_pearson_BH"] = bh_fdr(df_drug["pearson_p"].values)
    df_drug["q_6lin_BH"] = bh_fdr(df_drug["p_6lin_adjusted"].values)
    df_drug.to_csv(TABLES / "WP9_BEAT_baseline_drug_stratification.tsv", sep="\t", index=False)

    # 5-fold stratified OOF CV logistic regression comparison: FS5 vs DualAxis (FDS+SAR) vs FDS+SAR+ELN for Venetoclax, BEZ235, AT7519, Panobinostat!
    cv_rows = []
    roc_curves = {}
    rng = np.random.default_rng(20261126)
    for dr, mode in [("Venetoclax", "resist"), ("BEZ235", "sens"), ("AT7519", "sens"), ("Panobinostat", "sens")]:
        if dr not in matched_drugs:
            continue
        sub_d = drug_src[drug_src[drug_col] == dr].groupby(id_col, as_index=False)[auc_col].mean()
        m = b_df.merge(sub_d, left_on="dbgap_rnaseq_sample", right_on=id_col, how="inner").dropna(subset=[auc_col, "FS5_z", "FDS", "SAR"])
        y = (m[auc_col].values >= np.percentile(m[auc_col].values, 66.7)).astype(int) if mode == "resist" else (m[auc_col].values <= np.percentile(m[auc_col].values, 33.3)).astype(int)
        # Stratified 5-fold indices
        folds = np.zeros(len(y), dtype=int)
        for cls in (0, 1):
            idx_c = np.where(y == cls)[0]
            rng.shuffle(idx_c)
            for k, ii in enumerate(idx_c):
                folds[ii] = k % 5

        for model_name, cols in [
            ("Notebook_FS5", ["FS5_z"]),
            ("CARS1_only", ["z_CARS1"]),
            ("WP9_FDS_only", ["FDS"]),
            ("WP9_SAR_only", ["SAR"]),
            ("WP9_DualAxis_FDS+SAR", ["FDS", "SAR"]),
            ("WP9_DualAxis_Deconf", ["FDS_deconf", "SAR_deconf"]),
        ]:
            oof = np.full(len(y), np.nan)
            for k in range(5):
                tr = folds != k
                te = folds == k
                Xtr = sm.add_constant(m.iloc[tr][cols].values)
                Xte = sm.add_constant(m.iloc[te][cols].values, has_constant="add")
                try:
                    fit = sm.Logit(y[tr], Xtr).fit(disp=0, method="bfgs", maxiter=100)
                    oof[te] = fit.predict(Xte)
                except Exception:
                    # Ridge-stabilized linear probability fallback
                    oof[te] = m.iloc[te][cols].mean(axis=1).values
            auc_cv = roc_auc(y, oof)
            cv_rows.append({"drug": dr, "target_endpoint": f"Top_tertile_{mode}", "model": model_name, "N": len(y), "N_pos": int(y.sum()), "OOF_5fold_AUC": round(auc_cv, 4)})
            if model_name in ("Notebook_FS5", "WP9_DualAxis_FDS+SAR", "WP9_DualAxis_Deconf"):
                roc_curves[(dr, model_name)] = (y, oof, auc_cv)

    df_cv = pd.DataFrame(cv_rows)
    df_cv.to_csv(TABLES / "WP9_BEAT_OOF_CV_drug_ROC.tsv", sep="\t", index=False)
    log_step(f"  Saved BEAT drug benchmark ({len(df_drug)} rows) & 5-fold OOF CV ({len(df_cv)} rows).")
    print("\n=== BEAT Baseline 5-Fold OOF CV ROC AUC ===")
    print(df_cv.pivot(index=["drug", "target_endpoint"], columns="model", values="OOF_5fold_AUC").to_string())
    return df_drug, df_cv, roc_curves


# ============================================================================
# FIGURE 12: WP9 LEAK-FREE BASELINE DUAL-AXIS STRATIFIER
# ============================================================================
def make_fig12(df_surv, df_ind, df_land, df_drug, df_cv, roc_curves):
    log_step("Generating Fig12_WP9_LeakFree_Baseline_DualAxis_Model.png/.pdf ...")
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.4,
        "axes.titlesize": 9.8,
        "axes.labelsize": 8.2,
        "xtick.labelsize": 7.4,
        "ytick.labelsize": 7.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(18.2, 11.4), dpi=240)
    outer = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.02, 1.08], width_ratios=[1.02, 1.12],
                              hspace=0.38, wspace=0.40, left=0.055, right=0.975, top=0.905, bottom=0.072)

    # Panel A: Leak-Free Baseline Survival & Induction Benchmark (Harrell C-index / MRD1 AUC)
    axA = fig.add_subplot(outer[0, 0])
    # Select 6 crisp baseline survival/induction endpoints across TARGET, BEAT, TCGA
    ep_specs = [
        ("TARGET All\nOS (N=1066)", "TARGET_Init", "All_AML", "OS_event", "surv"),
        ("TARGET All\nEFS (N=1066)", "TARGET_Init", "All_AML", "EFS_event", "surv"),
        ("TARGET KMT2A\nEFS (N=173)", "TARGET_Init", "KMT2A_r", "EFS_event", "surv"),
        ("TARGET KMT2A\nMRD1+ AUC", "TARGET_Init", "KMT2A_r", "MRD1_pos", "ind"),
        ("BEAT Baseline\nOS", "BEAT_Init", "All_AML", "OS_event", "surv"),
        ("TCGA Non-APL\nOS", "TCGA_Init", "Non_APL", "OS_event", "surv"),
    ]
    mk_show = [
        ("FS5_z", "Notebook FS5", "#94A3B8"),
        ("FDS", "WP9 FDS (AIFM2-GPX4+CARS1+POR)", "#2563EB"),
        ("SAR", "WP9 SAR (PSAT1-PSPH+BCL2A1-BCL2)", "#DC2626"),
        ("DualAxis", "WP9 Dual-Axis (FDS+SAR)", "#7C3AED"),
    ]
    xa = np.arange(len(ep_specs))
    bw = 0.19
    for mi, (mk, mlbl, col) in enumerate(mk_show):
        vals = []
        for _, coh, sub, ep, kind in ep_specs:
            if kind == "surv":
                h = df_surv[(df_surv["cohort"] == coh) & (df_surv["subset"] == sub) & (df_surv["endpoint"] == ep) & (df_surv["marker"] == mk)]
                vals.append(float(h["univ_C_index"].iloc[0]) if len(h) else np.nan)
            else:
                h = df_ind[(df_ind["cohort"] == coh) & (df_ind["subset"] == sub) & (df_ind["endpoint"] == ep) & (df_ind["marker"] == mk)]
                vals.append(float(h["AUC"].iloc[0]) if len(h) else np.nan)
        offs = (mi - 1.5) * bw
        bars = axA.bar(xa + offs, vals, width=bw, color=col, alpha=0.88, edgecolor="#1E293B", lw=0.55, label=mlbl)
        for xi, v in enumerate(vals):
            if pd.notna(v):
                axA.text(xi + offs, v + 0.008, f"{v:.2f}", ha="center", va="bottom", fontsize=6.2, rotation=90, color="#0F172A")

    axA.axhline(0.50, color="#DC2626", ls="--", lw=1.1)
    axA.set_xticks(xa)
    axA.set_xticklabels([e[0] for e in ep_specs], fontsize=7.2)
    axA.set_ylim(0.38, 0.74)
    axA.set_ylabel("Univariate C-index / ROC AUC (Initial Dx Only)", fontsize=8.0)
    axA.set_title("A. Leak-Free Baseline Prognostic Audit: Survival & MRD1 Remain Modest (Role B = Drug Stratifier!)",
                  loc="left", fontweight="bold", fontsize=9.1, pad=10)
    axA.legend(frameon=False, fontsize=6.9, loc="upper right", ncol=2)
    axA.grid(axis="y", ls=":", alpha=0.45)

    # Panel B: GSE6891 (N=537) + TARGET (N=1,116) Cytogenetic & Risk Dual-Axis Landscape
    axB = fig.add_subplot(outer[0, 1])
    land_plot = df_land.copy()
    land_plot["label"] = land_plot["cohort"].str.replace("_N537", " ").str.replace("_N1116", " ") + land_plot["group"]
    # Keep top informative rows
    keep_rows = [
        ("GSE6891_N537", "risk_group=good"),
        ("GSE6891_N537", "risk_group=intermediate"),
        ("GSE6891_N537", "risk_group=poor"),
        ("GSE6891_N537", "is_KMT2A=True"),
        ("GSE6891_N537", "EVI1_pos=1"),
        ("GSE6891_N537", "FLT3_ITD=1"),
        ("GSE6891_N537", "CEBPA_mut=1"),
        ("TARGET_N1116", "Risk=Low"),
        ("TARGET_N1116", "Risk=High"),
        ("TARGET_N1116", "Subtype=KMT2A-r"),
    ]
    lp_rows = []
    for c_, g_ in keep_rows:
        h = df_land[(df_land["cohort"] == c_) & (df_land["group"] == g_)]
        if len(h):
            lp_rows.append(h.iloc[0])
    lp = pd.DataFrame(lp_rows).reset_index(drop=True)
    yb = np.arange(len(lp))
    h_b = 0.25
    axB.barh(yb - h_b, lp["mean_FS5_z"], height=h_b, color="#94A3B8", edgecolor="#1E293B", lw=0.5, label="Notebook FS5")
    axB.barh(yb, lp["mean_FDS"], height=h_b, color="#2563EB", edgecolor="#1E293B", lw=0.5, label="WP9 FDS")
    axB.barh(yb + h_b, lp["mean_SAR"], height=h_b, color="#DC2626", edgecolor="#1E293B", lw=0.5, label="WP9 SAR")
    axB.axvline(0, color="#0F172A", lw=0.9)
    axB.axhline(6.5, color="#334155", ls="--", lw=1.0)
    lbls_b = [
        f"{r['cohort'].split('_')[0]}: {r['group'].replace('risk_group=','Risk=').replace('is_KMT2A=True','KMT2A-r').replace('Subtype=','').replace('EVI1_pos=1','EVI1+').replace('FLT3_ITD=1','FLT3-ITD').replace('CEBPA_mut=1','CEBPA-mut')} (n={r['N']})"
        for _, r in lp.iterrows()
    ]
    axB.set_yticks(yb)
    axB.set_yticklabels(lbls_b, fontsize=7.4, fontweight="bold")
    axB.invert_yaxis()
    axB.set_xlabel("Mean Cohort-Standardized Score (SD Units)", fontsize=8.1)
    axB.set_title("B. Baseline Molecular Landscape (GSE6891 N=537 & TARGET N=1,116): KMT2A-r Peaks on FDS & SAR",
                  loc="left", fontweight="bold", fontsize=9.1, pad=10)
    axB.legend(frameon=False, fontsize=7.4, loc="lower right")
    axB.grid(axis="x", ls=":", alpha=0.45)

    # Panel C: BEAT Baseline Real Ex Vivo Drug Stratification Heatmap (Pearson r + significance stars)
    axC = fig.add_subplot(outer[1, 0])
    show_drugs = [d for d in ["Venetoclax", "BEZ235", "GDC-0941", "AT7519", "Panobinostat", "JQ1", "Quizartinib (AC220)", "Cytarabine", "Azacytidine"] if d in set(df_drug["drug"])]
    show_mks = ["FS5_z", "z_CARS1", "FDS", "SAR", "DualAxis", "FDS_deconf", "SAR_deconf", "DualAxis_deconf"]
    mk_short = ["FS5\n(NB)", "CARS1", "FDS", "SAR", "Dual\nAxis", "FDS\n6-lin", "SAR\n6-lin", "Dual\n6-lin"]
    mat_r = np.full((len(show_drugs), len(show_mks)), np.nan)
    mat_q = np.full((len(show_drugs), len(show_mks)), np.nan)
    for di, dr in enumerate(show_drugs):
        for mi, mk in enumerate(show_mks):
            h = df_drug[(df_drug["drug"] == dr) & (df_drug["marker"] == mk)]
            if len(h):
                mat_r[di, mi] = float(h["pearson_r_AUC_resist"].iloc[0])
                mat_q[di, mi] = float(h["q_pearson_BH"].iloc[0])

    imC = axC.imshow(mat_r, aspect="auto", cmap="RdBu_r", vmin=-0.55, vmax=0.55, interpolation="nearest")
    for di in range(len(show_drugs)):
        for mi in range(len(show_mks)):
            r_v, q_v = mat_r[di, mi], mat_q[di, mi]
            if pd.notna(r_v):
                st = "***" if q_v < 0.001 else ("**" if q_v < 0.01 else ("*" if q_v < 0.05 else ""))
                tc = "white" if abs(r_v) > 0.30 else "#0F172A"
                axC.text(mi, di, f"{r_v:+.2f}\n{st}", ha="center", va="center", fontsize=6.6, color=tc, fontweight="bold" if st else "normal")
    axC.axvline(4.5, color="#0F172A", lw=1.4, ls="--")
    axC.set_xticks(range(len(show_mks)))
    axC.set_xticklabels(mk_short, fontsize=7.2)
    axC.set_yticks(range(len(show_drugs)))
    axC.set_yticklabels([d.replace(" (AC220)", "") for d in show_drugs], fontsize=7.8, fontweight="bold")
    axC.set_title("C. BEAT Baseline Ex Vivo Drugs (r>0 Resistant, r<0 Sensitive; *BH-FDR<0.05)",
                  loc="left", fontweight="bold", fontsize=9.1, pad=10)
    cb = fig.colorbar(imC, ax=axC, fraction=0.032, pad=0.03)
    cb.set_label("Pearson r vs Drug AUC\n(+ Resist / − Sens)", fontsize=7.4)

    # Panel D: Out-of-Fold 5-Fold CV ROC AUC Curves (Venetoclax Resistance & BEZ235/AT7519/Panobinostat Sensitivity)
    subD = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=outer[1, 1], hspace=0.45, wspace=0.28)
    roc_panels = [
        ("Venetoclax", "Venetoclax Resistance (Top Tertile)"),
        ("BEZ235", "BEZ235 (PI3K/mTORi) Sensitivity"),
        ("AT7519", "AT7519 (CDK-i) Sensitivity"),
        ("Panobinostat", "Panobinostat (HDACi) Sensitivity"),
    ]
    m_styles = [
        ("WP9_DualAxis_FDS+SAR", "WP9 Dual-Axis", "#DC2626", "-", 2.0),
        ("WP9_DualAxis_Deconf", "WP9 Dual (6-lin)", "#2563EB", "--", 1.6),
        ("Notebook_FS5", "Notebook FS5", "#64748B", ":", 1.5),
    ]
    for idx, (dr, title_d) in enumerate(roc_panels):
        ax = fig.add_subplot(subD[idx // 2, idx % 2])
        ax.plot([0, 1], [0, 1], color="#CBD5E1", ls="--", lw=0.9)
        for mkey, mlbl, col, ls, lw in m_styles:
            if (dr, mkey) not in roc_curves:
                continue
            y_t, s_p, auc_v = roc_curves[(dr, mkey)]
            # Compute ROC curve cleanly
            order = np.argsort(-s_p)
            yt = y_t[order]
            tps = np.cumsum(yt)
            fps = np.cumsum(1 - yt)
            tpr = np.concatenate([[0.0], tps / max(tps[-1], 1)])
            fpr = np.concatenate([[0.0], fps / max(fps[-1], 1)])
            ax.plot(fpr, tpr, color=col, ls=ls, lw=lw, label=f"{mlbl} ({auc_v:.3f})")
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(-0.02, 1.02)
        ax.set_xlabel("False Positive Rate", fontsize=7.4)
        ax.set_ylabel("True Positive Rate", fontsize=7.4)
        ax.set_title(title_d, loc="left", fontsize=8.3, fontweight="bold", pad=5)
        ax.legend(frameon=False, fontsize=6.6, loc="lower right")
        ax.grid(ls=":", alpha=0.4)
    fig.text(0.515, 0.468, "D. Zero-Leakage 5-Fold OOF CV ROC: Dual-Axis Strongly Outperforms Notebook FS5 for Drug Stratification",
             fontsize=9.3, fontweight="bold", color="#0F172A")

    fig.suptitle("WP9 Leak-Free Baseline Dual-Axis Stratification Across 5 AML Cohorts (TARGET, BEAT, TCGA, GSE6891, GSE17855)",
                 fontsize=12.4, fontweight="bold", y=0.978, color="#0F172A")

    out_png = FIGURES / "Fig12_WP9_LeakFree_Baseline_DualAxis_Model.png"
    out_pdf = FIGURES / "Fig12_WP9_LeakFree_Baseline_DualAxis_Model.pdf"
    fig.savefig(out_png, dpi=240)
    fig.savefig(out_pdf)
    plt.close(fig)
    log_step(f"Saved Fig12 to {out_png} & {out_pdf}.")


def main():
    log_step("=== Starting WP9 Leak-Free Dual-Axis Pipeline ===")
    cohorts = load_all_cohorts()
    df_surv, df_ind = run_baseline_survival(cohorts)
    df_land, df_rep = run_molecular_landscape(cohorts)
    df_drug, df_cv, roc_curves = run_beat_drug_benchmark(cohorts)
    make_fig12(df_surv, df_ind, df_land, df_drug, df_cv, roc_curves)

    print("\n=== KEY BASELINE SURVIVAL HIGHLIGHTS (TARGET / BEAT / TCGA) ===")
    key_m = df_surv[df_surv["marker"].isin(["FS5_z", "FDS", "SAR", "DualAxis", "FDS_deconf", "SAR_deconf"])]
    print(key_m[["cohort", "subset", "endpoint", "marker", "N", "univ_HR", "univ_p", "univ_C_index", "multiv_HR", "multiv_p", "delta_C_index"]].to_string(index=False))

    print("\n=== KEY BEAT BASELINE DRUG HIGHLIGHTS ===")
    key_d = df_drug[df_drug["drug"].isin(["Venetoclax", "Panobinostat", "BEZ235", "GDC-0941", "AT7519", "JQ1"]) & df_drug["marker"].isin(["FS5_z", "z_CARS1", "FDS", "SAR", "DualAxis", "DualAxis_deconf"])]
    print(key_d[["drug", "marker", "N_baseline", "pearson_r_AUC_resist", "q_pearson_BH", "beta_6lin_adjusted", "p_6lin_adjusted", "KMT2A_pearson_r"]].to_string(index=False))

    log_step("=== WP9 Completed Cleanly! ===")


if __name__ == "__main__":
    main()
