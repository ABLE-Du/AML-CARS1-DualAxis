"""WP3: AML Molecular Subtype Niche (unadjusted vs 6-lineage adjusted),
Sinanidis et al. (Leukemia 2026) PSAT1-low serine auxotrophy integration,
and paired diagnosis-relapse dynamics of the newly identified core network.
"""
from utils_common import *
from wp1_intrinsic_vs_lineage import score_module, build_base_covariates
from wp2_noncanonical_and_aars import load_cohort_bundle
import re

CACHE_DIR = TABLES / "cache"


def parse_beat_mutations(b_meta):
    """Merge BEAT clinical.xlsx molecular columns (RUNX1, ASXL1, CEBPA, fusions, variantSummary)
    to create clean binary indicators for major AML driver alterations."""
    clin = pd.read_excel(MECH2026 / "raw" / "BEAT" / "clinical.xlsx", sheet_name="summary", dtype=str)
    clin = clin.dropna(subset=["dbgap_rnaseq_sample"]).drop_duplicates(subset=["dbgap_rnaseq_sample"]).set_index("dbgap_rnaseq_sample")
    m = b_meta.join(clin[["RUNX1", "ASXL1", "CEBPA_Biallelic", "consensusAMLFusions", "variantSummary"]],
                    rsuffix="_clin", how="left")
    muts = pd.DataFrame(index=m.index)
    # Direct curated columns: FLT3-ITD & NPM1 are positive/negative;
    # TP53, RUNX1, ASXL1, CEBPA_Biallelic store variant text when mutated and NaN when WT (within WES-profiled cases)
    has_wes = m["analysisExomeSeq"].astype(str).str.lower().isin(["y", "yes", "true", "1"])
    for col, out_name in [("FLT3-ITD", "FLT3_ITD"), ("NPM1", "NPM1")]:
        if col in m.columns:
            v = m[col].astype(str).str.strip().str.lower()
            muts[out_name] = np.where(v.isin(["positive", "true", "1", "yes", "y"]), 1.0,
                                      np.where(v.isin(["negative", "false", "0", "no", "n"]), 0.0, np.nan))
    for col, out_name in [("TP53", "TP53"), ("RUNX1", "RUNX1"), ("ASXL1", "ASXL1")]:
        if col in m.columns:
            present = m[col].notna() & (m[col].astype(str).str.strip() != "") & (m[col].astype(str).str.lower() != "nan")
            muts[out_name] = np.where(present, 1.0, np.where(has_wes, 0.0, np.nan))
    if "CEBPA_Biallelic" in m.columns:
        v = m["CEBPA_Biallelic"].astype(str).str.strip().str.lower()
        muts["CEBPA_bi"] = np.where(v == "bi", 1.0, np.where(has_wes, 0.0, np.nan))
    # Parse recurrent genes from variantSummary ONLY where exomeSeq was performed (analysisExomeSeq == y)
    vs = m["variantSummary"].fillna("").astype(str)
    for g in ["NRAS", "KRAS", "IDH1", "IDH2", "DNMT3A", "TET2", "SF3B1", "SRSF2", "U2AF1", "PTPN11", "KIT", "WT1"]:
        pat = rf"(?:^|[^A-Za-z0-9]){g}(?:[^A-Za-z0-9]|$)"
        hit = vs.str.contains(pat, regex=True, na=False)
        muts[g] = np.where(has_wes, hit.astype(float), np.nan)
    # Fusions: KMT2A/MLL, CBFB-MYH11, RUNX1-RUNX1T1, MECOM/GATA2-MECOM
    fus = m["consensusAMLFusions"].fillna("").astype(str)
    muts["KMT2A_fusion"] = fus.str.contains(r"KMT2A|MLL", case=False, regex=True).astype(float)
    muts["CBFB_MYH11"] = fus.str.contains(r"CBFB", case=False, regex=True).astype(float)
    muts["RUNX1_RUNX1T1"] = fus.str.contains(r"RUNX1-RUNX1T1|RUNX1T1", case=False, regex=True).astype(float)
    muts["MECOM_fusion"] = fus.str.contains(r"MECOM|EVI1|GATA2", case=False, regex=True).astype(float)
    muts["ELN2017"] = m["ELN2017"]
    return muts


def harmonize_target_subtypes(t_meta):
    """Harmonize TARGET genetic subtypes transparently (reconciling MLL flag + Gene Fusion
    per the 2026-11-09 audit note rather than relying solely on cytogenetic MLL=Yes)."""
    sub = pd.DataFrame(index=t_meta.index)
    fus = (t_meta["Gene Fusion"].fillna("").astype(str) + " " +
           t_meta.get("Gene Fusion.1", pd.Series("", index=t_meta.index)).fillna("").astype(str))
    cyto = t_meta["Primary Cytogenetic Code"].fillna("").astype(str)
    mll_flag = t_meta["MLL"].fillna("").astype(str).str.strip().str.lower()
    sub["KMT2A_harmonized"] = (
        (mll_flag == "yes") |
        (cyto.str.upper() == "MLL") |
        fus.str.contains(r"KMT2A|MLL-", case=False, regex=True)
    ).astype(float)
    sub["inv16_CBFB"] = ((t_meta["inv(16)"].astype(str).str.lower() == "yes") |
                         (cyto == "inv(16)") | fus.str.contains("CBFB", case=False)).astype(float)
    sub["t8_21_RUNX1T1"] = ((t_meta["t(8;21)"].astype(str).str.lower() == "yes") |
                            (cyto == "t(8;21)") | fus.str.contains("RUNX1T1", case=False)).astype(float)
    sub["NUP98_fusion"] = fus.str.contains("NUP98", case=False).astype(float)
    sub["CBFA2T3_GLIS2"] = fus.str.contains("GLIS2", case=False).astype(float)
    sub["DEK_NUP214"] = ((t_meta["t(6;9)"].astype(str).str.lower() == "yes") |
                         fus.str.contains("DEK-NUP214", case=False)).astype(float)
    sub["MECOM_r"] = (fus.str.contains(r"MECOM|EVI1", case=False, regex=True) |
                      t_meta["ISCN"].fillna("").astype(str).str.contains(r"3q26|inv\(3\)|t\(3;3\)", case=False, regex=True)).astype(float)
    for col, nm in [("FLT3/ITD positive?", "FLT3_ITD"), ("NPM mutation", "NPM1"),
                    ("CEBPA mutation", "CEBPA"), ("WT1 mutation", "WT1")]:
        if col in t_meta.columns:
            v = t_meta[col].astype(str).str.strip().str.lower()
            sub[nm] = np.where(v.isin(["yes", "positive", "true"]), 1.0,
                               np.where(v.isin(["no", "negative", "false"]), 0.0, np.nan))
    # Mutually exclusive primary subtype label for omnibus plotting
    label = pd.Series("Other", index=t_meta.index)
    label[cyto.str.lower() == "normal"] = "Normal_Karyotype"
    label[sub["inv16_CBFB"] == 1] = "inv(16)/CBFB-MYH11"
    label[sub["t8_21_RUNX1T1"] == 1] = "t(8;21)/RUNX1-RUNX1T1"
    label[sub["KMT2A_harmonized"] == 1] = "KMT2A_rearranged"
    label[sub["NUP98_fusion"] == 1] = "NUP98_rearranged"
    label[sub["CBFA2T3_GLIS2"] == 1] = "CBFA2T3-GLIS2"
    label[sub["MECOM_r"] == 1] = "MECOM_rearranged"
    sub["primary_subtype"] = label
    return sub


def run_subtype_associations(cohort_name, expr, meta, lin, mut_df):
    """Test CARS1 (and PSAT1, POR) association with every molecular alteration BOTH
    base-adjusted AND 6-lineage-adjusted."""
    X_base = build_base_covariates(meta, cohort_name)
    X_lin = pd.concat([X_base, lin], axis=1)
    cars_z = zscore(expr.loc["CARS1"])
    psat_z = zscore(expr.loc["PSAT1"]) if "PSAT1" in expr.index else pd.Series(np.nan, index=expr.columns)
    por_z = zscore(expr.loc["POR"]) if "POR" in expr.index else pd.Series(np.nan, index=expr.columns)

    rows = []
    for col in mut_df.columns:
        if col in ("primary_subtype", "ELN2017"):
            continue
        x = pd.to_numeric(mut_df[col], errors="coerce")
        n_pos = int((x == 1).sum())
        n_neg = int((x == 0).sum())
        if n_pos < 8 or n_neg < 15:
            continue
        for out_name, y in [("CARS1", cars_z), ("PSAT1", psat_z), ("POR", por_z)]:
            for mlabel, Xb in [("base", X_base), ("plus_6lineage", X_lin)]:
                X = Xb.copy(); X["alteration"] = x
                res = ols_hc3(y, X, "alteration")
                rows.append({
                    "cohort": cohort_name, "alteration": col, "outcome": out_name,
                    "model": mlabel, "N": res.get("N", 0), "n_pos": n_pos,
                    "status": res["status"], "beta_SD_diff": res.get("beta", np.nan),
                    "ci_low": res.get("ci_low", np.nan), "ci_high": res.get("ci_high", np.nan),
                    "P": res.get("P", np.nan),
                })
    df = pd.DataFrame(rows)
    for (out, mod), ix in df.groupby(["outcome", "model"]).groups.items():
        df.loc[ix, "q"] = bh_fdr(df.loc[ix, "P"])
    return df


def roc_auc_mannwhitney(y_bin, score):
    """Exact ROC AUC via Mann-Whitney U (no sklearn dependency)."""
    d = pd.DataFrame({"y": y_bin, "s": score}).dropna()
    pos = d.loc[d["y"] == 1, "s"].values
    neg = d.loc[d["y"] == 0, "s"].values
    if len(pos) < 5 or len(neg) < 5:
        return np.nan, np.nan, len(d)
    u, pv = stats.mannwhitneyu(pos, neg, alternative="two-sided")
    auc = u / (len(pos) * len(neg))
    return float(auc), float(pv), len(d)


def run_psat1_auxotrophy_integration(cohort_name, expr, meta, lin, mut_df):
    """Integrate Sinanidis et al. (Leukemia 2026) PSAT1-low (~bottom 34% = serine auxotrophy)
    framework with CARS1 & metabolic-redox quadrants."""
    cars_z = zscore(expr.loc["CARS1"])
    psat_z = zscore(expr.loc["PSAT1"])
    # Bottom 34% PSAT1 approximates Sinanidis 2026 ~34% serine-auxotrophic AML prevalence
    cutoff = psat_z.quantile(0.34)
    is_psat_low = (psat_z <= cutoff).astype(int)
    is_psat_high = 1 - is_psat_low

    # 1. AUC of CARS1 and all other 20 AARSs for separating PSAT1-high vs PSAT1-low
    auc_rows = []
    for aars in ALL_AARS_21:
        if aars not in expr.index:
            continue
        auc, pv, n = roc_auc_mannwhitney(is_psat_high, expr.loc[aars])
        # Also 6-lineage-adjusted logistic OR for CARS1/AARS predicting PSAT1-high
        auc_rows.append({
            "cohort": cohort_name, "predictor": aars, "N": n,
            "AUC_PSAT1_high_vs_low34pct": auc, "P_mwu": pv,
        })
    auc_df = pd.DataFrame(auc_rows)
    auc_df["rank_by_AUC"] = auc_df["AUC_PSAT1_high_vs_low34pct"].rank(ascending=False)

    # 2. 2x2 Metabolic Quadrant Profiling (CARS1 median x PSAT1 bottom-34% cutoff)
    c_med = cars_z.median()
    quad = pd.Series(index=expr.columns, dtype=str)
    quad[(cars_z > c_med) & (is_psat_high == 1)] = "Q1_CARS1hi_PSAT1hi"
    quad[(cars_z <= c_med) & (is_psat_high == 1)] = "Q2_CARS1lo_PSAT1hi"
    quad[(cars_z > c_med) & (is_psat_low == 1)] = "Q3_CARS1hi_PSAT1lo_auxo"
    quad[(cars_z <= c_med) & (is_psat_low == 1)] = "Q4_CARS1lo_PSAT1lo_auxo"

    prof_genes = ["CARS1", "PSAT1", "PHGDH", "PSPH", "MTHFD2", "GOT1", "POR", "ACSL4",
                  "AIFM2", "GPX4", "DHODH", "CAMKK2", "MECOM", "MYC", "BCL2", "MCL1", "BCL2A1"]
    q_rows = []
    for qname in ["Q1_CARS1hi_PSAT1hi", "Q2_CARS1lo_PSAT1hi", "Q3_CARS1hi_PSAT1lo_auxo", "Q4_CARS1lo_PSAT1lo_auxo"]:
        idx = quad[quad == qname].index
        row = {"cohort": cohort_name, "quadrant": qname, "N": len(idx), "frac": len(idx) / len(quad)}
        for g in prof_genes:
            if g in expr.index:
                row[f"mean_z_{g}"] = float(zscore(expr.loc[g]).loc[idx].mean())
        for lc in ["HSC-like", "Progenitor-like", "GMP-like", "Monocyte-like"]:
            if lc in lin.columns:
                row[f"mean_{lc}"] = float(lin.loc[idx, lc].mean())
        for mc in ["KMT2A_harmonized", "KMT2A_fusion", "MECOM_r", "MECOM_fusion", "FLT3_ITD", "NPM1", "TP53", "SF3B1", "inv16_CBFB", "CBFB_MYH11"]:
            if mc in mut_df.columns:
                vals = pd.to_numeric(mut_df.loc[idx, mc], errors="coerce").dropna()
                if len(vals) >= 5:
                    row[f"rate_{mc}"] = float(vals.mean())
        q_rows.append(row)
    return auc_df, pd.DataFrame(q_rows)


def run_paired_core_network_dynamics():
    """Check Diagnosis -> Relapse paired changes of the newly highlighted core network
    (CARS1, POR, PSAT1, MTHFD2, AIFM2, GPX4, DHODH, CAMKK2, RIBOSOME_6) across
    GSE270892, GSE199451 (main 10), GSE83533 (19), and TARGET (primary BM 30 & candidates 348)."""
    core_g = ["CARS1", "POR", "PSAT1", "PHGDH", "PSPH", "MTHFD2", "AIFM2", "GPX4", "DHODH", "CAMKK2", "TRIB3"]
    rows = []
    for ds in ["GSE270892", "GSE199451", "GSE83533"]:
        e = pd.read_csv(MECH2026 / "processed" / ds / "expression.tsv.gz", sep="\t", index_col=0)
        e = harmonize_gene_index(e)
        s = pd.read_csv(MECH2026 / "processed" / ds / "samples.tsv", sep="\t", dtype={"patient": str})
        if ds == "GSE199451" and "included_main" in s.columns:
            s = s[s["included_main"] == True].copy()
        s = s[s["expression_column"].isin(e.columns)]
        ribo, _ = score_module(e[s["expression_column"]], PANELS["RIBOSOME_6"])
        for g in core_g + ["RIBOSOME_6"]:
            if g == "RIBOSOME_6":
                vals = ribo
            elif g in e.index:
                vals = e.loc[g, s["expression_column"]]
            else:
                continue
            df = s[["patient", "timepoint", "expression_column"]].copy()
            df["val"] = df["expression_column"].map(vals)
            wide = df.pivot(index="patient", columns="timepoint", values="val")
            if not {"Diagnosis", "Relapse"}.issubset(wide.columns):
                continue
            diff = (wide["Relapse"] - wide["Diagnosis"]).dropna().values
            n = len(diff)
            if n < 3:
                continue
            md = float(np.mean(diff))
            se = float(stats.sem(diff))
            tcrit = stats.t.ppf(0.975, n - 1)
            _, pt = stats.ttest_1samp(diff, 0.0)
            try:
                _, pw = stats.wilcoxon(diff)
            except Exception:
                pw = np.nan
            rows.append({
                "cohort": ds, "feature": g, "N_pairs": n,
                "mean_relapse_minus_dx": md, "ci_low": md - tcrit * se, "ci_high": md + tcrit * se,
                "P_t": float(pt), "P_wilcoxon": float(pw), "frac_down_at_relapse": float(np.mean(diff < 0)),
            })
    # Also TARGET Mech2026 74-gene pairs (primary BM 30 & labelled candidates 348)
    te = pd.read_csv(MECH2026 / "processed" / "TARGET" / "expression.tsv.gz", sep="\t", index_col=0).T
    ts = pd.read_csv(MECH2026 / "processed" / "TARGET" / "samples.tsv", sep="\t", dtype={"patient": str})
    ov = pd.read_csv(MECH2026 / "review" / "target_audit" / "TARGET_mechanism_eligibility_overlay.tsv", sep="\t", dtype=str)
    pairs = pd.read_csv(MECH2026 / "metadata" / "TARGET_pairs.tsv", sep="\t", dtype=str)
    pairs = pairs[pairs["pair_status"] == "pediatric_labelled_pair_baseline_treatment_unresolved"].copy()
    ver_map, _, _ = load_verified_aliases()
    pairs["canonical_patient"] = canonicalize_target_patient(pairs["patient"], ver_map)
    pairs = pairs.sort_values("patient").drop_duplicates(subset=["canonical_patient"], keep="first")
    prim_pats = set(ov.loc[ov["mechanism_primary_BM_eligible"] == "True", "patient"])

    for label, psub in [("TARGET_primaryBM_pairs", pairs[pairs["patient"].isin(prim_pats)]),
                        ("TARGET_labelled_pairs_dedup", pairs)]:
        ribo_t, _ = score_module(te, PANELS["RIBOSOME_6"])
        for g in core_g + ["RIBOSOME_6"]:
            s_val = ribo_t if g == "RIBOSOME_6" else (te.loc[g] if g in te.index else None)
            if s_val is None:
                continue
            dx_v = psub["baseline_sample"].map(s_val)
            rl_v = psub["relapse_sample"].map(s_val)
            diff = (rl_v - dx_v).dropna().values
            n = len(diff)
            if n < 3:
                continue
            md = float(np.mean(diff))
            se = float(stats.sem(diff))
            tcrit = stats.t.ppf(0.975, n - 1)
            _, pt = stats.ttest_1samp(diff, 0.0)
            _, pw = stats.wilcoxon(diff)
            rows.append({
                "cohort": label, "feature": g, "N_pairs": n,
                "mean_relapse_minus_dx": md, "ci_low": md - tcrit * se, "ci_high": md + tcrit * se,
                "P_t": float(pt), "P_wilcoxon": float(pw), "frac_down_at_relapse": float(np.mean(diff < 0)),
            })

    pdf = pd.DataFrame(rows)
    for c, ix in pdf.groupby("cohort").groups.items():
        pdf.loc[ix, "q_wilcoxon"] = bh_fdr(pdf.loc[ix, "P_wilcoxon"])
    return pdf


def main():
    set_polite_priority()
    t0 = time.time()
    log_step("WP3 starting: Molecular subtypes (base vs 6-lineage), PSAT1 auxotrophy & relapse dynamics")

    sub_list, auc_list, quad_list = [], [], []

    # 1. TARGET 1116
    t_expr, t_meta, t_lin = load_cohort_bundle("TARGET_1116")
    t_muts = harmonize_target_subtypes(t_meta)
    sub_list.append(run_subtype_associations("TARGET_1116", t_expr, t_meta, t_lin, t_muts))
    a_t, q_t = run_psat1_auxotrophy_integration("TARGET_1116", t_expr, t_meta, t_lin, t_muts)
    auc_list.append(a_t); quad_list.append(q_t)
    # Save TARGET primary subtype CARS1/PSAT1/POR summary for plotting
    t_plot = pd.DataFrame({
        "patient": t_meta["patient"],
        "primary_subtype": t_muts["primary_subtype"],
        "CARS1_z": zscore(t_expr.loc["CARS1"]),
        "PSAT1_z": zscore(t_expr.loc["PSAT1"]),
        "POR_z": zscore(t_expr.loc["POR"]),
        "AIFM2_z": zscore(t_expr.loc["AIFM2"]),
        "GPX4_z": zscore(t_expr.loc["GPX4"]),
        "Monocyte_like": t_lin["Monocyte-like"],
        "HSC_like": t_lin["HSC-like"],
    })
    save_tsv(t_plot, TABLES / "WP3_TARGET_subtype_patient_scores.tsv")
    del t_expr, t_meta, t_lin; gc.collect()

    # 2. BEAT 286
    b_expr, b_meta, b_lin = load_cohort_bundle("BEAT")
    b_muts = parse_beat_mutations(b_meta)
    sub_list.append(run_subtype_associations("BEAT", b_expr, b_meta, b_lin, b_muts))
    a_b, q_b = run_psat1_auxotrophy_integration("BEAT", b_expr, b_meta, b_lin, b_muts)
    auc_list.append(a_b); quad_list.append(q_b)
    del b_expr, b_meta, b_lin; gc.collect()

    # 3. GSE17855 218
    g_expr, g_meta, g_lin = load_cohort_bundle("GSE17855")
    g_muts = pd.DataFrame(index=g_meta.index)
    karyo = g_meta["karyotype"].fillna("").astype(str)
    g_muts["KMT2A_MLL_karyo"] = karyo.str.contains("MLL|11q23", case=False, regex=True).astype(float)
    g_muts["inv16_karyo"] = karyo.str.contains(r"inv\(16\)", case=False, regex=True).astype(float)
    g_muts["t8_21_karyo"] = karyo.str.contains(r"t\(8;21\)", case=False, regex=True).astype(float)
    g_muts["Normal_karyo"] = karyo.str.contains("CN|normal", case=False, regex=True).astype(float)
    for raw_c, nm in [("characteristic:flt3-itd", "FLT3_ITD"), ("characteristic:npm1", "NPM1"),
                      ("characteristic:n/k-ras", "RAS"), ("characteristic:c-kit", "KIT"),
                      ("characteristic:cebpa", "CEBPA")]:
        if raw_c in g_meta.columns:
            v = g_meta[raw_c].astype(str).str.lower()
            g_muts[nm] = np.where(v.str.contains("pos|mut|yes|1"), 1.0,
                                  np.where(v.str.contains("neg|wt|no|0"), 0.0, np.nan))
    sub_list.append(run_subtype_associations("GSE17855", g_expr, g_meta, g_lin, g_muts))
    a_g, q_g = run_psat1_auxotrophy_integration("GSE17855", g_expr, g_meta, g_lin, g_muts)
    auc_list.append(a_g); quad_list.append(q_g)
    del g_expr, g_meta, g_lin; gc.collect()

    # 4. Paired relapse dynamics of new core network
    pair_df = run_paired_core_network_dynamics()

    sub_df = pd.concat(sub_list, ignore_index=True)
    auc_df = pd.concat(auc_list, ignore_index=True)
    quad_df = pd.concat(quad_list, ignore_index=True)

    save_tsv(sub_df, TABLES / "WP3_molecular_subtype_associations.tsv")
    save_tsv(auc_df, TABLES / "WP3_PSAT1_auxotrophy_21AARS_AUC.tsv")
    save_tsv(quad_df, TABLES / "WP3_CARS1_PSAT1_quadrant_profiles.tsv")
    save_tsv(pair_df, TABLES / "WP3_paired_core_network_relapse.tsv")

    print("\n=== WP3: MOLECULAR SUBTYPE ASSOCIATIONS WITH CARS1 (BASE vs +6-LINEAGE) ===")
    c_sub = sub_df[(sub_df["outcome"] == "CARS1") & (sub_df["status"] == "completed")]
    piv = c_sub.pivot(index=["cohort", "alteration", "n_pos"], columns="model", values=["beta_SD_diff", "q"])
    print(piv.round(4).to_string())

    print("\n=== WP3: TOP 5 AARSs BY ROC AUC FOR PSAT1-HIGH vs PSAT1-LOW (BOTTOM 34% AUXOTROPHY) ===")
    print(auc_df[auc_df["rank_by_AUC"] <= 5].sort_values(["cohort", "rank_by_AUC"]).round(4).to_string(index=False))

    print("\n=== WP3: PAIRED RELAPSE DYNAMICS (TARGET PRIMARY 30 & LABELLED DEDUP & GSE199451) ===")
    print(pair_df[pair_df["cohort"].isin(["TARGET_primaryBM_pairs", "TARGET_labelled_pairs_dedup", "GSE199451"])][
        ["cohort", "feature", "N_pairs", "mean_relapse_minus_dx", "P_wilcoxon", "q_wilcoxon"]
    ].round(4).to_string(index=False))
    log_step(f"WP3 completed in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
