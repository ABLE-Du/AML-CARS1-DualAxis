"""WP6: Comprehensive KMT2A-rearranged (MLL-r) AML Targeted Re-Analysis of
CARS1, Ferroptosis, Serine-1C, Persulfide/Sulfur, Single-Cell States,
Paired Relapse Dynamics, Fusion-Partner Heterogeneity, Induction Response
(MRD1/CR1 exploratory), and BEAT Ex Vivo Drug Sensitivity.

Strictly read-only on upstream directories; saves ALL outputs under
G:/AML-CARS1/results/antigravity_analysis/tables/WP6_KMT2A_*.tsv.
Single-threaded BLAS + BELOW_NORMAL priority to preserve headroom for concurrent jobs.
"""
from utils_common import *
from wp1_intrinsic_vs_lineage import score_module, build_base_covariates
from wp2_noncanonical_and_aars import load_cohort_bundle

CACHE_DIR = TABLES / "cache"

CORE_GENES = [
    "POR", "CYB5R1", "ACSL4", "LPCAT3", "AIFM2", "GPX4", "DHODH", "GCH1",
    "PHGDH", "PSAT1", "PSPH", "SHMT2", "MTHFD2", "GOT1",
    "TRIB3", "CHAC1", "ASNS", "DDIT3", "PPP1R15A",
    "SLC7A11", "SLC3A2", "CBS", "CTH", "GCLC", "GCLM", "GSS",
    "SQOR", "SUOX", "MPST", "TST", "CARS2", "PSTK", "SEPHS2",
    "CAMKK2", "SQSTM1", "BECN1", "NFE2L2", "TFRC", "NCOA4", "SLC11A2",
    "BCL2", "MCL1", "BCL2A1", "MYC", "RPL7", "RPS6",
]


def identify_kmt2a_target(df):
    """Identify clean KMT2A-r cases in TARGET metadata and classify fusion partner."""
    fus1 = df.get("Gene Fusion", pd.Series("", index=df.index)).fillna("").astype(str)
    fus2 = df.get("Gene Fusion.1", pd.Series("", index=df.index)).fillna("").astype(str)
    fus = (fus1 + " " + fus2).str.strip()
    cyto = df.get("Primary Cytogenetic Code", pd.Series("", index=df.index)).fillna("").astype(str)
    mll = df.get("MLL", pd.Series("", index=df.index)).fillna("").astype(str).str.strip().str.lower()
    # Exclude explicit APL / CBFB-MYH11 contradiction rows
    contra = fus.str.contains(r"RARA|CBFB-MYH11", case=False, regex=True)
    is_kmt2a = ((mll == "yes") | (cyto.str.upper() == "MLL") |
                fus.str.contains(r"KMT2A|MLL-", case=False, regex=True)) & (~contra)

    # Partner classification (mutually exclusive)
    t9_11 = (df.get("t(9;11)(p22;q23)", pd.Series("", index=df.index)).fillna("").str.lower() == "yes") | fus.str.contains("MLLT3", case=False)
    t10_11 = (df.get("t(10;11)(p11.2;q23)", pd.Series("", index=df.index)).fillna("").str.lower() == "yes") | fus.str.contains("KMT2A-MLLT10|MLL-MLLT10", case=False)
    t6_11 = (df.get("t(6;11)(q27;q23)", pd.Series("", index=df.index)).fillna("").str.lower() == "yes") | fus.str.contains("MLLT4|AFDN", case=False)
    t11_19 = (df.get("t(11:19)(q23:p13.1)", pd.Series("", index=df.index)).fillna("").str.lower() == "yes") | fus.str.contains("KMT2A-ELL|KMT2A-MLLT1\\b", case=False)

    partner = pd.Series("Non_KMT2A", index=df.index)
    partner[is_kmt2a] = "KMT2A_other_NOS"
    partner[is_kmt2a & t11_19] = "t(11;19)_ELL_MLLT1"
    partner[is_kmt2a & t6_11] = "t(6;11)_AFDN_MLLT4"
    partner[is_kmt2a & t10_11] = "t(10;11)_MLLT10"
    partner[is_kmt2a & t9_11] = "t(9;11)_MLLT3"
    return is_kmt2a, partner


def identify_kmt2a_beat(b_meta):
    """Strict KMT2A-r identification in BEAT: consensusAMLFusions or explicit 11q23 translocation
    (excluding del(11) and excluding negative FISH text in otherCytogenetics)."""
    clin = pd.read_excel(MECH2026 / "raw" / "BEAT" / "clinical.xlsx", sheet_name="summary", dtype=str)
    clin = clin.dropna(subset=["dbgap_rnaseq_sample"]).drop_duplicates(subset=["dbgap_rnaseq_sample"]).set_index("dbgap_rnaseq_sample")
    m = b_meta.join(clin[["consensusAMLFusions", "karyotype"]], rsuffix="_c", how="left")
    fus = m["consensusAMLFusions"].fillna("").astype(str)
    karyo = m["karyotype"].fillna("").astype(str)
    is_fus = fus.str.contains(r"KMT2A|MLL", case=False, regex=True)
    # Explicit translocation involving 11q23 (e.g., t(9;11), t(11;19), t(6;11), t(10;11), t(1;11), t(11;?)(q23;?))
    is_t11q23 = karyo.str.contains(r"t\([^)]*11[^)]*\)\([^)]*q23", case=False, regex=True)
    return (is_fus | is_t11q23), fus


def fit_isr_interaction(df_scores, X_cov, outcome, ars="CARS1"):
    X = X_cov.copy()
    X["ISR"] = df_scores["ISR_OUTPUT"]
    X["ARS"] = df_scores[ars]
    X["interaction"] = X["ISR"] * X["ARS"]
    res = ols_hc3(df_scores[outcome], X, "interaction")
    return res


def module_61_and_62_bulk():
    log_step("WP6.1 & 6.2: Re-testing CARS1xISR interactions, ferroptosis, non-canonical axes & 21-AARS in KMT2A-r")
    ver_map, _, _ = load_verified_aliases()

    # Load TARGET ZeroStart (full transcriptome, N=1116)
    t_expr, t_meta, t_lin = load_cohort_bundle("TARGET_1116")
    t_k, t_partner = identify_kmt2a_target(t_meta)
    t_meta = t_meta.copy()
    t_meta["is_KMT2A"] = t_k.astype(int)
    t_meta["KMT2A_partner"] = t_partner

    # Load TARGET Mech2026 candidates (74-gene panel, dedup N=1734) & primary BM (dedup N=181)
    tc_at = pd.read_csv(MECH2026 / "results" / "TARGET_candidates" / "analysis_table.tsv", sep="\t", dtype={"patient": str})
    tc_at["canonical_verified"] = canonicalize_target_patient(tc_at["patient"], ver_map)
    tc_at = tc_at.sort_values("patient").drop_duplicates(subset=["canonical_verified"], keep="first").set_index("expression_column")
    tc_expr = pd.read_csv(MECH2026 / "processed" / "TARGET" / "expression.tsv.gz", sep="\t", index_col=0).T
    tc_expr = tc_expr.loc[:, tc_at.index].astype(float)
    tc_k, tc_partner = identify_kmt2a_target(tc_at)
    tc_at["is_KMT2A"] = tc_k.astype(int)
    tc_at["KMT2A_partner"] = tc_partner

    tp_at = pd.read_csv(MECH2026 / "results" / "TARGET" / "analysis_table.tsv", sep="\t", dtype={"patient": str})
    tp_at["canonical_verified"] = canonicalize_target_patient(tp_at["patient"], ver_map)
    tp_at = tp_at.sort_values("patient").drop_duplicates(subset=["canonical_verified"], keep="first").set_index("expression_column")
    tp_k, _ = identify_kmt2a_target(tp_at)
    tp_at["is_KMT2A"] = tp_k.astype(int)

    # Load GSE17855 (N=218)
    g_expr, g_meta, g_lin = load_cohort_bundle("GSE17855")
    g_k = g_meta["karyotype"].fillna("").str.contains("MLL|11q23", case=False, regex=True)
    g_meta = g_meta.copy(); g_meta["is_KMT2A"] = g_k.astype(int)

    # Load BEAT (N=286)
    b_expr, b_meta, b_lin = load_cohort_bundle("BEAT")
    b_k, b_fus = identify_kmt2a_beat(b_meta)
    b_meta = b_meta.copy(); b_meta["is_KMT2A"] = b_k.astype(int); b_meta["KMT2A_fusion_str"] = b_fus

    log_step(f"Clean KMT2A-r counts: TARGET_1116={t_k.sum()}/{len(t_k)}, TARGET_cand_dedup={tc_k.sum()}/{len(tc_k)}, "
             f"TARGET_primBM_dedup={tp_k.sum()}/{len(tp_k)}, GSE17855={g_k.sum()}/{len(g_k)}, BEAT={b_k.sum()}/{len(b_k)}")

    # --- 6.1: CARS1 x ISR_OUTPUT interaction inside KMT2A-r vs Non-KMT2A (+ 3-way interaction!) ---
    isr_rows = []
    cohort_specs = [
        ("TARGET_1116_full", t_expr, t_meta, t_lin),
        ("TARGET_cand_dedup", tc_expr, tc_at, None),
        ("TARGET_primBM_dedup", tc_expr.loc[:, tp_at.index], tp_at, None),
        ("GSE17855", g_expr, g_meta, g_lin),
        ("BEAT", b_expr, b_meta, b_lin),
    ]
    for cname, expr, meta, lin in cohort_specs:
        # Score fixed modules on whole cohort first (consistent reference)
        sc = pd.DataFrame(index=meta.index)
        sc["CARS1"] = zscore(expr.loc["CARS1"])
        sc["ISR_OUTPUT"], _ = score_module(expr, PANELS["ISR_OUTPUT_5"])
        sc["SERINE_DE_NOVO"], _ = score_module(expr, PANELS["SERINE_DE_NOVO_3"])
        sc["SERINE_1C_BRANCH"], _ = score_module(expr, PANELS["SERINE_1C_BRANCH"])
        sc["GSH_SYNTHESIS"], _ = score_module(expr, PANELS["GSH_SYNTHESIS_3"])
        sc["TRANSSULFURATION"], _ = score_module(expr, PANELS["TRANSSULFURATION"])
        sc["PSAT1"] = zscore(expr.loc["PSAT1"]) if "PSAT1" in expr.index else np.nan
        sc["POR"] = zscore(expr.loc["POR"]) if "POR" in expr.index else np.nan

        X_base = build_base_covariates(meta, "TARGET" if cname.startswith("TARGET") else cname)
        X_lin = pd.concat([X_base, lin], axis=1) if lin is not None else None

        for grp_lbl, mask in [("KMT2A_r", meta["is_KMT2A"] == 1), ("Non_KMT2A", meta["is_KMT2A"] == 0)]:
            idx = meta.index[mask]
            # Standardize predictors/outcomes within stratum for clean SD beta_IC
            sc_s = sc.loc[idx].apply(zscore)
            for mlabel, X_all in ([("base", X_base), ("plus_6lineage", X_lin)] if X_lin is not None else [("base", X_base)]):
                for out in ["SERINE_DE_NOVO", "GSH_SYNTHESIS", "TRANSSULFURATION", "SERINE_1C_BRANCH", "PSAT1", "POR"]:
                    res = fit_isr_interaction(sc_s, X_all.loc[idx], out)
                    isr_rows.append({
                        "cohort": cname, "stratum": grp_lbl, "model": mlabel, "outcome": out,
                        "N": res.get("N", 0), "status": res["status"],
                        "beta_IC": res.get("beta", np.nan), "ci_low": res.get("ci_low", np.nan),
                        "ci_high": res.get("ci_high", np.nan), "P": res.get("P", np.nan),
                    })
        # Formal 3-way interaction (CARS1 x ISR x KMT2A) on full cohort
        for mlabel, X_all in ([("base", X_base), ("plus_6lineage", X_lin)] if X_lin is not None else [("base", X_base)]):
            for out in ["SERINE_DE_NOVO", "GSH_SYNTHESIS", "SERINE_1C_BRANCH", "PSAT1"]:
                X3 = X_all.copy()
                X3["ISR"] = sc["ISR_OUTPUT"]; X3["CARS1"] = sc["CARS1"]; X3["KMT2A"] = meta["is_KMT2A"].astype(float)
                X3["ISR_CARS1"] = X3["ISR"] * X3["CARS1"]
                X3["ISR_KMT2A"] = X3["ISR"] * X3["KMT2A"]
                X3["CARS1_KMT2A"] = X3["CARS1"] * X3["KMT2A"]
                X3["ISR_CARS1_KMT2A"] = X3["ISR"] * X3["CARS1"] * X3["KMT2A"]
                res3 = ols_hc3(sc[out], X3, "ISR_CARS1_KMT2A")
                isr_rows.append({
                    "cohort": cname, "stratum": "3WAY_KMT2A_modification", "model": mlabel, "outcome": out,
                    "N": res3.get("N", 0), "status": res3["status"],
                    "beta_IC": res3.get("beta", np.nan), "ci_low": res3.get("ci_low", np.nan),
                    "ci_high": res3.get("ci_high", np.nan), "P": res3.get("P", np.nan),
                })

    isr_df = pd.DataFrame(isr_rows)
    # Fixed primary m=2 BH for SERINE_DE_NOVO & GSH_SYNTHESIS per cohort/stratum/model
    isr_df["q_primary_m2"] = np.nan
    pmask = isr_df["outcome"].isin(["SERINE_DE_NOVO", "GSH_SYNTHESIS"])
    for _, ix in isr_df[pmask].groupby(["cohort", "stratum", "model"]).groups.items():
        isr_df.loc[ix, "q_primary_m2"] = bh_fdr(isr_df.loc[ix, "P"], m=2)
    save_tsv(isr_df, TABLES / "WP6_KMT2A_CARS1xISR_interactions.tsv")

    # --- 6.2A: Ferroptosis, Serine-1C, Persulfide & Non-Canonical Single-Gene + Module Effects INSIDE KMT2A-r
    #           + Formal CARS1 x KMT2A interaction (slope difference KMT2A-r vs Non-KMT2A)! ---
    assoc_rows = []
    for cname, expr, meta, lin in [("TARGET_1116_full", t_expr, t_meta, t_lin),
                                   ("TARGET_cand_dedup", tc_expr, tc_at, None),
                                   ("GSE17855", g_expr, g_meta, g_lin),
                                   ("BEAT", b_expr, b_meta, b_lin)]:
        X_base = build_base_covariates(meta, "TARGET" if cname.startswith("TARGET") else cname)
        X_lin = pd.concat([X_base, lin], axis=1) if lin is not None else None
        cars_full = zscore(expr.loc["CARS1"])

        # Prepare features (genes + modules + balance contrasts)
        feats = {}
        for g in CORE_GENES:
            if g in expr.index:
                feats[g] = ("gene", zscore(expr.loc[g]))
        for mname in ["POR_LIPID_PEROX", "SERINE_1C_BRANCH", "SERINE_DE_NOVO_3", "GSH_SYNTHESIS_3",
                      "PERSULFIDE_SULFUR", "NON_GPX4_DEFENSE", "ISR_OUTPUT_5", "AMPK_AUTOPHAGY_CORE", "RIBOSOME_6"]:
            ms, nobs = score_module(expr, PANELS[mname], exclude=["CARS1"])
            if nobs >= 2:
                feats[mname] = ("module", ms)
        for rnm, ga, gb in [("AIFM2_minus_GPX4", "AIFM2", "GPX4"), ("POR_minus_GPX4", "POR", "GPX4"),
                            ("AIFM2_minus_DHODH", "AIFM2", "DHODH"), ("PSAT1_minus_PSPH", "PSAT1", "PSPH"),
                            ("MTHFD2_minus_PSPH", "MTHFD2", "PSPH"), ("BCL2A1_minus_BCL2", "BCL2A1", "BCL2")]:
            if ga in expr.index and gb in expr.index:
                feats[rnm] = ("contrast", zscore(zscore(expr.loc[ga]) - zscore(expr.loc[gb])))

        k_idx = meta.index[meta["is_KMT2A"] == 1]
        nk_idx = meta.index[meta["is_KMT2A"] == 0]

        for fname, (ftype, y_full) in feats.items():
            # Within KMT2A-r: Spearman (always valid even for BEAT N=22!) + OLS base + OLS +6-lineage
            r_k, p_k, n_k = partial_spearman(expr.loc["CARS1", k_idx], y_full.loc[k_idx])
            r_nk, p_nk, n_nk = partial_spearman(expr.loc["CARS1", nk_idx], y_full.loc[nk_idx])

            # Within KMT2A-r OLS (base & +6-lineage if N supports)
            cars_k = zscore(expr.loc["CARS1", k_idx])
            y_k = zscore(y_full.loc[k_idx])
            res_kb = ols_hc3(y_k, X_base.loc[k_idx].assign(CARS1=cars_k), "CARS1")
            res_kl = ols_hc3(y_k, X_lin.loc[k_idx].assign(CARS1=cars_k), "CARS1") if X_lin is not None else {"status": "no_lineage"}

            # Within Non-KMT2A OLS (+6-lineage or base)
            cars_nk = zscore(expr.loc["CARS1", nk_idx])
            y_nk = zscore(y_full.loc[nk_idx])
            X_ref = X_lin if X_lin is not None else X_base
            res_nkl = ols_hc3(y_nk, X_ref.loc[nk_idx].assign(CARS1=cars_nk), "CARS1")

            # Formal slope modification test: CARS1 x KMT2A interaction on full cohort (adjusted for X_ref)
            Xi = X_ref.copy()
            Xi["CARS1"] = cars_full
            Xi["KMT2A"] = meta["is_KMT2A"].astype(float)
            Xi["CARS1_x_KMT2A"] = Xi["CARS1"] * Xi["KMT2A"]
            res_int = ols_hc3(y_full, Xi, "CARS1_x_KMT2A")

            assoc_rows.append({
                "cohort": cname, "feature": fname, "feature_type": ftype,
                "N_KMT2A": n_k, "KMT2A_rho": r_k, "KMT2A_rho_P": p_k,
                "KMT2A_base_beta": res_kb.get("beta", np.nan), "KMT2A_base_P": res_kb.get("P", np.nan),
                "KMT2A_6lin_beta": res_kl.get("beta", np.nan), "KMT2A_6lin_ci_lo": res_kl.get("ci_low", np.nan),
                "KMT2A_6lin_ci_hi": res_kl.get("ci_high", np.nan), "KMT2A_6lin_P": res_kl.get("P", np.nan),
                "N_NonKMT2A": n_nk, "NonKMT2A_rho": r_nk,
                "NonKMT2A_ref_beta": res_nkl.get("beta", np.nan), "NonKMT2A_ref_P": res_nkl.get("P", np.nan),
                "int_CARS1xKMT2A_beta": res_int.get("beta", np.nan),
                "int_CARS1xKMT2A_P": res_int.get("P", np.nan),
            })

    assoc_df = pd.DataFrame(assoc_rows)
    for (coh, ft), ix in assoc_df.groupby(["cohort", "feature_type"]).groups.items():
        assoc_df.loc[ix, "KMT2A_rho_q"] = bh_fdr(assoc_df.loc[ix, "KMT2A_rho_P"])
        assoc_df.loc[ix, "KMT2A_6lin_q"] = bh_fdr(assoc_df.loc[ix, "KMT2A_6lin_P"])
        assoc_df.loc[ix, "int_CARS1xKMT2A_q"] = bh_fdr(assoc_df.loc[ix, "int_CARS1xKMT2A_P"])
    save_tsv(assoc_df, TABLES / "WP6_KMT2A_ferroptosis_and_metabolic_axes.tsv")

    # --- 6.2B: Full 21-AARS Specificity INSIDE KMT2A-r (TARGET_1116 N=184, 6-lineage + prolif adjusted!) ---
    k_idx = t_meta.index[t_meta["is_KMT2A"] == 1]
    X_tk = pd.concat([build_base_covariates(t_meta.loc[k_idx], "TARGET"), t_lin.loc[k_idx]], axis=1)
    prolif_k, _ = score_module(t_expr.loc[:, k_idx], PANELS["PROLIFERATION_9"])
    X_tk["PROLIFERATION_9"] = prolif_k
    other_19 = [a for a in CYTO_AARS_20 if a != "CARS1" and a in t_expr.index]
    other19_k, _ = score_module(t_expr.loc[:, k_idx], other_19)

    eps_k = {
        "PSAT1": zscore(t_expr.loc["PSAT1", k_idx]),
        "PHGDH": zscore(t_expr.loc["PHGDH", k_idx]),
        "POR": zscore(t_expr.loc["POR", k_idx]),
        "MTHFD2": zscore(t_expr.loc["MTHFD2", k_idx]),
        "AIFM2": zscore(t_expr.loc["AIFM2", k_idx]),
        "AIFM2_minus_GPX4": zscore(zscore(t_expr.loc["AIFM2", k_idx]) - zscore(t_expr.loc["GPX4", k_idx])),
        "PERSULFIDE_SULFUR": score_module(t_expr.loc[:, k_idx], PANELS["PERSULFIDE_SULFUR"])[0],
    }
    aars_k_rows = []
    for ep, y in eps_k.items():
        for aars in ALL_AARS_21:
            if aars not in t_expr.index:
                continue
            X = X_tk.copy(); X["AARS"] = zscore(t_expr.loc[aars, k_idx])
            res = ols_hc3(y, X, "AARS")
            aars_k_rows.append({
                "cohort": "TARGET_KMT2A_r", "endpoint": ep, "aars": aars,
                "N": res.get("N", 0), "beta_6lin_prolif": res.get("beta", np.nan), "P": res.get("P", np.nan),
            })
        # Also CARS1 adj other 19 AARSs
        Xc = X_tk.copy(); Xc["OTHER_19"] = other19_k; Xc["CARS1"] = zscore(t_expr.loc["CARS1", k_idx])
        rc = ols_hc3(y, Xc, "CARS1")
        aars_k_rows.append({
            "cohort": "TARGET_KMT2A_r", "endpoint": ep, "aars": "CARS1_adj_other19AARS",
            "N": rc.get("N", 0), "beta_6lin_prolif": rc.get("beta", np.nan), "P": rc.get("P", np.nan),
        })
    ak_df = pd.DataFrame(aars_k_rows)
    for ep, ix in ak_df[~ak_df["aars"].str.contains("adj")].groupby("endpoint").groups.items():
        ak_df.loc[ix, "rank_of_21"] = ak_df.loc[ix, "beta_6lin_prolif"].rank(ascending=False)
        ak_df.loc[ix, "q"] = bh_fdr(ak_df.loc[ix, "P"])
    save_tsv(ak_df, TABLES / "WP6_KMT2A_21AARS_specificity.tsv")

    # --- 6.2C: PSAT1-Low Serine Auxotrophy (bottom 34% cohort cutoff) AUC INSIDE KMT2A-r ---
    aux_rows = []
    for cname, expr, meta in [("TARGET_1116", t_expr, t_meta), ("GSE17855", g_expr, g_meta), ("BEAT", b_expr, b_meta)]:
        psat_all = zscore(expr.loc["PSAT1"])
        cut = psat_all.quantile(0.34)
        k_i = meta.index[meta["is_KMT2A"] == 1]
        y_hi = (psat_all.loc[k_i] > cut).astype(int)
        pos = expr.loc["CARS1", k_i][y_hi == 1].values
        neg = expr.loc["CARS1", k_i][y_hi == 0].values
        if len(pos) >= 3 and len(neg) >= 3:
            u, pv = stats.mannwhitneyu(pos, neg, alternative="two-sided")
            auc = u / (len(pos) * len(neg))
        else:
            auc, pv = np.nan, np.nan
        aux_rows.append({
            "cohort": cname, "N_KMT2A": len(k_i),
            "n_PSAT1_low_auxo": int((y_hi == 0).sum()), "frac_PSAT1_low_auxo": float((y_hi == 0).mean()),
            "CARS1_AUC_PSAT1hi_vs_low": auc, "P_mwu": pv,
        })
    save_tsv(pd.DataFrame(aux_rows), TABLES / "WP6_KMT2A_PSAT1_auxotrophy.tsv")

    # --- 6.3: Fusion-Partner Heterogeneity & Exploratory Induction Response (MRD1 / CR1) INSIDE KMT2A-r ---
    part_rows = []
    partner_order = ["t(9;11)_MLLT3", "t(10;11)_MLLT10", "t(6;11)_AFDN_MLLT4", "t(11;19)_ELL_MLLT1", "KMT2A_other_NOS", "Non_KMT2A"]
    feat_p = {
        "CARS1": zscore(t_expr.loc["CARS1"]),
        "POR": zscore(t_expr.loc["POR"]),
        "PSAT1": zscore(t_expr.loc["PSAT1"]),
        "PHGDH": zscore(t_expr.loc["PHGDH"]),
        "MTHFD2": zscore(t_expr.loc["MTHFD2"]),
        "AIFM2": zscore(t_expr.loc["AIFM2"]),
        "GPX4": zscore(t_expr.loc["GPX4"]),
        "DHODH": zscore(t_expr.loc["DHODH"]),
        "PERSULFIDE_SULFUR": score_module(t_expr, PANELS["PERSULFIDE_SULFUR"])[0],
        "AIFM2_minus_GPX4": zscore(zscore(t_expr.loc["AIFM2"]) - zscore(t_expr.loc["GPX4"])),
        "Monocyte_like": t_lin["Monocyte-like"],
        "HSC_like": t_lin["HSC-like"],
    }
    for pname in partner_order:
        idx = t_meta.index[t_meta["KMT2A_partner"] == pname]
        row = {"partner_group": pname, "N": len(idx)}
        for fn, fv in feat_p.items():
            row[f"mean_{fn}"] = float(fv.loc[idx].mean())
            row[f"se_{fn}"] = float(stats.sem(fv.loc[idx].dropna()))
        part_rows.append(row)
    part_df = pd.DataFrame(part_rows)
    # Kruskal-Wallis across the 4 named KMT2A fusion partners
    named4 = ["t(9;11)_MLLT3", "t(10;11)_MLLT10", "t(6;11)_AFDN_MLLT4", "t(11;19)_ELL_MLLT1"]
    kw_rows = []
    for fn, fv in feat_p.items():
        grps = [fv.loc[t_meta.index[t_meta["KMT2A_partner"] == p]].dropna().values for p in named4]
        stat, pv = stats.kruskal(*grps)
        kw_rows.append({"feature": fn, "Kruskal_H_4partners": float(stat), "P": float(pv),
                        "N_total_4partners": int(sum(len(g) for g in grps))})
    kw_df = pd.DataFrame(kw_rows); kw_df["q"] = bh_fdr(kw_df["P"])
    save_tsv(part_df, TABLES / "WP6_KMT2A_fusion_partner_profiles.tsv")
    save_tsv(kw_df, TABLES / "WP6_KMT2A_fusion_partner_kruskal.tsv")

    # Exploratory EOI1 MRD1 & CR1 association inside KMT2A-r (TARGET_1116, explicitly labelled exploratory)
    resp_rows = []
    k_meta = t_meta[t_meta["is_KMT2A"] == 1].copy()
    mrd_map = {"Yes": 1.0, "No": 0.0}
    cr_map = {"not in CR": 1.0, "CR": 0.0}  # 1 = induction failure / non-CR
    k_meta["MRD1_pos"] = k_meta["MRD at end of course 1"].map(mrd_map)
    k_meta["Non_CR1"] = k_meta["CR status at end of course 1"].map(cr_map)
    for ep_col in ["MRD1_pos", "Non_CR1"]:
        sub = k_meta.dropna(subset=[ep_col])
        pos_i = sub.index[sub[ep_col] == 1.0]
        neg_i = sub.index[sub[ep_col] == 0.0]
        for fn in ["CARS1", "POR", "PSAT1", "PHGDH", "MTHFD2", "AIFM2", "GPX4", "DHODH", "PERSULFIDE_SULFUR", "AIFM2_minus_GPX4", "Monocyte_like"]:
            vp = feat_p[fn].loc[pos_i].dropna().values
            vn = feat_p[fn].loc[neg_i].dropna().values
            u, pv = stats.mannwhitneyu(vp, vn, alternative="two-sided")
            auc = u / (len(vp) * len(vn))
            # Also logistic regression adjusted for age + protocol + Monocyte_like
            X_r = pd.DataFrame({
                "Intercept": 1.0,
                "marker": feat_p[fn].loc[sub.index],
                "age": zscore(pd.to_numeric(sub["age"], errors="coerce")),
                "Mono": t_lin.loc[sub.index, "Monocyte-like"],
            }).dropna()
            yy = sub.loc[X_r.index, ep_col].astype(float)
            try:
                lfit = sm.Logit(yy, X_r).fit(disp=False)
                or_val = float(np.exp(lfit.params["marker"]))
                p_adj = float(lfit.pvalues["marker"])
            except Exception:
                or_val, p_adj = np.nan, np.nan
            resp_rows.append({
                "cohort": "TARGET_1116_KMT2A_r_exploratory", "endpoint": ep_col, "feature": fn,
                "N_pos": len(vp), "N_neg": len(vn),
                "mean_pos": float(np.mean(vp)), "mean_neg": float(np.mean(vn)),
                "diff_pos_minus_neg": float(np.mean(vp) - np.mean(vn)),
                "AUC": float(auc), "P_mwu": float(pv), "adj_OR_per_SD": or_val, "P_adj_age_mono": p_adj,
            })
    resp_df = pd.DataFrame(resp_rows)
    for ep, ix in resp_df.groupby("endpoint").groups.items():
        resp_df.loc[ix, "q_mwu"] = bh_fdr(resp_df.loc[ix, "P_mwu"])
        resp_df.loc[ix, "q_adj"] = bh_fdr(resp_df.loc[ix, "P_adj_age_mono"])
    save_tsv(resp_df, TABLES / "WP6_KMT2A_exploratory_MRD1_CR1.tsv")

    return isr_df, assoc_df, ak_df, part_df, kw_df, resp_df, b_meta


def module_64_paired_and_scrna():
    log_step("WP6.4: KMT2A-r Longitudinal Relapse (TARGET N=102 pairs) + GSE235063 scRNA (N=9 KMT2A-r)")
    ver_map, _, _ = load_verified_aliases()

    # 1. TARGET paired Diagnosis -> Relapse: KMT2A-r vs Non-KMT2A
    te = pd.read_csv(MECH2026 / "processed" / "TARGET" / "expression.tsv.gz", sep="\t", index_col=0).T
    ts = pd.read_csv(MECH2026 / "processed" / "TARGET" / "samples.tsv", sep="\t", dtype=str).set_index("sample")
    pairs = pd.read_csv(MECH2026 / "metadata" / "TARGET_pairs.tsv", sep="\t", dtype=str)
    pairs = pairs[pairs["pair_status"] == "pediatric_labelled_pair_baseline_treatment_unresolved"].copy()
    pairs["canonical_patient"] = canonicalize_target_patient(pairs["patient"], ver_map)
    pairs = pairs.sort_values("patient").drop_duplicates(subset=["canonical_patient"], keep="first")

    base_meta = ts.reindex(pairs["baseline_sample"])
    is_kp, _ = identify_kmt2a_target(base_meta)
    pairs["is_KMT2A"] = is_kp.values.astype(int)

    # Precompute baseline-referenced modules on all pair samples
    all_pair_samps = list(set(pairs["baseline_sample"]) | set(pairs["relapse_sample"]))
    dx_samps = list(pairs["baseline_sample"])
    mods = {}
    for mname in ["ISR_OUTPUT_5", "SERINE_DE_NOVO_3", "SERINE_1C_BRANCH", "GSH_SYNTHESIS_3", "POR_LIPID_PEROX", "RIBOSOME_6"]:
        mods[mname], _ = score_module(te[all_pair_samps], PANELS[mname], ref_cols=dx_samps)

    pair_feats = ["CARS1", "POR", "ACSL4", "LPCAT3", "PSAT1", "PHGDH", "PSPH", "MTHFD2",
                  "AIFM2", "GPX4", "DHODH", "GCH1", "SLC7A11", "TRIB3", "CHAC1", "CAMKK2",
                  "ISR_OUTPUT_5", "SERINE_DE_NOVO_3", "SERINE_1C_BRANCH", "GSH_SYNTHESIS_3", "POR_LIPID_PEROX", "RIBOSOME_6"]
    pr_rows = []
    for fn in pair_feats:
        vec = mods[fn] if fn in mods else (te.loc[fn] if fn in te.index else None)
        if vec is None:
            continue
        deltas = pairs["relapse_sample"].map(vec) - pairs["baseline_sample"].map(vec)
        dk = deltas[pairs["is_KMT2A"] == 1].dropna().values
        dnk = deltas[pairs["is_KMT2A"] == 0].dropna().values
        _, p_kw = stats.wilcoxon(dk)
        _, p_nkw = stats.wilcoxon(dnk)
        _, p_cmp = stats.mannwhitneyu(dk, dnk, alternative="two-sided")
        pr_rows.append({
            "feature": fn,
            "N_KMT2A_pairs": len(dk), "KMT2A_mean_delta": float(np.mean(dk)),
            "KMT2A_se": float(stats.sem(dk)), "KMT2A_frac_down": float(np.mean(dk < 0)), "KMT2A_P_wilcoxon": float(p_kw),
            "N_NonKMT2A_pairs": len(dnk), "NonKMT2A_mean_delta": float(np.mean(dnk)),
            "NonKMT2A_se": float(stats.sem(dnk)), "NonKMT2A_frac_down": float(np.mean(dnk < 0)), "NonKMT2A_P_wilcoxon": float(p_nkw),
            "diff_KMT2A_minus_NonKMT2A": float(np.mean(dk) - np.mean(dnk)), "P_KMT2A_vs_NonKMT2A": float(p_cmp),
        })
    pr_df = pd.DataFrame(pr_rows)
    pr_df["KMT2A_q"] = bh_fdr(pr_df["KMT2A_P_wilcoxon"])
    pr_df["NonKMT2A_q"] = bh_fdr(pr_df["NonKMT2A_P_wilcoxon"])
    pr_df["cmp_q"] = bh_fdr(pr_df["P_KMT2A_vs_NonKMT2A"])
    save_tsv(pr_df, TABLES / "WP6_KMT2A_TARGET_paired_relapse.tsv")

    # 2. GSE235063 Single-Cell KMT2A-r (N=9 patients) vs Non-KMT2A (N=16 patients)
    sc_m = pd.read_csv(MECH2026 / "results" / "single_cell" / "pseudobulk_scores.tsv", sep="\t", dtype={"patient": str})
    sc_e = pd.read_csv(MECH2026 / "review" / "geo_audit" / "prepared" / "GSE235063_panel_pseudobulk_log2CPM.tsv.gz",
                       sep="\t", index_col=0)
    sc_e = harmonize_gene_index(sc_e)
    sc_m["is_KMT2A"] = (sc_m["Subgroup"].astype(str).str.upper() == "KMT2A").astype(int)

    # 2A: KMT2A-r vs Non-KMT2A expression INSIDE each pure malignant state (Diagnosis, min20)
    sc_cmp_rows = []
    dx = sc_m[(sc_m["phase"] == "Diagnosis") & (sc_m["included"] == True) & (sc_m["n_cells"] >= 20)]
    for st_lbl, grp, ct in [("ALL_MALIGNANT", "malignancy", "ALL"),
                            ("HSC", "malignancy_celltype", "HSC"),
                            ("Progenitor", "malignancy_celltype", "Progenitor"),
                            ("GMP", "malignancy_celltype", "GMP"),
                            ("Monocytes", "malignancy_celltype", "Monocytes")]:
        sub = dx[(dx["grouping"] == grp) & (dx["malignancy"] == "Malignant") & (dx["celltype"] == ct)]
        gk = sub.loc[sub["is_KMT2A"] == 1, "group_id"].tolist()
        gnk = sub.loc[sub["is_KMT2A"] == 0, "group_id"].tolist()
        for g in ["CARS1", "POR", "ACSL4", "PSAT1", "PHGDH", "MTHFD2", "SHMT2", "AIFM2", "GPX4", "DHODH", "TRIB3", "SLC7A11", "CAMKK2", "RPL7"]:
            if g not in sc_e.index:
                continue
            vk = sc_e.loc[g, gk].values.astype(float)
            vnk = sc_e.loc[g, gnk].values.astype(float)
            if len(vk) < 3 or len(vnk) < 3:
                continue
            _, pv = stats.mannwhitneyu(vk, vnk, alternative="two-sided")
            sc_cmp_rows.append({
                "state": st_lbl, "gene": g, "N_KMT2A": len(vk), "N_NonKMT2A": len(vnk),
                "mean_KMT2A": float(np.mean(vk)), "mean_NonKMT2A": float(np.mean(vnk)),
                "diff_KMT2A_minus_Non": float(np.mean(vk) - np.mean(vnk)), "P_mwu": float(pv),
            })
    sc_cmp = pd.DataFrame(sc_cmp_rows)
    for st, ix in sc_cmp.groupby("state").groups.items():
        sc_cmp.loc[ix, "q"] = bh_fdr(sc_cmp.loc[ix, "P_mwu"])
    save_tsv(sc_cmp, TABLES / "WP6_KMT2A_scRNA_vs_NonKMT2A_within_state.tsv")

    # 2B: Paired Malignant vs Normal specifically INSIDE KMT2A-r (N=9) + Paired Dx->Relapse INSIDE KMT2A-r (N=8)
    sc_k_rows = []
    dx_km = dx[(dx["is_KMT2A"] == 1) & (dx["grouping"] == "malignancy") & (dx["malignancy"] == "Malignant")].set_index("patient")
    dx_kn = dx[(dx["is_KMT2A"] == 1) & (dx["grouping"] == "malignancy") & (dx["malignancy"] == "Normal")].set_index("patient")
    cp_mn = sorted(set(dx_km.index) & set(dx_kn.index))
    for g in ["CARS1", "POR", "ACSL4", "PSAT1", "PHGDH", "MTHFD2", "AIFM2", "GPX4", "DHODH", "TRIB3", "CAMKK2"]:
        vm = sc_e.loc[g, dx_km.loc[cp_mn, "group_id"]].values.astype(float)
        vn = sc_e.loc[g, dx_kn.loc[cp_mn, "group_id"]].values.astype(float)
        d = vm - vn
        _, pw = stats.wilcoxon(d)
        sc_k_rows.append({
            "analysis": "KMT2A_Malignant_minus_Normal_Dx", "state": "ALL", "gene": g, "N_patients": len(d),
            "mean_diff": float(np.mean(d)), "se": float(stats.sem(d)), "frac_positive": float(np.mean(d > 0)), "P_wilcoxon": float(pw),
        })

    # Paired Diagnosis -> Relapse in scRNA KMT2A-r across ALL_MALIGNANT, HSC, Progenitor, GMP, Monocytes
    k_all = sc_m[(sc_m["is_KMT2A"] == 1) & (sc_m["included"] == True) & (sc_m["malignancy"] == "Malignant") & (sc_m["n_cells"] >= 20)]
    for st_lbl, grp, ct in [("ALL_MALIGNANT", "malignancy", "ALL"), ("HSC", "malignancy_celltype", "HSC"),
                            ("Progenitor", "malignancy_celltype", "Progenitor"), ("GMP", "malignancy_celltype", "GMP"),
                            ("Monocytes", "malignancy_celltype", "Monocytes")]:
        sub = k_all[(k_all["grouping"] == grp) & (k_all["celltype"] == ct)]
        piv = sub.pivot(index="patient", columns="phase", values="group_id")
        if not {"Diagnosis", "Relapse"}.issubset(piv.columns):
            continue
        piv = piv.dropna(subset=["Diagnosis", "Relapse"])
        if len(piv) < 4:
            continue
        for g in ["CARS1", "POR", "ACSL4", "PSAT1", "PHGDH", "MTHFD2", "AIFM2", "GPX4", "DHODH", "TRIB3"]:
            d = sc_e.loc[g, piv["Relapse"]].values.astype(float) - sc_e.loc[g, piv["Diagnosis"]].values.astype(float)
            try:
                _, pw = stats.wilcoxon(d)
            except Exception:
                pw = np.nan
            sc_k_rows.append({
                "analysis": "KMT2A_scRNA_Relapse_minus_Dx", "state": st_lbl, "gene": g, "N_patients": len(d),
                "mean_diff": float(np.mean(d)), "se": float(stats.sem(d)), "frac_positive": float(np.mean(d > 0)), "P_wilcoxon": float(pw),
            })
    sc_k_df = pd.DataFrame(sc_k_rows)
    for (an, st), ix in sc_k_df.groupby(["analysis", "state"]).groups.items():
        sc_k_df.loc[ix, "q"] = bh_fdr(sc_k_df.loc[ix, "P_wilcoxon"])
    save_tsv(sc_k_df, TABLES / "WP6_KMT2A_scRNA_paired_window_and_relapse.tsv")

    # 2C: Within-state CARS1 co-variation strictly inside KMT2A-r Diagnosis patients (N=9)
    sc_k_cov = []
    for st_lbl, grp, ct in [("ALL_MALIGNANT", "malignancy", "ALL"), ("Progenitor", "malignancy_celltype", "Progenitor"),
                            ("GMP", "malignancy_celltype", "GMP"), ("HSC", "malignancy_celltype", "HSC"),
                            ("Monocytes", "malignancy_celltype", "Monocytes")]:
        sub = dx[(dx["is_KMT2A"] == 1) & (dx["grouping"] == grp) & (dx["malignancy"] == "Malignant") & (dx["celltype"] == ct)]
        if len(sub) < 6:
            continue
        gids = sub["group_id"].tolist()
        for g in ["POR", "ACSL4", "PSAT1", "PHGDH", "MTHFD2", "SHMT2", "GOT1", "AIFM2", "GPX4", "DHODH", "TRIB3", "SLC7A11", "CAMKK2"]:
            if g not in sc_e.index:
                continue
            r, pv, n = partial_spearman(sc_e.loc["CARS1", gids], sc_e.loc[g, gids])
            sc_k_cov.append({"state": st_lbl, "target": g, "N_KMT2A_patients": n, "spearman_rho": r, "P": pv})
    save_tsv(pd.DataFrame(sc_k_cov), TABLES / "WP6_KMT2A_scRNA_within_state_covariation.tsv")
    return pr_df, sc_cmp, sc_k_df


def module_65_beat_kmt2a_drugs(b_meta):
    log_step("WP6.5: BEAT AML KMT2A-r drug sensitivity profile & CARS1 x KMT2A drug interactions")
    b_expr, _, b_lin = load_cohort_bundle("BEAT")
    raw_d = pd.read_csv(MECH2026 / "raw" / "BEAT" / "drug_curve_fits.txt", sep="\t", low_memory=False)
    qc = raw_d[
        (raw_d["type"] == "single-agent") &
        (raw_d["paper_inclusion"].isin([True, "True", "TRUE", 1])) &
        (raw_d["converged"].isin([True, "True", "TRUE", 1])) &
        (pd.to_numeric(raw_d["min_conc"], errors="coerce") > 0) &
        (pd.to_numeric(raw_d["max_conc"], errors="coerce") > pd.to_numeric(raw_d["min_conc"], errors="coerce"))
    ].dropna(subset=["dbgap_rnaseq_sample", "auc"]).copy()
    qc["sensitivity"] = -qc["auc"].astype(float) / (
        (np.log10(qc["max_conc"].astype(float)) - np.log10(qc["min_conc"].astype(float))) * 100.0
    )
    qc = qc[qc["dbgap_rnaseq_sample"].isin(b_meta.index)].drop_duplicates(subset=["inhibitor", "dbgap_rnaseq_sample"], keep="first")

    cars_z = zscore(b_expr.loc["CARS1"])
    psat_z = zscore(b_expr.loc["PSAT1"])
    por_z = zscore(b_expr.loc["POR"])
    aifm2_z = zscore(b_expr.loc["AIFM2"])
    gpx4_z = zscore(b_expr.loc["GPX4"])
    X_base = build_base_covariates(b_meta, "BEAT")
    X_m2 = pd.concat([X_base, b_lin[["Monocyte-like", "HSC-like", "Progenitor-like"]]], axis=1)

    drug_counts = qc.groupby("inhibitor")["dbgap_rnaseq_sample"].nunique()
    elig = drug_counts[drug_counts >= 80].index.tolist()

    rows = []
    for drug in elig:
        sub = qc[qc["inhibitor"] == drug].set_index("dbgap_rnaseq_sample")
        idx = sub.index
        y = zscore(sub["sensitivity"])
        is_k = b_meta.loc[idx, "is_KMT2A"]
        k_i = idx[is_k == 1]
        nk_i = idx[is_k == 0]
        if len(k_i) < 10:
            continue
        # 1. Subtype sensitivity KMT2A-r vs Non-KMT2A (unadjusted MWU + lineage-adjusted OLS)
        _, p_sub = stats.mannwhitneyu(y.loc[k_i], y.loc[nk_i], alternative="two-sided")
        diff_sub = float(y.loc[k_i].mean() - y.loc[nk_i].mean())
        X_sub = X_m2.loc[idx].copy(); X_sub["KMT2A"] = is_k.astype(float)
        res_sub = ols_hc3(y, X_sub, "KMT2A")

        # 2. Within-KMT2A-r Spearman correlations (exploratory, small N=10-18)
        r_c, p_c, _ = partial_spearman(cars_z.loc[k_i], y.loc[k_i])
        r_ps, p_ps, _ = partial_spearman(psat_z.loc[k_i], y.loc[k_i])
        r_po, p_po, _ = partial_spearman(por_z.loc[k_i], y.loc[k_i])
        r_ai, p_ai, _ = partial_spearman(aifm2_z.loc[k_i], y.loc[k_i])
        r_gp, p_gp, _ = partial_spearman(gpx4_z.loc[k_i], y.loc[k_i])

        # 3. Full-cohort CARS1 x KMT2A interaction (lineage-adjusted)
        Xi = X_m2.loc[idx].copy()
        Xi["CARS1"] = cars_z.loc[idx]
        Xi["KMT2A"] = is_k.astype(float)
        Xi["CARS1_x_KMT2A"] = Xi["CARS1"] * Xi["KMT2A"]
        res_int = ols_hc3(y, Xi, "CARS1_x_KMT2A")

        rows.append({
            "inhibitor": drug, "N_total": len(idx), "N_KMT2A": len(k_i),
            "KMT2A_vs_Non_diff_SD": diff_sub, "KMT2A_vs_Non_P_mwu": float(p_sub),
            "KMT2A_vs_Non_lin_beta": res_sub.get("beta", np.nan), "KMT2A_vs_Non_lin_P": res_sub.get("P", np.nan),
            "within_KMT2A_CARS1_rho": r_c, "within_KMT2A_CARS1_P": p_c,
            "within_KMT2A_PSAT1_rho": r_ps, "within_KMT2A_POR_rho": r_po,
            "within_KMT2A_AIFM2_rho": r_ai, "within_KMT2A_GPX4_rho": r_gp,
            "int_CARS1xKMT2A_beta": res_int.get("beta", np.nan), "int_CARS1xKMT2A_P": res_int.get("P", np.nan),
        })

    ddf = pd.DataFrame(rows)
    ddf["KMT2A_vs_Non_q"] = bh_fdr(ddf["KMT2A_vs_Non_P_mwu"])
    ddf["KMT2A_vs_Non_lin_q"] = bh_fdr(ddf["KMT2A_vs_Non_lin_P"])
    ddf["within_KMT2A_CARS1_q"] = bh_fdr(ddf["within_KMT2A_CARS1_P"])
    ddf["int_CARS1xKMT2A_q"] = bh_fdr(ddf["int_CARS1xKMT2A_P"])
    ddf = ddf.sort_values("within_KMT2A_CARS1_P")
    save_tsv(ddf, TABLES / "WP6_KMT2A_BEAT_drug_sensitivity.tsv")
    return ddf


def main():
    set_polite_priority()
    t0 = time.time()
    log_step("WP6 starting: Comprehensive KMT2A-r targeted analysis")
    isr_df, assoc_df, ak_df, part_df, kw_df, resp_df, b_meta = module_61_and_62_bulk()
    gc.collect()
    pr_df, sc_cmp, sc_k_df = module_64_paired_and_scrna()
    gc.collect()
    ddf = module_65_beat_kmt2a_drugs(b_meta)
    gc.collect()

    print("\n=== 6.1: CARS1 x ISR_OUTPUT INTERACTION INSIDE KMT2A-r vs Non-KMT2A ===")
    show_isr = isr_df[isr_df["outcome"].isin(["SERINE_DE_NOVO", "GSH_SYNTHESIS", "SERINE_1C_BRANCH", "PSAT1"]) &
                      isr_df["cohort"].isin(["TARGET_1116_full", "TARGET_cand_dedup", "GSE17855"])]
    print(show_isr[["cohort", "stratum", "model", "outcome", "N", "beta_IC", "P", "q_primary_m2"]].round(4).to_string(index=False))

    print("\n=== 6.2A: TOP FERROPTOSIS & METABOLIC ASSOCIATIONS INSIDE TARGET_1116 KMT2A-r (N=185, 6-LINEAGE ADJ) ===")
    t_a = assoc_df[assoc_df["cohort"] == "TARGET_1116_full"].sort_values("KMT2A_6lin_P")
    print(t_a.head(22)[["feature", "feature_type", "KMT2A_rho", "KMT2A_6lin_beta", "KMT2A_6lin_q", "NonKMT2A_ref_beta", "int_CARS1xKMT2A_beta", "int_CARS1xKMT2A_P"]].round(4).to_string(index=False))

    print("\n=== 6.2A: SIGNIFICANT CARS1 x KMT2A SLOPE DIFFERENCES (P < 0.05 in TARGET_1116 or GSE17855) ===")
    sig_int = assoc_df[(assoc_df["cohort"].isin(["TARGET_1116_full", "GSE17855", "BEAT"])) & (assoc_df["int_CARS1xKMT2A_P"] < 0.05)].sort_values("int_CARS1xKMT2A_P")
    print(sig_int.head(20)[["cohort", "feature", "KMT2A_6lin_beta", "NonKMT2A_ref_beta", "int_CARS1xKMT2A_beta", "int_CARS1xKMT2A_P", "int_CARS1xKMT2A_q"]].round(4).to_string(index=False))

    print("\n=== 6.2B: CARS1 RANK AMONG 21 AARSs INSIDE TARGET KMT2A-r ===")
    print(ak_df[ak_df["aars"].isin(["CARS1", "CARS1_adj_other19AARS"])].round(4).to_string(index=False))

    print("\n=== 6.3: KMT2A FUSION PARTNER HETEROGENEITY (TARGET_1116) ===")
    print(part_df[["partner_group", "N", "mean_CARS1", "mean_POR", "mean_PSAT1", "mean_MTHFD2", "mean_AIFM2", "mean_GPX4", "mean_PERSULFIDE_SULFUR", "mean_Monocyte_like"]].round(3).to_string(index=False))
    print("Kruskal-Wallis across 4 named KMT2A partners:")
    print(kw_df.round(4).to_string(index=False))

    print("\n=== 6.3B: EXPLORATORY EOI1 MRD1 & CR1 IN TARGET KMT2A-r ===")
    print(resp_df[resp_df["P_mwu"] < 0.15][["endpoint", "feature", "N_pos", "N_neg", "diff_pos_minus_neg", "AUC", "P_mwu", "q_mwu", "adj_OR_per_SD", "P_adj_age_mono"]].round(4).to_string(index=False))

    print("\n=== 6.4A: TARGET PAIRED DIAGNOSIS->RELAPSE: KMT2A-r (N=102) vs Non-KMT2A (N=246) ===")
    print(pr_df[["feature", "KMT2A_mean_delta", "KMT2A_q", "NonKMT2A_mean_delta", "NonKMT2A_q", "diff_KMT2A_minus_NonKMT2A", "P_KMT2A_vs_NonKMT2A", "cmp_q"]].round(4).to_string(index=False))

    print("\n=== 6.4B: GSE235063 scRNA KMT2A-r (N=9) vs Non-KMT2A (N=16) WITHIN PURE MALIGNANT STATES ===")
    print(sc_cmp[sc_cmp["gene"].isin(["CARS1", "POR", "PSAT1", "PHGDH", "MTHFD2", "AIFM2", "GPX4", "ACSL4", "TRIB3"]) & (sc_cmp["P_mwu"] < 0.10)].round(4).to_string(index=False))
    print("\nKMT2A-r scRNA Malignant vs Normal (N=9) & Relapse vs Dx (ALL_MALIGNANT):")
    print(sc_k_df[(sc_k_df["state"].isin(["ALL", "ALL_MALIGNANT"])) & (sc_k_df["gene"].isin(["CARS1", "POR", "PSAT1", "MTHFD2", "AIFM2", "GPX4", "ACSL4", "TRIB3"]))].round(4).to_string(index=False))

    print("\n=== 6.5: BEAT AML KMT2A-r DRUG SENSITIVITY (TOP BY KMT2A_vs_Non & TOP BY within_KMT2A CARS1_rho) ===")
    print("Top 12 drugs where KMT2A-r differs from Non-KMT2A:")
    print(ddf.sort_values("KMT2A_vs_Non_P_mwu").head(12)[["inhibitor", "N_KMT2A", "KMT2A_vs_Non_diff_SD", "KMT2A_vs_Non_P_mwu", "KMT2A_vs_Non_lin_beta", "within_KMT2A_CARS1_rho", "within_KMT2A_CARS1_P"]].round(4).to_string(index=False))
    print("\nTop 12 drugs by within-KMT2A-r CARS1 Spearman rho:")
    print(ddf.sort_values("within_KMT2A_CARS1_P").head(12)[["inhibitor", "N_KMT2A", "within_KMT2A_CARS1_rho", "within_KMT2A_CARS1_P", "within_KMT2A_PSAT1_rho", "within_KMT2A_POR_rho", "int_CARS1xKMT2A_beta", "int_CARS1xKMT2A_P"]].round(4).to_string(index=False))
    log_step(f"WP6 completed in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
