"""WP1: Disentangle cell-intrinsic CARS1 biology vs myeloid/monocytic lineage
confounding across:
  (A) Pediatric AML single-cell pseudobulks (GSE235063, 27 patients):
      - Paired Malignant vs Normal therapeutic-window comparison
      - Paired within-patient Malignant Monocytes vs HSC/Progenitor/GMP contrast
      - Within-state patient-level Spearman & partial Spearman co-variation
        (HSC, Progenitor, GMP, Monocytes, Early.Erythrocyte, ALL_MALIGNANT)
  (B) Bulk full-6-lineage hierarchical deconfounding across 3 independent cohorts:
      - BEAT AML 2.0 (N=286 adult, exact author 6 van Galen scores + mutations)
      - TARGET ZeroStart full transcriptome (N=1,116 pediatric, plus strict
        cohort-supported primary BM overlap N=117; 6 van Galen scores computed
        from official Table S3 with zero gene overlap)
      - GSE17855 pediatric GPL570 (N=218, 6 van Galen scores + karyotype)
      Hierarchical same-case HC3 OLS + 1000-rep patient bootstrap attenuation CI.
"""
from utils_common import *

CACHE_DIR = TABLES / "cache"

KEY_TARGETS = [
    "POR", "PSAT1", "PHGDH", "PSPH", "MTHFD2", "SHMT2", "GOT1",
    "TRIB3", "CHAC1", "ASNS", "DDIT3", "SLC7A11", "SLC3A2",
    "AIFM2", "GPX4", "DHODH", "GCH1", "ACSL4", "LPCAT3",
    "NCF2", "NCF1", "CYBB", "CAMKK2", "PRKAG2", "CARS2", "ATF4",
    "RPL7", "RPS6", "RPS3", "RPLP0",
]

KEY_MODULES = [
    "POR_LIPID_PEROX", "NOX2_ROS", "SERINE_1C_BRANCH", "SERINE_DE_NOVO_3",
    "GSH_SYNTHESIS_3", "NON_GPX4_DEFENSE", "ISR_OUTPUT_5",
    "AMPK_AUTOPHAGY_CORE", "RIBOSOME_6",
]


def score_module(expr, genes, ref_cols=None, exclude=None):
    """Equal-weight mean of gene-wise z-scores (excluding any specified genes)."""
    ex = set(exclude or [])
    gs = [g for g in genes if g in expr.index and g not in ex]
    if len(gs) < 2:
        return pd.Series(np.nan, index=expr.columns), 0
    sub = expr.loc[gs]
    ref = sub if ref_cols is None else sub[ref_cols]
    mu = ref.mean(axis=1)
    sd = ref.std(axis=1, ddof=1)
    valid = sd[sd > 1e-10].index.tolist()
    if len(valid) < 2:
        return pd.Series(np.nan, index=expr.columns), 0
    zmat = sub.loc[valid].sub(mu[valid], axis=0).div(sd[valid], axis=0)
    raw_score = zmat.mean(axis=0)
    return zscore(raw_score, raw_score if ref_cols is None else raw_score[ref_cols]), len(valid)


def run_part_a_single_cell():
    log_step("WP1-A: Single-cell GSE235063 within-state & Malignant-vs-Normal analysis")
    sc_meta = pd.read_csv(MECH2026 / "results" / "single_cell" / "pseudobulk_scores.tsv", sep="\t", dtype={"patient": str})
    sc_expr = pd.read_csv(MECH2026 / "review" / "geo_audit" / "prepared" / "GSE235063_panel_pseudobulk_log2CPM.tsv.gz",
                          sep="\t", index_col=0)
    sc_expr = harmonize_gene_index(sc_expr)

    # Filter to Diagnosis, age < 18, non-APL
    dx = sc_meta[(sc_meta["phase"] == "Diagnosis") & (sc_meta["included"] == True)].copy()

    # 1. Paired Malignant vs Normal (ALL) at Diagnosis, min20
    dx_mal = dx[(dx["grouping"] == "malignancy") & (dx["malignancy"] == "Malignant") & (dx["n_cells"] >= 20)].set_index("patient")
    dx_nor = dx[(dx["grouping"] == "malignancy") & (dx["malignancy"] == "Normal") & (dx["n_cells"] >= 20)].set_index("patient")
    common_p = sorted(set(dx_mal.index) & set(dx_nor.index))
    mvsn_rows = []
    check_genes = ["CARS1", "POR", "PSAT1", "PHGDH", "PSPH", "MTHFD2", "TRIB3", "SLC7A11",
                   "AIFM2", "GPX4", "DHODH", "ACSL4", "LPCAT3", "NCF2", "CAMKK2", "RPL7", "RPS6", "CARS2"]
    for g in check_genes:
        if g not in sc_expr.index:
            continue
        vm = sc_expr.loc[g, dx_mal.loc[common_p, "group_id"]].values.astype(float)
        vn = sc_expr.loc[g, dx_nor.loc[common_p, "group_id"]].values.astype(float)
        diff = vm - vn
        n = len(diff)
        mean_d = float(np.mean(diff))
        se = float(stats.sem(diff))
        tcrit = stats.t.ppf(0.975, n - 1)
        _, p_t = stats.ttest_rel(vm, vn)
        try:
            _, p_w = stats.wilcoxon(diff)
        except Exception:
            p_w = np.nan
        mvsn_rows.append({
            "contrast": "Malignant_ALL_minus_Normal_ALL",
            "gene": g, "N_patients": n,
            "mean_malignant": float(np.mean(vm)), "mean_normal": float(np.mean(vn)),
            "mean_diff": mean_d, "ci_low": mean_d - tcrit * se, "ci_high": mean_d + tcrit * se,
            "P_paired_t": float(p_t), "P_wilcoxon": float(p_w),
            "frac_malignant_higher": float(np.mean(diff > 0)),
        })

    # 2. Paired Malignant Monocytes vs Malignant HSC / Progenitor / GMP (same patient, Diagnosis, min20)
    dx_ct = dx[(dx["grouping"] == "malignancy_celltype") & (dx["malignancy"] == "Malignant") & (dx["n_cells"] >= 20)]
    for st_a, st_b in [("Monocytes", "HSC"), ("Monocytes", "Progenitor"), ("Monocytes", "GMP"), ("GMP", "HSC")]:
        da = dx_ct[dx_ct["celltype"] == st_a].set_index("patient")
        db = dx_ct[dx_ct["celltype"] == st_b].set_index("patient")
        cp = sorted(set(da.index) & set(db.index))
        for g in ["CARS1", "POR", "PSAT1", "MTHFD2", "AIFM2", "GPX4", "NCF2", "CAMKK2", "RPL7", "RPS6"]:
            if g not in sc_expr.index or len(cp) < 5:
                continue
            va = sc_expr.loc[g, da.loc[cp, "group_id"]].values.astype(float)
            vb = sc_expr.loc[g, db.loc[cp, "group_id"]].values.astype(float)
            diff = va - vb
            n = len(diff)
            mean_d = float(np.mean(diff))
            se = float(stats.sem(diff))
            tcrit = stats.t.ppf(0.975, n - 1)
            _, p_t = stats.ttest_rel(va, vb)
            try:
                _, p_w = stats.wilcoxon(diff)
            except Exception:
                p_w = np.nan
            mvsn_rows.append({
                "contrast": f"Malignant_{st_a}_minus_{st_b}",
                "gene": g, "N_patients": n,
                "mean_malignant": float(np.mean(va)), "mean_normal": float(np.mean(vb)),
                "mean_diff": mean_d, "ci_low": mean_d - tcrit * se, "ci_high": mean_d + tcrit * se,
                "P_paired_t": float(p_t), "P_wilcoxon": float(p_w),
                "frac_malignant_higher": float(np.mean(diff > 0)),
            })
    mvsn_df = pd.DataFrame(mvsn_rows)
    for c, ix in mvsn_df.groupby("contrast").groups.items():
        mvsn_df.loc[ix, "q_wilcoxon"] = bh_fdr(mvsn_df.loc[ix, "P_wilcoxon"])
    save_tsv(mvsn_df, TABLES / "WP1_scRNA_malignant_vs_normal_and_states.tsv")

    # 3. Within-state patient-level Spearman & partial Spearman (age + tissue) co-variation with CARS1
    sc_covar_rows = []
    states_to_test = [
        ("ALL_MALIGNANT", "malignancy", "ALL"),
        ("HSC", "malignancy_celltype", "HSC"),
        ("Progenitor", "malignancy_celltype", "Progenitor"),
        ("GMP", "malignancy_celltype", "GMP"),
        ("Monocytes", "malignancy_celltype", "Monocytes"),
        ("Early.Erythrocyte", "malignancy_celltype", "Early.Erythrocyte"),
        ("CLP", "malignancy_celltype", "CLP"),
    ]
    for min_c in [20, 10, 50]:
        for st_label, grp, ct in states_to_test:
            sub = dx[(dx["grouping"] == grp) & (dx["malignancy"] == "Malignant") &
                     (dx["celltype"] == ct) & (dx["n_cells"] >= min_c)].copy()
            if len(sub) < 10:
                continue
            assert sub["patient"].is_unique
            gids = sub["group_id"].tolist()
            cov = pd.DataFrame({
                "age": pd.to_numeric(sub["age_years"].values, errors="coerce"),
                "is_BM": (sub["Biopsy_Origin"].astype(str).str.contains("BM|Bone", case=False, na=False)).astype(float).values,
            }, index=gids)
            cars = sc_expr.loc["CARS1", gids]
            # Also compute Ribosome-6 score in scRNA
            ribo_s, _ = score_module(sc_expr[gids], PANELS["RIBOSOME_6"])
            for g in KEY_TARGETS + ["RIBOSOME_6"]:
                if g == "RIBOSOME_6":
                    y = ribo_s
                elif g in sc_expr.index:
                    y = sc_expr.loc[g, gids]
                else:
                    continue
                r_raw, p_raw, n_raw = partial_spearman(cars, y, None)
                r_adj, p_adj, n_adj = partial_spearman(cars, y, cov)
                sc_covar_rows.append({
                    "min_cells": min_c, "state": st_label, "target": g,
                    "N_patients": n_raw, "rho_raw": r_raw, "P_raw": p_raw,
                    "N_adj": n_adj, "rho_partial_age_tissue": r_adj, "P_partial": p_adj,
                })
    sc_covar = pd.DataFrame(sc_covar_rows)
    for (mc, st), ix in sc_covar.groupby(["min_cells", "state"]).groups.items():
        sc_covar.loc[ix, "q_raw"] = bh_fdr(sc_covar.loc[ix, "P_raw"])
        sc_covar.loc[ix, "q_partial"] = bh_fdr(sc_covar.loc[ix, "P_partial"])
    save_tsv(sc_covar, TABLES / "WP1_scRNA_within_state_covariation.tsv")

    # 4. Also test if Malignant state cell composition correlates with ALL_MALIGNANT CARS1
    comp = pd.read_csv(MECH2026 / "results" / "single_cell" / "cell_composition.tsv", sep="\t", dtype={"patient": str})
    comp_dx = comp[(comp["phase"] == "Diagnosis") & (comp["malignancy"] == "Malignant")]
    piv_comp = comp_dx.pivot_table(index="patient", columns="celltype", values="sample_cell_fraction", fill_value=0.0)
    dx_mal_c = dx_mal[["group_id", "CARS1_log_expression"]].join(piv_comp, how="inner")
    comp_rows = []
    for ct in ["HSC", "Progenitor", "GMP", "Monocytes", "Early.Erythrocyte", "CLP", "cDC"]:
        if ct in dx_mal_c.columns:
            r, pv, n = partial_spearman(dx_mal_c["CARS1_log_expression"], dx_mal_c[ct])
            comp_rows.append({"celltype": ct, "N_patients": n, "spearman_rho_with_ALL_MALIGNANT_CARS1": r, "P": pv})
    comp_df = pd.DataFrame(comp_rows)
    comp_df["q"] = bh_fdr(comp_df["P"])
    save_tsv(comp_df, TABLES / "WP1_scRNA_composition_vs_CARS1.tsv")

    log_step(f"WP1-A complete: {len(mvsn_df)} contrast rows, {len(sc_covar)} within-state rows")
    return mvsn_df, sc_covar, comp_df


def build_base_covariates(df, cohort):
    """Compact baseline/technical covariates per cohort."""
    X = pd.DataFrame({"Intercept": 1.0}, index=df.index)
    if "age" in df.columns:
        a = pd.to_numeric(df["age"], errors="coerce")
        if a.notna().sum() > 20 and a.nunique() > 1:
            X["age"] = zscore(a)
    if "sex" in df.columns:
        sx = df["sex"].astype(str).str.strip().str.lower()
        good = ~sx.isin(["unknown", "not reported", "nan", "na", "", "none"])
        if sx[good].nunique() == 2:
            X["sex_male"] = np.where(good, (sx == "male").astype(float), np.nan)
    for col in (["tissue", "protocol"] if cohort.startswith("TARGET") else (["tissue", "batch"] if cohort == "BEAT" else [])):
        if col not in df.columns:
            continue
        x = df[col].astype("string")
        good = x.notna() & ~x.str.strip().str.lower().isin(["unknown", "not reported", "nan", "na", ""])
        x = x.where(good)
        if x.nunique() > 1:
            cnt = x.value_counts()
            x = x.where(x.map(cnt) >= 10, "other").where(good)
            dum = pd.get_dummies(x, prefix=col, drop_first=True, dtype=float)
            dum.loc[x.isna(), :] = np.nan
            X = pd.concat([X, dum], axis=1)
    return X


def add_genetic_dummies(X, df, cohort):
    X = X.copy()
    if cohort.startswith("TARGET"):
        g = df["genetic_subtype"].astype("string")
        bad = g.str.strip().str.lower().isin(["unknown", "unresolved", "not reported", "nan", "na", "", "none"])
        g = g.where(~bad)
        if g.notna().sum() > 30 and g.nunique() > 1:
            cnt = g.value_counts()
            g = g.where(g.map(cnt) >= 15, "Other").where(g.notna())
            dum = pd.get_dummies(g, prefix="gen", drop_first=True, dtype=float)
            dum.loc[g.isna(), :] = np.nan
            X = pd.concat([X, dum], axis=1)
    elif cohort == "BEAT":
        for mc in ["FLT3-ITD", "NPM1", "TP53"]:
            if mc in df.columns:
                v = df[mc].astype(str).str.strip().str.lower()
                X[f"mut_{mc}"] = np.where(v.isin(["positive", "true", "1", "yes"]), 1.0,
                                          np.where(v.isin(["negative", "false", "0", "no"]), 0.0, np.nan))
        if "ELN2017" in df.columns:
            e = df["ELN2017"].astype("string")
            good = e.isin(["Favorable", "Intermediate", "Adverse"])
            e = e.where(good)
            dum = pd.get_dummies(e, prefix="ELN", drop_first=True, dtype=float)
            dum.loc[e.isna(), :] = np.nan
            X = pd.concat([X, dum], axis=1)
    elif cohort == "GSE17855":
        g = df["karyotype"].astype("string")
        bad = g.str.strip().str.lower().isin(["unknown", "not reported", "nan", "na", "", "none"])
        g = g.where(~bad)
        if g.notna().sum() > 30 and g.nunique() > 1:
            cnt = g.value_counts()
            g = g.where(g.map(cnt) >= 12, "Other").where(g.notna())
            dum = pd.get_dummies(g, prefix="karyo", drop_first=True, dtype=float)
            dum.loc[g.isna(), :] = np.nan
            X = pd.concat([X, dum], axis=1)
    return X


def run_bulk_deconfounding_for_cohort(cohort_name, expr, meta, vg_markers, use_author_vg=False, n_boot=1000):
    """Run 4-stage hierarchical regression (L0 base -> L1 +6-lineage -> L2 +genetics -> L3 +prolif/ribo)
    with SAME-CASE baseline comparison and patient bootstrap attenuation CI."""
    log_step(f"WP1-B [{cohort_name}]: N={len(meta)} samples, {len(expr)} cached genes")
    expr = expr.loc[:, meta.index].astype(float)

    # Compute 6 van Galen lineage scores (or use author scores for BEAT)
    lin_cols = ["HSC-like", "Progenitor-like", "GMP-like", "Promono-like", "Monocyte-like", "cDC-like"]
    lin_df = pd.DataFrame(index=meta.index)
    if use_author_vg:
        for lc in lin_cols:
            lin_df[lc] = zscore(meta[lc])
    else:
        for lc in lin_cols:
            sc, n_obs = score_module(expr, vg_markers[lc], exclude=["CARS1", "CALR"])
            lin_df[lc] = sc
            log_step(f"  [{cohort_name}] van Galen {lc}: {n_obs}/{len(vg_markers[lc])} genes observed")

    # Proliferation & Ribosome scores
    prolif_s, _ = score_module(expr, PANELS["PROLIFERATION_9"])
    ribo_s, _ = score_module(expr, PANELS["RIBOSOME_6"])

    # Also evaluate CARS1 correlation with the 6 lineage scores themselves!
    cars_z = zscore(expr.loc["CARS1"])
    lin_corr_rows = []
    for lc in lin_cols:
        r, pv, n = partial_spearman(cars_z, lin_df[lc])
        lin_corr_rows.append({"cohort": cohort_name, "lineage_state": lc, "N": n, "spearman_rho_CARS1": r, "P": pv})
    for extra_c, s_extra in [("PROLIFERATION_9", prolif_s), ("RIBOSOME_6", ribo_s)]:
        r, pv, n = partial_spearman(cars_z, s_extra)
        lin_corr_rows.append({"cohort": cohort_name, "lineage_state": extra_c, "N": n, "spearman_rho_CARS1": r, "P": pv})

    # Pre-build covariate blocks
    X_L0 = build_base_covariates(meta, cohort_name)
    X_L1 = pd.concat([X_L0, lin_df], axis=1)
    if "blast_fraction" in meta.columns and pd.to_numeric(meta["blast_fraction"], errors="coerce").notna().mean() > 0.7:
        X_L1["blast_fraction"] = zscore(meta["blast_fraction"])
    X_L2 = add_genetic_dummies(X_L1, meta, cohort_name)
    X_L3 = X_L2.copy()
    X_L3["PROLIFERATION_9"] = prolif_s
    X_L3["RIBOSOME_6"] = ribo_s

    # Prepare outcomes (single genes + modules)
    outcomes = {}
    for g in KEY_TARGETS:
        if g in expr.index:
            outcomes[g] = ("gene", zscore(expr.loc[g]))
    for mname in KEY_MODULES:
        sc, n_obs = score_module(expr, PANELS[mname], exclude=["CARS1"])
        if n_obs >= 2:
            outcomes[mname] = ("module", sc)

    rows = []
    rng = np.random.default_rng(SEED)
    for target, (ttype, y) in outcomes.items():
        # Build 4 design matrices adding CARS1; avoid collinearity if target is RIBOSOME_6 or RPL/RPS
        is_ribo = (target == "RIBOSOME_6") or target.startswith(("RPL", "RPS"))
        models = [
            ("L0_base", X_L0),
            ("L1_plus_6lineage", X_L1),
            ("L2_plus_genetics", X_L2),
            ("L3_plus_prolif_ribo", X_L3.drop(columns=["RIBOSOME_6"]) if is_ribo else X_L3),
        ]
        # Fit L0 on full available set first
        res_map = {}
        for mname, Xb in models:
            X = Xb.copy()
            X["CARS1"] = cars_z
            res = ols_hc3(y, X, "CARS1")
            res_map[mname] = (res, X)
            rows.append({
                "cohort": cohort_name, "target": target, "target_type": ttype,
                "model": mname, "N": res.get("N", 0), "p": res.get("p", np.nan),
                "status": res["status"], "beta": res.get("beta", np.nan),
                "se": res.get("se", np.nan), "ci_low": res.get("ci_low", np.nan),
                "ci_high": res.get("ci_high", np.nan), "P": res.get("P", np.nan),
                "R2": res.get("R2", np.nan),
                "same_case_L0_beta": np.nan, "delta_vs_same_L0": np.nan,
                "delta_boot_ci_low": np.nan, "delta_boot_ci_high": np.nan,
                "pct_retained_vs_same_L0": np.nan,
            })

        # Same-case comparison & patient bootstrap attenuation: L1 vs L0 on identical cases, and L3 vs L0 on identical cases
        for comp_name in ("L1_plus_6lineage", "L2_plus_genetics", "L3_plus_prolif_ribo"):
            res_c, X_c = res_map[comp_name]
            if res_c["status"] != "completed":
                continue
            idx_c = res_c["index"]
            X0_sc = X_L0.loc[idx_c].copy()
            X0_sc["CARS1"] = cars_z.loc[idx_c]
            res0_sc = ols_hc3(y.loc[idx_c], X0_sc, "CARS1")
            if res0_sc["status"] != "completed":
                continue
            b0 = res0_sc["beta"]
            bc = res_c["beta"]
            delta = bc - b0
            pct_ret = (bc / b0 * 100.0) if abs(b0) > 0.05 else np.nan
            # Fast vectorized bootstrap for L1_plus_6lineage & L3_plus_prolif_ribo
            b_lo, b_hi = np.nan, np.nan
            if comp_name in ("L1_plus_6lineage", "L3_plus_prolif_ribo"):
                ex0 = res0_sc["fit"].model.exog
                exc = res_c["fit"].model.exog
                yv = res_c["fit"].model.endog
                i0 = list(res0_sc["fit"].params.index).index("CARS1")
                ic = list(res_c["fit"].params.index).index("CARS1")
                n_s = len(yv)
                draws = []
                for _ in range(n_boot):
                    ix = rng.integers(0, n_s, n_s)
                    try:
                        d0 = np.linalg.lstsq(ex0[ix], yv[ix], rcond=None)[0][i0]
                        dc = np.linalg.lstsq(exc[ix], yv[ix], rcond=None)[0][ic]
                        draws.append(dc - d0)
                    except Exception:
                        pass
                if len(draws) >= int(0.9 * n_boot):
                    b_lo, b_hi = np.quantile(draws, [0.025, 0.975])
            # Update the matching row
            for r in rows:
                if r["cohort"] == cohort_name and r["target"] == target and r["model"] == comp_name:
                    r["same_case_L0_beta"] = b0
                    r["delta_vs_same_L0"] = delta
                    r["delta_boot_ci_low"] = float(b_lo) if np.isfinite(b_lo) else np.nan
                    r["delta_boot_ci_high"] = float(b_hi) if np.isfinite(b_hi) else np.nan
                    r["pct_retained_vs_same_L0"] = float(pct_ret) if np.isfinite(pct_ret) else np.nan

    res_df = pd.DataFrame(rows)
    for (tt, mod), ix in res_df.groupby(["target_type", "model"]).groups.items():
        res_df.loc[ix, "q"] = bh_fdr(res_df.loc[ix, "P"])
    return res_df, pd.DataFrame(lin_corr_rows), lin_df


def main():
    set_polite_priority()
    t0 = time.time()
    log_step("WP1 starting: Single-cell intra-state + Bulk 6-lineage deconfounding")

    # Part A: Single-cell
    mvsn_df, sc_covar, comp_df = run_part_a_single_cell()

    # Load van Galen markers
    vg_markers = json.loads((CACHE_DIR / "vangalen_6lineage_markers.json").read_text(encoding="utf-8"))

    all_bulk_res = []
    all_lin_corrs = []

    # Part B1: BEAT AML 2.0 (N=286, author 6 van Galen scores)
    b_expr = pd.read_csv(CACHE_DIR / "BEAT_Mech2026_curated_expr.tsv.gz", sep="\t", index_col=0)
    b_meta = pd.read_csv(MECH2026 / "processed" / "BEAT" / "samples.tsv", sep="\t", dtype={"patient": str})
    b_meta = b_meta.set_index("expression_column")
    r_b, lc_b, _ = run_bulk_deconfounding_for_cohort("BEAT", b_expr, b_meta, vg_markers, use_author_vg=True, n_boot=1000)
    all_bulk_res.append(r_b)
    all_lin_corrs.append(lc_b)
    del b_expr, b_meta; gc.collect()

    # Part B2: TARGET ZeroStart full transcriptome (N=1,116) + strict primary BM overlap (N=117)
    t_expr = pd.read_csv(CACHE_DIR / "TARGET_ZeroStart_curated_expr.tsv.gz", sep="\t", index_col=0)
    t_meta = pd.read_csv(ZEROSTART / "03_processed" / "TARGET" / "samples.tsv", sep="\t", dtype={"patient": str})
    t_meta = t_meta.set_index("expression_column")
    r_t, lc_t, t_lin = run_bulk_deconfounding_for_cohort("TARGET_1116", t_expr, t_meta, vg_markers, use_author_vg=False, n_boot=1000)
    all_bulk_res.append(r_t)
    all_lin_corrs.append(lc_t)
    # Save TARGET 6-lineage scores for downstream WP2/WP3 reuse
    t_lin.reset_index().to_csv(CACHE_DIR / "TARGET_1116_vangalen_6lineage.tsv", sep="\t", index=False)

    # Also strict primary BM overlap (N=117)
    ov = pd.read_csv(MECH2026 / "review" / "target_audit" / "TARGET_mechanism_eligibility_overlay.tsv", sep="\t", dtype=str)
    prim_pats = set(ov.loc[ov["mechanism_primary_BM_eligible"] == "True", "patient"])
    t_meta_prim = t_meta[t_meta["patient"].isin(prim_pats)].copy()
    r_tp, lc_tp, _ = run_bulk_deconfounding_for_cohort("TARGET_primaryBM_overlap", t_expr, t_meta_prim, vg_markers, use_author_vg=False, n_boot=500)
    all_bulk_res.append(r_tp)
    all_lin_corrs.append(lc_tp)
    del t_expr, t_meta, t_meta_prim; gc.collect()

    # Part B3: GSE17855 pediatric microarray (N=218), overlaying upstream exact 71-gene collapse for consistency
    g_expr = pd.read_csv(CACHE_DIR / "GSE17855_full_curated_expr.tsv.gz", sep="\t", index_col=0)
    up71 = pd.read_csv(MECH2026 / "review" / "geo_audit" / "prepared" / "GSE17855_required_gene_expression.tsv.gz",
                       sep="\t", index_col=0)
    g_meta = pd.read_csv(MECH2026 / "review" / "geo_audit" / "prepared" / "GSE17855_sample_manifest.tsv", sep="\t", dtype=str)
    g_meta = g_meta[g_meta["association_included"] == "True"].copy()
    scol = "gsm" if "gsm" in g_meta.columns else "GSM"
    g_meta = g_meta.set_index(scol)
    common_g = [c for c in g_meta.index if c in g_expr.columns and c in up71.columns]
    g_meta = g_meta.loc[common_g]
    g_expr = g_expr.loc[:, common_g].astype(float)
    for g in up71.index:
        g_expr.loc[g, common_g] = up71.loc[g, common_g].astype(float)
    r_g, lc_g, g_lin = run_bulk_deconfounding_for_cohort("GSE17855", g_expr, g_meta, vg_markers, use_author_vg=False, n_boot=1000)
    all_bulk_res.append(r_g)
    all_lin_corrs.append(lc_g)
    g_lin.reset_index().to_csv(CACHE_DIR / "GSE17855_vangalen_6lineage.tsv", sep="\t", index=False)
    del g_expr, g_meta; gc.collect()

    bulk_df = pd.concat(all_bulk_res, ignore_index=True)
    lin_corr_df = pd.concat(all_lin_corrs, ignore_index=True)
    lin_corr_df["q"] = bh_fdr(lin_corr_df["P"])

    save_tsv(bulk_df, TABLES / "WP1_bulk_hierarchical_deconfounding.tsv")
    save_tsv(lin_corr_df, TABLES / "WP1_CARS1_vs_6lineage_correlations.tsv")

    # Build a crisp synthesis classification table across Bulk (L1 & L2) + Single-Cell (within-state min20)
    sc20 = sc_covar[(sc_covar["min_cells"] == 20) & (sc_covar["state"].isin(["HSC", "Progenitor", "GMP", "Monocytes"]))]
    syn_rows = []
    for target in KEY_TARGETS:
        sub_b = bulk_df[(bulk_df["target"] == target) & (bulk_df["cohort"].isin(["TARGET_1116", "BEAT", "GSE17855"]))]
        l0 = sub_b[sub_b["model"] == "L0_base"].set_index("cohort")
        l1 = sub_b[sub_b["model"] == "L1_plus_6lineage"].set_index("cohort")
        l2 = sub_b[sub_b["model"] == "L2_plus_genetics"].set_index("cohort")
        l3 = sub_b[sub_b["model"] == "L3_plus_prolif_ribo"].set_index("cohort")
        sc_t = sc20[sc20["target"] == target].set_index("state")

        n_sig_l1 = int(((l1["q"] < 0.05) & (l1["beta"].notna())).sum())
        signs_l1 = np.sign(l1["beta"].dropna())
        same_sign_l1 = (len(signs_l1) >= 2 and (signs_l1.abs().sum() == abs(signs_l1.sum())))
        sc_rhos = sc_t["rho_partial_age_tissue"].dropna() if len(sc_t) else pd.Series(dtype=float)
        sc_mean = float(sc_rhos.mean()) if len(sc_rhos) else np.nan
        sc_pos_states = int((sc_t["P_partial"] < 0.05).sum()) if len(sc_t) else 0

        if n_sig_l1 >= 2 and same_sign_l1 and (np.isfinite(sc_mean) and np.sign(sc_mean) == np.sign(l1["beta"].mean()) and abs(sc_mean) >= 0.25):
            cls = "INTRINSIC_CONFIRMED_BULK_AND_SCRNA"
        elif n_sig_l1 >= 2 and same_sign_l1:
            cls = "LINEAGE_INDEPENDENT_BULK_ONLY"
        elif int((l0["q"] < 0.05).sum()) >= 2 and n_sig_l1 <= 1:
            cls = "LINEAGE_CONFOUNDED_PASSENGER"
        else:
            cls = "MIXED_OR_WEAK"

        syn_rows.append({
            "target": target,
            "T1116_L0": l0.loc["TARGET_1116", "beta"] if "TARGET_1116" in l0.index else np.nan,
            "T1116_L1_6lin": l1.loc["TARGET_1116", "beta"] if "TARGET_1116" in l1.index else np.nan,
            "T1116_L1_q": l1.loc["TARGET_1116", "q"] if "TARGET_1116" in l1.index else np.nan,
            "T1116_L3": l3.loc["TARGET_1116", "beta"] if "TARGET_1116" in l3.index else np.nan,
            "BEAT_L0": l0.loc["BEAT", "beta"] if "BEAT" in l0.index else np.nan,
            "BEAT_L1_6lin": l1.loc["BEAT", "beta"] if "BEAT" in l1.index else np.nan,
            "BEAT_L1_q": l1.loc["BEAT", "q"] if "BEAT" in l1.index else np.nan,
            "BEAT_L3": l3.loc["BEAT", "beta"] if "BEAT" in l3.index else np.nan,
            "G178_L0": l0.loc["GSE17855", "beta"] if "GSE17855" in l0.index else np.nan,
            "G178_L1_6lin": l1.loc["GSE17855", "beta"] if "GSE17855" in l1.index else np.nan,
            "G178_L1_q": l1.loc["GSE17855", "q"] if "GSE17855" in l1.index else np.nan,
            "sc_HSC_rho": sc_t.loc["HSC", "rho_partial_age_tissue"] if "HSC" in sc_t.index else np.nan,
            "sc_Prog_rho": sc_t.loc["Progenitor", "rho_partial_age_tissue"] if "Progenitor" in sc_t.index else np.nan,
            "sc_GMP_rho": sc_t.loc["GMP", "rho_partial_age_tissue"] if "GMP" in sc_t.index else np.nan,
            "sc_Mono_rho": sc_t.loc["Monocytes", "rho_partial_age_tissue"] if "Monocytes" in sc_t.index else np.nan,
            "sc_mean_within_state_rho": sc_mean,
            "sc_states_P_lt_005": sc_pos_states,
            "classification": cls,
        })
    syn_df = pd.DataFrame(syn_rows)
    save_tsv(syn_df, TABLES / "WP1_intrinsic_vs_lineage_synthesis.tsv")

    print("\n=== WP1-A: MALIGNANT vs NORMAL & STATE CONTRASTS (CARS1 + KEY GENES) ===")
    print(mvsn_df[mvsn_df["gene"].isin(["CARS1", "POR", "PSAT1", "MTHFD2", "AIFM2", "GPX4", "NCF2", "RPL7"])][
        ["contrast", "gene", "N_patients", "mean_diff", "P_wilcoxon", "q_wilcoxon", "frac_malignant_higher"]
    ].to_string(index=False))

    print("\n=== WP1-B: CARS1 vs 6 VAN GALEN LINEAGES ===")
    print(lin_corr_df.to_string(index=False))

    print("\n=== WP1 SYNTHESIS: INTRINSIC vs LINEAGE PASSENGER ===")
    cols_show = ["target", "T1116_L0", "T1116_L1_6lin", "BEAT_L0", "BEAT_L1_6lin", "G178_L1_6lin",
                 "sc_HSC_rho", "sc_Prog_rho", "sc_GMP_rho", "sc_Mono_rho", "classification"]
    print(syn_df[cols_show].round(3).to_string(index=False))
    log_step(f"WP1 completed in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
